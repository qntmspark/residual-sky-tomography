"""Calibrate the archival graph scan with full constrained Poisson nuisance refits."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import lsq_linear
from scipy.sparse import load_npz
from scipy.stats import beta

from graph_lat_observed import remove_boundary_edges
from residual_sky.cycle3_stats import PoissonDesign
from residual_sky.graph_methods import bilinear


VIEWS = (("full", "full"), ("full", "retained"), ("masked", "retained"), ("masked", "excluded"))
METHODS = ("poisson", "linear_all", "tangent_cone")


@dataclass
class RegionFit:
    solver: PoissonDesign
    start: np.ndarray
    active: np.ndarray
    q: np.ndarray
    r: np.ndarray
    norm: np.ndarray
    selection: np.ndarray
    root: np.ndarray

    @classmethod
    def create(cls, design, mean, spatial, scale):
        selection = np.broadcast_to(spatial, mean.shape)
        x = design[selection]
        root = np.sqrt(mean[selection])
        weighted = x/root[:, None]
        norm = np.linalg.norm(weighted, axis=0)
        if np.any(norm == 0):
            raise ValueError("A nuisance template has zero support in the fitting region")
        q, r = np.linalg.qr(weighted/norm[None, :], mode="reduced")
        active = scale*np.sum(x, axis=0) > 1e-8 * mean[selection].sum()
        return cls(PoissonDesign(x), scale, active, q, r, norm, selection, root)

    def simulate(self, counts, mean, design):
        fit = self.solver.fit(counts[self.selection],self.start)
        centered = (counts[self.selection]-mean[self.selection])/self.root
        rhs = self.q.T@centered
        linear = np.linalg.lstsq(self.r, rhs, rcond=1e-10)[0]/self.norm
        if np.all(self.active):
            cone = linear
        else:
            low = np.where(self.active, -np.inf, 0.)
            result = lsq_linear(self.r, rhs, bounds=(low,np.inf),tol=1e-10,lsmr_tol=1e-12)
            if not result.success:
                raise RuntimeError(result.message)
            cone = result.x/self.norm
        return (design@fit.scale, mean+design@linear, mean+design@cone), fit.active, fit.kkt_error


def spectra(y, design, names, freedoms):
    if freedoms == "global":
        return design, names
    blocks = []
    for band in range(4):
        for col in range(2):
            model = np.zeros(y.shape)
            idx = slice(4*band,4*(band+1))
            model[idx] = design[idx, :, col]
            blocks.append(model)
    changed = [f"{name}_band{band+1}" for band in range(4) for name in names[:2]]
    return np.concatenate((np.stack(blocks,axis=-1),design[:,:,2:]),axis=-1), [*changed,*names[2:]]


def grouping(array):
    return array.reshape(*array.shape[:-2],4,4,array.shape[-1]).sum(axis=-2)


def atlas(path):
    with fits.open(path,checksum=True) as h:
        count = h[0].data.reshape(16,-1).astype(np.int32)
        raw = h["DESIGN"].data.reshape(-1,16,count.shape[1]).transpose(1,2,0).astype(float)
        return count, raw, h["SOURCE_KEEP"].data.astype(bool).ravel(), h["PARAMETERS"].data["COMPONENT"].tolist()


def graph_bank(path, regions):
    files = sorted(p for p in path.glob("graph_*.npz") if p.stem != "graph_covariates")
    if not files:
        raise ValueError("No graph operators")
    bank = {region: [remove_boundary_edges(load_npz(f),keep) for f in files]
            for region,keep in regions.items()}
    return [f.stem.removeprefix("graph_") for f in files],bank


def scores(observed, predicted, reference, regions, bank):
    values = np.empty((len(METHODS),len(VIEWS),len(bank["full"]),4))
    count = grouping(observed)
    for number, (fit, region) in enumerate(VIEWS):
        keep = regions[region]
        for k, model in enumerate(predicted[fit]):
            residual = ((count-grouping(model))/reference)[...,keep]
            for j, op in enumerate(bank[region]):
                values[k,number,j] = bilinear(residual,op,residual)
    return values


def monte_carlo(steps, seed, generating, mean, design, fitters, reference, regions, bank):
    rng = np.random.default_rng(seed)
    result = []
    inactive = {name: np.zeros(design.shape[-1],dtype=int) for name in fitters}
    kkt_max = 0.
    for index in range(steps):
        observation = rng.poisson(generating)
        predicted = {}
        for name, fit in fitters.items():
            predicted[name], active, kkt = fit.simulate(observation, mean, design)
            inactive[name] += ~active
            kkt_max = max(kkt_max,kkt)
        result.append(scores(observation,predicted,reference,regions,bank))
        if (index+1)%128 == 0:
            print(f"seed {seed}: {index+1}/{steps}",flush=True)
    return np.stack(result),{k:(v/steps).tolist() for k,v in inactive.items()},kkt_max


def summarize(train, evaluation, observed, names, trials_foregrounds):
    centre = train.mean(axis=0)
    scale = train.std(axis=0,ddof=1)
    if np.any(scale <= 0):
        raise ValueError("Degenerate calibration statistic")
    ref = (evaluation-centre)/scale
    obs = (observed-centre)/scale
    max_reference = np.max(np.abs(ref),axis=(2,3,4))
    max_observed = np.max(np.abs(obs),axis=(1,2,3))
    result = {}
    for k, name in enumerate(METHODS):
        more = int(np.count_nonzero(max_reference[:,k] >= max_observed[k]))
        n = len(evaluation)
        views = {}
        for j,(fit,region) in enumerate(VIEWS):
            joint = obs[k,j,names.index("joint_gas")]
            shifts = [idx for idx, graph in enumerate(names) if graph.startswith("shift_")]
            shift_power = np.abs(obs[k,j,shifts]).max(axis=-1)
            views[f"{fit}_{region}"] = {
                "joint_gas_roughness":observed[k,j,names.index("joint_gas")].tolist(),
                "standardized_excess_descriptive":joint.tolist(),
                "rank_among_longitude_alignments_descriptive":
                    int(1+np.count_nonzero(shift_power >= np.max(np.abs(joint))))
            }
        row = {"exceedances":more,"maximum_over_views_graphs_and_energy":float(max_observed[k]),
               "within_foreground_empirical_tail":(more+1)/(n+1),
               "binomial_upper_95_percent":float(beta.ppf(.95,more+1,n-more)) if more<n else 1.,
               "bonferroni_across_frozen_foregrounds":min(1.,trials_foregrounds*(more+1)/(n+1)),
               "view_summary":views}
        result[name] = row
    return result, centre, scale


def run(a):
    y, design, keep, names = atlas(a.atlas)
    design,names = spectra(y,design,names,a.spectral)
    regions = {"full":np.ones_like(keep),"retained":keep,"excluded":~keep}
    full = PoissonDesign(design.reshape(y.size,-1)).fit(y.ravel())
    mean = design@full.scale
    reference = np.sqrt(grouping(mean))
    observed_modes = {}
    fitters = {}
    for name, region in (("full","full"),("masked","retained")):
        fitters[name] = RegionFit.create(design,mean,regions[region],full.scale)
        observed_modes[name] = fitters[name].simulate(y,mean,design)[0]
    operators,bank = graph_bank(a.graphs,regions)
    observed = scores(y,observed_modes,reference,regions,bank)
    calibrate,_,_ = monte_carlo(a.calibration,91933,mean,mean,design,fitters,reference,regions,bank)
    evaluation,inactive,kkt = monte_carlo(a.evaluation,29487,mean,mean,design,fitters,reference,regions,bank)
    result,center,width = summarize(calibrate,evaluation,observed,operators,a.foregrounds)
    stress = None
    if a.stress_atlas is not None:
        mu = fits.getdata(a.stress_atlas,"PREDICTION").reshape(y.shape).astype(float)
        alternatives,_,_ = monte_carlo(a.stress_draws,57889,mu,mean,design,fitters,reference,regions,bank)
        m = np.abs((alternatives-center)/width).max(axis=(2,3,4))
        stress = {"generating_fit":a.stress_atlas.name,
                  "median_maximum_under_misspecification":dict(zip(METHODS,np.median(m,axis=0).tolist()))}
    discrepancy = {}
    for k, name in enumerate(METHODS[1:],1):
        diff = np.abs(evaluation[:,k]-evaluation[:,0])/width[0]
        discrepancy[name] = {"median_absolute_difference_in_poisson_null_sd_units": float(np.median(diff)),
             "95th_percentile_difference_by_view_and_energy":np.quantile(diff,.95,axis=(0,2)).tolist()}
    payload = {"atlas":a.atlas.name,"spectral_nuisance":a.spectral,"calibration_draws":a.calibration,
               "independent_evaluation_draws":a.evaluation,"seeds":{"calibration":91933,"evaluation":29487},
               "graph_family":operators,"views":VIEWS,"component_names":names,"exact_refit_inactive_fractions":inactive,
               "maximum_poisson_kkt_error":kkt,"methods":result,"approximation_discrepancy":discrepancy,
               "misspecification_stress":stress,
               "scope":"Conditional parametric scan at the full-region fitted null, with a fixed residual variance scale. "
                       "Maximum over all declared graphs, energy groups and fit/score regions per method. "
                       "Bonferroni covers the number of frozen foreground fits supplied at the command line. "
                       "The Poisson scan is primary; the linear and cone scans are approximation diagnostics."}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"refit_calibration.json").write_text(json.dumps(payload,indent=2)+"\n")
    np.savez_compressed(a.out/"refit_scan_numerics.npz",calibration=calibrate,evaluation=evaluation,observed=observed)
    fig,axs=plt.subplots(1,2,figsize=(9.1,3.8),layout="constrained")
    for j,(tag,method) in enumerate(result.items()):
        for ax,view in zip(axs,("full_retained","masked_retained")):
            v=method["view_summary"][view]["standardized_excess_descriptive"]
            ax.plot(np.arange(4),v,marker="o",label=tag.replace("_"," "),alpha=.86)
    for ax,t in zip(axs,("Full fit, score retained sky","Masked fit, score retained sky")):
        ax.set(xticks=np.arange(4),xticklabels=["3.16–10","10–31.6","31.6–100","100–316"],
               xlabel="Reconstructed energy [GeV]",title=t)
    axs[0].set_ylabel("Gas-graph energy relative to null [SD units]")
    axs[1].legend(frameon=False)
    fig.savefig(a.out/"refit_calibration.pdf")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("atlas","graphs","out"):
        p.add_argument(f"--{key}",type=Path,required=True)
    p.add_argument("--calibration",type=int,default=256)
    p.add_argument("--evaluation",type=int,default=1024)
    p.add_argument("--foregrounds",type=int,default=2)
    p.add_argument("--spectral",choices=("global","hadronic_bands"),default="global")
    p.add_argument("--stress-atlas",type=Path)
    p.add_argument("--stress-draws",type=int,default=96)
    run(p.parse_args())
