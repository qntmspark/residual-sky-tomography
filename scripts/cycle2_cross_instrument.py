"""Compare a shared HERMES hadronic multiplier across the two photon instruments."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize_scalar

from fermi_cycle2_fit import open_inputs
from residual_sky.identifiability import fit_components, nuisance_basis, perpendicular


RELEASED=("base_min","gamma_optimized_min")
ORIGINAL={"trial_base":"base_public_input","trial_radial":"radial_published_parameters"}


def photon_profile(observation,fold,archival,family,rho,original_wcda=None):
    n,a,names,*_=open_inputs(observation,fold,family)
    y=n.ravel()
    a=a.reshape(-1,len(names))
    had=a[:,0]+a[:,1]
    nuisance=a[:,2:]
    lat_fit=fit_components(y,np.column_stack((had,nuisance)))
    optimum=float(lat_fit.scale[0])
    lat_nll=lat_fit.negative_log_likelihood

    red=pd.read_csv(archival/"lhaaso_wcda_spectrum.csv").query("region=='inner'")
    if original_wcda is None:
        doc=pd.read_csv(archival/"lhaaso_hermes_comparison.csv")
        model=doc[(doc.model==family)&(doc.region=="inner")]
        had_wcda=model.hadronic.to_numpy()*1e12
        other_wcda=(model.inverse_compton+model.bremsstrahlung).to_numpy()*1e12
    else:
        doc=pd.read_csv(original_wcda)
        case=ORIGINAL[family.removesuffix("_xco")]
        model=doc[(doc.case==case)&(doc.region=="inner")]
        red=red[red.mean_energy_TeV.between(model.energy_TeV.min(),model.energy_TeV.max())]
        had_wcda=model.predicted_hadronic_flux.to_numpy()*1e12
        other_wcda=np.zeros(len(model))
    np.testing.assert_allclose(model.energy_TeV,red.mean_energy_TeV)
    c=1e-12
    stat=(red.stat_error_lower.to_numpy()+red.stat_error_upper.to_numpy())/(2*c)
    sys=red.systematic_error.to_numpy()/c
    wcda_counts=red.flux.to_numpy()/c
    inv=cho_factor(np.diag(stat**2+(1-rho)*sys**2)+rho*np.outer(sys,sys))
    tmp=cho_solve(inv,had_wcda)
    wcda_opt=max(0,(wcda_counts-other_wcda)@tmp/(had_wcda@tmp))

    def wcda_chi2(scale):
        residual=wcda_counts-other_wcda-scale*had_wcda
        return float(residual@cho_solve(inv,residual))

    def lat_profile(scale):
        return 2*(fit_components(y,nuisance,fixed=scale*had).negative_log_likelihood-lat_nll)

    def objective(scale):
        return lat_profile(scale)+wcda_chi2(scale)-wcda_chi2(wcda_opt)

    joint=minimize_scalar(objective,bounds=(0,max(4,1.15*wcda_opt,1.15*optimum)),
                          method="bounded",options={"xatol":2e-5})
    assert joint.success
    span=np.linspace(0,max(2,1.15*wcda_opt,1.15*optimum),63)
    curves=[(float(q),lat_profile(q),wcda_chi2(q)-wcda_chi2(wcda_opt)) for q in span]
    return {"lat_photon_hadronic_multiplier":optimum,"wcda_photon_hadronic_multiplier":float(wcda_opt),
            "tied_multiplier":float(joint.x),"tied_profile_penalty":float(joint.fun),
            "wcda_corr_assumed":rho,"curve":curves}


def information(observation,fold,families=RELEASED):
    n,a,names,*_=open_inputs(observation,fold,families[0])
    _,b,*_=open_inputs(observation,fold,families[1])
    fit=fit_components(n.ravel(),a.reshape(-1,len(names)))
    expected=(a@fit.scale)
    signal=b[...,0]+b[...,1]-a[...,0]-a[...,1]
    report={}
    for name,l,h in (("all",0,16),("3p16_10",0,4),("10_31p6",4,8),("31p6_100",8,12),("100_316",12,16)):
        model=expected[l:h].ravel()
        s=signal[l:h].ravel()/np.sqrt(model)
        x=a[l:h].reshape(-1,len(names))/np.sqrt(model)[:,None]
        band_id=np.repeat(np.linspace(-1,1,h-l),n.shape[1]*n.shape[2])
        xs=[("normalizations",x),("normalizations_and_tilts",np.column_stack((x,x*band_id[:,None])))]
        report[name]={"unprofiled_information":float(s@s)}
        for label,inp in xs:
            q=nuisance_basis(inp)
            v=perpendicular(s,q)
            report[name][label]={"nuisance_rank":q.shape[1],"effective_information":float(v@v),
                                 "fraction_retained":float(v@v/(s@s))}
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("observation","fold","archival","dr2","out"):
        p.add_argument(f"--{k}",required=True,type=Path)
    p.add_argument("--families",nargs=2,default=RELEASED)
    p.add_argument("--original-wcda",type=Path,help="Original HERMES WCDA predictions from lhaaso_original_models.py")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    records={family:photon_profile(a.observation,a.fold,a.archival,family,.5,a.original_wcda)
             for family in a.families}
    diagnostic=information(a.observation,a.fold,a.families)
    dr2=json.loads(a.dr2.read_text())
    shape_labels=("dragon_conventional","dragon_radial") if a.original_wcda else ("kra5","kra50")
    sq=[dr2["template_metrics"][k]["effective_information_per_added_event_squared"] for k in shape_labels]
    l,r=[dr2["projected_cosines"]["labels"].index(label) for label in shape_labels]
    j=dr2["projected_cosines"]["matrix"][l][r]
    separation=max(0,sq[0]+sq[1]-2*j*np.sqrt(np.prod(sq)))
    forecast={"shape_labels":shape_labels,"equal_added_events_projected_sq_distance_per_count_squared":float(separation),
              "assumed_added_signal_events":[0,50,100,250],
              "local_score_distances":(np.array([0,50,100,250])*np.sqrt(separation)).tolist(),
              "qualification":"Expected conditional separation on DR2 only, for equal assumed event counts. No physical flux was inferred or tied to LAT."}
    result={"photon_profile":records,"LAT_local_information":diagnostic,"DR2_conditional_forecast":forecast,
            "scope":"Photon-only shared normalization fit under fixed HERMES spectral/spatial families. WCDA uses effective energies and a scenario covariance. The separate DR2 conditional comparison is a forecast, not a product of likelihoods or a transfer from GeV photon flux."}
    (a.out/"cross_instrument_identifiability.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,axes=plt.subplots(1,3,figsize=(11.3,3.55),layout="constrained")
    for index,(name,rec) in enumerate(records.items()):
        v=np.array(rec["curve"])
        axes[index].plot(v[:,0],v[:,1],label="LAT",color="#187471")
        axes[index].plot(v[:,0],v[:,2],label="WCDA",color="#a9582e")
        axes[index].plot(v[:,0],v[:,1]+v[:,2],label="Tied",color="#344d66",linestyle="--")
        axes[index].set(title=name.replace("_"," ").capitalize(),xlabel="Hadronic multiplier",
                        ylabel="Profile cost above separate optimum" if index==0 else None,
                        ylim=(0,40))
    axes[0].legend(frameon=False,fontsize=8)
    axes[2].plot(forecast["assumed_added_signal_events"],forecast["local_score_distances"],
                 "o-",color="#548489")
    axes[2].set(title="DR2 conditional shape forecast",xlabel="Equal assumed signal events",
                ylabel="Local distance [SD]")
    fig.savefig(a.out/"cross_instrument_identifiability.pdf")
    for name,values in records.items():
        print(name,values["lat_photon_hadronic_multiplier"],values["wcda_photon_hadronic_multiplier"],
              values["tied_profile_penalty"],flush=True)


if __name__=="__main__":
    main()
