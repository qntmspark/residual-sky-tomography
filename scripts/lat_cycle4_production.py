"""Fit the production LAT foreground bank and evaluate the frozen convergence gates."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fermi_cycle2_fit import figures, grid, open_inputs
from lat_cycle3_atlas import export_atlas
from lat_cycle4_schedule import CASES, observations, SHARED
from residual_sky.cycle3_stats import PoissonDesign, Refit
from residual_sky.identifiability import ComponentsFit, poisson_nll
from residual_sky.residuals import poisson_residuals


CORE = ("hadronic_hi","hadronic_h2","inverse_compton","bremsstrahlung","isotropic",
        "bipolar_basis","catalog_point","catalog_extended")
QUARTILES = ("PSF0","PSF1","PSF2","PSF3")
KINDS = ("released","original","calibrated")


@dataclass
class Selection:
    counts: np.ndarray
    shared: dict
    response: Path
    keep: np.ndarray
    metadata: tuple
    regions: dict


def counts_template(root, key, shape):
    path=root/key/"prediction.fits"
    value=fits.getdata(path).astype(float)
    if value.shape!=shape or np.any(~np.isfinite(value) | (value<0)):
        raise ValueError(f"Invalid detector-space template: {path}")
    return value


def selection_data(cache,key):
    old,previous,current=(cache/f"cycle{x}" for x in (2,3,4))
    observation,_=observations(cache)[key]
    response=current/f"fold_{key}"
    shortcut={"SOURCE":previous/"fold_lat262","early":old/"fold104","late":previous/"fold_lat158_late"}
    base=shortcut.get(key,response)
    separate={"early":previous/"bright_fold104","late":previous/"bright_fold158"}.get(key,response)
    with fits.open(observation/"counts.fits") as data:
        counts=data[0].data.astype(np.int32)
        center=grid(data[0]).galactic
    keep=fits.getdata(previous/"results/lat104/base_min_full.fits","SOURCE_KEEP").astype(bool)
    if keep.shape!=counts.shape[-2:]:
        raise ValueError("Source mask and observing grids differ")
    longitude=(center.l.deg+180)%360-180
    latitude=center.b.deg
    regions={"full":np.ones_like(keep),"retained":keep,
             "no_center":(abs(longitude)>=8)|(abs(latitude)>=4),
             "west":longitude<-30,"inner":abs(longitude)<30,"east":longitude>30,
             "off_plane":abs(latitude)>=7}
    keys=(*SHARED,"isotropic","bipolar_basis","catalog_point","catalog_extended")
    shared={name:counts_template(base,tag,counts.shape) for name,tag in zip(CORE[2:],keys)}
    models=json.loads((previous/"bright_models/selection.json").read_text())
    independent={}
    bracketed={}
    for source in models:
        tag=source["tag"]
        independent[tag]=counts_template(separate,tag,counts.shape)
        for alternate in source.get("spectral_bracket",[tag]):
            bracketed[alternate]=counts_template(separate,alternate,counts.shape)
    point=shared["catalog_point"]-sum(independent.values())
    error=np.abs(np.minimum(point,0.)).sum()/sum(x.sum() for x in independent.values())
    if error>2e-4:
        raise ValueError(f"Grouped and individual source folds differ in {key}: {error}")
    shared["catalog_point_remainder"]=np.maximum(point,0.)
    base_data=open_inputs(observation,base,"base_min") if key in shortcut else None
    metadata=base_data[3:] if base_data is not None else None
    return Selection(counts,shared,response,keep,metadata,regions),independent,bracketed


def design(obs,case,nside,bright,mode):
    had={f"hadronic_{tag}":counts_template(obs.response,f"{tag}_{case}_{nside}",obs.counts.shape)
         for tag in ("hi","h2")}
    names=(*CORE[:-2],("catalog_point" if mode=="grouped" else "catalog_point_remainder"),"catalog_extended")
    all_components={**had,**obs.shared,**bright}
    names=(*names,*bright)
    return np.stack([all_components[n] for n in names],axis=-1),names


def supported_fit(counts, templates, fixed=None, start=None):
    """Columns that are identically zero in a region carry no fitted information."""
    support=np.any(templates>0,axis=0)
    initial=np.asarray(start)[support] if start is not None else None
    fit=PoissonDesign(templates[:,support]).fit(counts,fixed=fixed,start=initial)
    scale=np.zeros(templates.shape[-1])
    active=np.zeros(templates.shape[-1],bool)
    scale[support]=fit.scale
    active[support]=fit.active
    return Refit(scale,active,fit.kkt_error,fit.deviance)


def fit_one(n,x,keep):
    mask=np.broadcast_to(keep,n.shape)
    result=supported_fit(n[mask],x[mask])
    model=x@result.scale
    return result,model


def report_count_fit(result, names, model, keep, counts):
    spatial=np.broadcast_to(keep,counts.shape)
    return {"selected_photons":int(counts[spatial].sum()),"deviance":result.deviance,
            "scales":dict(zip(names,result.scale.tolist())),"active":result.active.tolist(),
            "projected_gradient":result.kkt_error,
            "predicted_counts_by_band":model.reshape(4,4,-1).sum(axis=(1,2)).tolist()}


def contrast_gate(Dcoarse,Dfine,config):
    absolute=abs(Dfine-Dcoarse)
    relative=absolute/max(abs(Dfine),1e-12)
    stable=np.sign(Dfine)==np.sign(Dcoarse)
    return {"nside512":Dcoarse,"nside1024":Dfine,"absolute_drift":absolute,"relative_drift":relative,
            "same_sign":bool(stable),"passes":bool(stable and absolute<=config["contrast_absolute_drift_max"]
                                                and relative<=config["contrast_relative_drift_max"])}


def component_metrics(before,after):
    base=np.abs(after).sum()
    if base<=0:
        raise ValueError("Fine component is empty")
    s=after.reshape(4,4,-1).sum(axis=(1,2))
    delta=(before-after).reshape(4,4,-1).sum(axis=(1,2))
    return {"relative_l1":float(np.abs(before-after).sum()/base),
            "relative_band_totals":(delta/s).tolist()}


def power(image):
    wy=np.hanning(image.shape[0])
    wx=np.hanning(image.shape[1])
    kx=np.fft.rfftfreq(image.shape[1])
    ky=np.fft.fftfreq(image.shape[0])
    freq=np.hypot(kx[None,:],ky[:,None])
    bins=np.digitize(freq,[.04,.08,.16,.32,.64])
    v=np.abs(np.fft.rfft2((image-image.mean())*wy[:,None]*wx[None,:]))**2
    return np.bincount(bins.ravel(),weights=v.ravel(),minlength=6).tolist()


def joint_design(designs,names,region,observations_):
    output=[]
    values=[]
    common=[i for i,name in enumerate(names) if name!="isotropic"]
    iso=names.index("isotropic")
    for i,(key,x) in enumerate(designs.items()):
        obs=observations_[key]
        mask=np.broadcast_to(obs.regions[region],obs.counts.shape)
        selected=x[mask]
        iso_columns=np.zeros((len(selected),len(designs)))
        iso_columns[:,i]=selected[:,iso]
        output.append(np.column_stack((selected[:,common],iso_columns)))
        values.append(obs.counts[mask])
    return np.concatenate(values),np.vstack(output),tuple([*[names[i] for i in common],
                                                            *[f"isotropic_{key}" for key in designs]])


def write_compatible_atlas(folder,obs,x,names,case,details,region):
    r,mu=details
    keep=np.broadcast_to(obs.regions[region],obs.counts.shape)
    chosen=x[keep]
    weighted=chosen/np.sqrt(mu[keep])[:,None]
    information=weighted.T@weighted
    covariance=np.zeros_like(information)
    a=np.ix_(r.active,r.active)
    covariance[a]=np.linalg.pinv(information[a],hermitian=True,rcond=1e-10)
    fit=ComponentsFit(r.scale,mu,poisson_nll(obs.counts[keep],mu[keep]),information,covariance,
                      int(np.linalg.matrix_rank(information[a],hermitian=True)),r.active,r.kkt_error)
    path=folder/f"{case}_{region}.fits"
    export_atlas(path,(obs.counts,x,list(names),*obs.metadata),case,obs.keep,
                 "masked" if region=="retained" else region,(fit,mu,keep))


def extrapolation(data,transfers):
    table={}
    for case,(train,train_names,target,target_names) in transfers.items():
        if train_names!=target_names:
            raise ValueError("Epochs must carry corresponding normalization and source terms")
        free=[i for i,tag in enumerate(train_names) if tag=="isotropic" or tag.startswith("source_")]
        fixed=[i for i in range(len(train_names)) if i not in free]
        simulations={}
        for first,second in (("early","late"),("late","early")):
            a,b=(train,target) if first=="early" else (target,train)
            old=data[first]
            new=data[second]
            report={}
            for region in ("full","retained"):
                r,_=fit_one(old.counts,a,old.regions[region])
                mask=np.broadcast_to(new.regions[region],new.counts.shape)
                expected=b[mask][:,fixed]@r.scale[fixed]
                pred=supported_fit(new.counts[mask],b[mask][:,free],fixed=expected)
                separately,_=fit_one(new.counts,b,new.regions[region])
                deviance=pred.deviance
                report[region]={"prediction_deviance":deviance,"independent_refit_deviance":separately.deviance,
                                "transfer_penalty":deviance-separately.deviance,
                                "free_target_columns":[train_names[i] for i in free]}
            simulations[f"{first}_to_{second}"]=report
        table[case]=simulations
    return table


def run(a):
    config=json.loads(a.config.read_text())
    a.out.mkdir(parents=True,exist_ok=True)
    data={k:selection_data(a.cache,k) for k in a.selections}
    all_reports={}
    for key,(obs,individual,bracketed) in data.items():
        fits_by_ns={}
        scores={}
        count_shapes={}
        region_design=("full","retained",*([k for k in obs.regions if k not in ("full","retained")]
                                           if key in ("SOURCE","early","late") else []))
        for case in a.cases:
            per_case={}
            previous=None
            for nside in a.nside:
                x,names=design(obs,case,nside,bracketed,"bracketed")
                results={}
                for region in region_design:
                    selected=obs.regions[region]
                    fit,mu=fit_one(obs.counts,x,selected)
                    results[region]=report_count_fit(fit,names,mu,selected,obs.counts)
                    if (key in ("SOURCE","early","late") and nside==a.atlas_level
                            and case.startswith("calibrated") and region in ("full","retained")):
                        atlas=a.out if key=="SOURCE" else a.out/key
                        atlas.mkdir(exist_ok=True,parents=True)
                        write_compatible_atlas(atlas,obs,x,names,case,(fit,mu),region)
                        if key=="SOURCE" and case=="calibrated_base" and region=="full":
                            figures(a.out,obs.counts,mu,obs.metadata[-1],x,fit.scale,names,obs.metadata[1])
                    if region=="full":
                        d=poisson_residuals(obs.counts,mu)["deviance"]
                        grouped=mu.reshape(4,4,*mu.shape[1:]).sum(axis=1)
                        results[region]["windowed_count_power"]=[power(x) for x in grouped]
                        if previous is not None:
                            old_x,old_residual=previous
                            checks={tag:component_metrics(old_x[...,i],x[...,i]) for i,tag in enumerate(names[:2])}
                            for rec in checks.values():
                                rec["passes"]=bool(rec["relative_l1"]<=config["component_relative_l1_max"] and
                                    max(abs(i) for i in rec["relative_band_totals"])<=config["component_band_total_fraction_max"])
                            count_shapes[case]=checks
                            results[region]["max_abs_voxel_deviance_residual_change"]=float(np.max(abs(d-old_residual)))
                        previous=(x,d)
                if nside==max(a.nside) and key in ("SOURCE","early","late"):
                    results["source_model_sensitivity"]={}
                    for mode,extra in (("grouped",{}),("individual",individual)):
                        alt,alt_names=design(obs,case,nside,extra,mode)
                        fit,mu=fit_one(obs.counts,alt,obs.regions["full"])
                        results["source_model_sensitivity"][mode]=report_count_fit(fit,alt_names,mu,obs.regions["full"],obs.counts)
                per_case[str(nside)]=results
            fits_by_ns[case]=per_case
        for prefix in KINDS:
            base,radial=f"{prefix}_base",f"{prefix}_radial"
            if base not in fits_by_ns or radial not in fits_by_ns:
                continue
            scores[prefix]={}
            for region in region_design:
                ds=[fits_by_ns[radial][str(ns)][region]["deviance"]-fits_by_ns[base][str(ns)][region]["deviance"]
                    for ns in a.nside]
                scores[prefix][region]=contrast_gate(*ds,config) if len(ds)==2 else {"delta":ds[0]}
            if key in ("SOURCE","early","late"):
                finest=str(max(a.nside))
                scores[prefix]["source_model_sensitivity"]={
                    mode:fits_by_ns[radial][finest]["source_model_sensitivity"][mode]["deviance"]-
                    fits_by_ns[base][finest]["source_model_sensitivity"][mode]["deviance"]
                    for mode in ("grouped","individual")}
        all_reports[key]={"fits":fits_by_ns,"contrasts":scores,"component_convergence":count_shapes}
        if key=="SOURCE":
            archive={"counts":obs.counts,"retained":obs.keep}
            shape=obs.counts.shape
            names=(*CORE[:-2],"catalog_point_remainder","catalog_extended",*bracketed)
            columns={**obs.shared,**bracketed}
            archive["nuisance"]=np.stack([columns[n].astype(np.float32) for n in names[2:]],axis=-1)
            archive["names"]=np.asarray(names)
            for case in a.cases:
                for nside in a.nside:
                    archive[f"{case}_{nside}"]=np.stack([
                        counts_template(obs.response,f"{gas}_{case}_{nside}",shape).astype(np.float32)
                        for gas in ("hi","h2")],axis=-1)
            np.savez_compressed(a.out/"source_response_bank.npz",**archive)
        print(key,"complete",flush=True)
    if set(QUARTILES)<=data.keys():
        result={}
        for case in a.cases:
            result[case]={}
            for n in a.nside:
                designs={}
                for key in QUARTILES:
                    obs,_,spectra=data[key]
                    designs[key],names=design(obs,case,n,spectra,"bracketed")
                result[case][str(n)]={}
                for region in ("full","retained"):
                    y,x,tags=joint_design(designs,names,region,{key:data[key][0] for key in QUARTILES})
                    individual={k:all_reports[k]["fits"][case][str(n)][region]["scales"] for k in QUARTILES}
                    guess={tag:np.median([q[tag] for q in individual.values()]) for tag in names if tag!="isotropic"}
                    guess.update({f"isotropic_{key}":q["isotropic"] for key,q in individual.items()})
                    initial=[guess[tag] for tag in tags]
                    fit=supported_fit(y,x,start=initial)
                    result[case][str(n)][region]={"deviance":fit.deviance,"scales":dict(zip(tags,fit.scale.tolist())),
                                                     "selected_photons":int(y.sum())}
        contrast={}
        for kind in KINDS:
            if f"{kind}_radial" not in result or f"{kind}_base" not in result:
                continue
            contrast[kind]={}
            for region in ("full","retained"):
                ds=[result[f"{kind}_radial"][str(n)][region]["deviance"]-
                    result[f"{kind}_base"][str(n)][region]["deviance"] for n in a.nside]
                contrast[kind][region]=contrast_gate(*ds,config) if len(ds)==2 else {"delta":ds[0]}
        all_reports["PSF_joint"]={"fits":result,"contrasts":contrast}
    if {"early","late"}<=data.keys():
        reference=max(a.nside)
        pairs={}
        for case in a.cases:
            pairs[case]=(*design(data["early"][0],case,reference,data["early"][2],"bracketed"),
                         *design(data["late"][0],case,reference,data["late"][2],"bracketed"))
        all_reports["cross_epoch"]=extrapolation({k:v[0] for k,v in data.items()},pairs)
    report={"results":all_reports,"configuration":config,
            "scope":"Each single selection independently fits the data. Only the joint PSF fit sums disjoint observations. "
                    "CLEAN and SOURCE overlap. Positive spectral-bracket mixtures and individual bright-source terms "
                    "are applied in the production contrasts. Cross-epoch source and isotropic terms are profiled at the target."}
    (a.out/"production_likelihood.json").write_text(json.dumps(report,indent=2)+"\n")
    if a.nside:
        fig,ax=plt.subplots(figsize=(8.6,4.7),layout="constrained")
        items=[(k,z) for k,z in all_reports.items() if "contrasts" in z]
        for i,(kind,color) in enumerate(zip(KINDS,("#2e687a","#c06b37","#5e7850"))):
            rows=[(j,tab["contrasts"][kind]["full"]) for j,(_,tab) in enumerate(items) if kind in tab["contrasts"]]
            if rows:
                ix=[j+(i-1)*.23 for j,_ in rows]
                v=[d.get("nside1024",d.get("delta")) for _,d in rows]
                ax.scatter(ix,v,color=color,label=kind.capitalize(),s=32)
        ax.set(xticks=np.arange(len(items)),xticklabels=[k for k,_ in items],ylabel="Radial minus conventional deviance")
        ax.axhline(0,color="#535353",linewidth=.7)
        ax.legend(frameon=False,ncols=3)
        fig.savefig(a.out/"production_contrasts.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for item in ("cache","config","out"):
        p.add_argument("--"+item,type=Path,required=True)
    p.add_argument("--selections",nargs="+",default=("SOURCE","early","late",*QUARTILES,"CLEAN"))
    p.add_argument("--cases",nargs="+",choices=CASES,default=CASES)
    p.add_argument("--nside",type=int,nargs="+",choices=(64,512,1024),default=[512,1024])
    p.add_argument("--atlas-level",type=int,choices=(64,512,1024),default=1024)
    arguments=p.parse_args()
    if len(arguments.nside)>1 and (len(arguments.nside)!=2 or set(arguments.nside)!={512,1024}):
        p.error("Use one angular level or the frozen comparison between 512 and 1024")
    arguments.nside=sorted(arguments.nside)
    run(arguments)
