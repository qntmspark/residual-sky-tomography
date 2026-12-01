"""Split influential LAT catalog sources and forward-fold spectral alternatives."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import xml.etree.ElementTree as ET

from astropy.io import fits
import numpy as np

from fermi_cycle2_fit import open_inputs
from fermi_cycle2_models import library
from residual_sky.cycle3_stats import PoissonDesign


def prepare(model,out,limit,tilts):
    metadata=json.loads((model/"catalog_roi.json").read_text())
    eligible=[r for r in metadata if r["group"]=="catalog_point"
              and abs(r["longitude_deg"])<89 and abs(r["latitude_deg"])<11]
    brightest=sorted(eligible,key=lambda r:r["test_statistic"],reverse=True)[:limit]
    sources={s.attrib["name"]:s for s in ET.parse(model/"catalog_point.xml").findall("source")}
    out.mkdir(exist_ok=True,parents=True)
    for i,record in enumerate(brightest):
        tag=f"source_{i:02d}"
        record["tag"]=tag
        entry=sources[record["name"]]
        library([entry],out/f"{tag}.xml")
        spec=entry.find("spectrum")
        options={"PowerLaw":("Index",-1),"LogParabola":("alpha",1),
                 "PLSuperExpCutoff4":("IndexS",-1)}
        entry_type=spec.attrib["type"]
        record["spectrum_type"]=entry_type
        if i>=tilts or entry_type not in options:
            continue
        name,soften=options[entry_type]
        changed=[]
        for sign in (-1,1):
            clone=deepcopy(entry)
            param=clone.find(f".//spectrum/parameter[@name='{name}']")
            if param is None:
                continue
            nominal=float(param.attrib["value"])
            adjusted=nominal+sign*soften*.15/float(param.attrib["scale"])
            if not float(param.attrib["min"])<=adjusted<=float(param.attrib["max"]):
                continue
            param.set("value",str(adjusted))
            label=tag+("_hard" if sign<0 else "_soft")
            library([clone],out/f"{label}.xml")
            changed.append(label)
        if len(changed)==2:
            record["spectral_bracket"]=changed
    (out/"selection.json").write_text(json.dumps(brightest,indent=2)+"\n")


def read_fold(folder,tag,shape):
    values=fits.getdata(folder/tag/"prediction.fits").astype(float)
    if values.shape!=shape or np.any(values<0):
        raise ValueError(f"Incompatible response {tag}")
    return values


def fitted_group(n, app, columns):
    exact=PoissonDesign(app.reshape(n.size,-1)).fit(n.ravel())
    mean=app@exact.scale
    active=exact.active
    w=app[...,active].reshape(n.size,-1)/np.sqrt(mean.ravel())[:,None]
    sd=np.zeros(len(columns))
    sd[active]=np.sqrt(np.diag(np.linalg.pinv(w.T@w,hermitian=True,rcond=1e-10)))
    result={"deviance":exact.deviance,"scales":dict(zip(columns,exact.scale.tolist())),
            "conditional_scale_sd":dict(zip(columns,sd.tolist()))}
    return result,mean


def fit(a):
    n,all_sources,names,*_=open_inputs(a.observation,a.base,a.family)
    manifest=json.loads(a.selection.read_text())
    nominal={row["tag"]:read_fold(a.split,row["tag"],n.shape) for row in manifest}
    k=names.index("catalog_point")
    other=np.copy(all_sources)
    difference=other[...,k]-sum(nominal.values())
    if abs(np.minimum(difference,0)).sum()>.0002*sum(value.sum() for value in nominal.values()):
        raise ValueError("Per-source sum disagrees with the grouped point-source response")
    other[...,k]=np.maximum(difference,0)
    individual=np.stack([*np.moveaxis(other,-1,0),*nominal.values()],axis=-1)
    shape=np.stack([*np.moveaxis(other,-1,0),*[
        read_fold(a.split,label,n.shape) for row in manifest
        for label in row.get("spectral_bracket",[row["tag"]])]],axis=-1)
    brackets=[label for row in manifest for label in row.get("spectral_bracket",[row["tag"]])]
    scenarios={"catalog_groups":fitted_group(n,all_sources,names),
               "individual_fixed_shape":fitted_group(n,individual,[*names,*nominal]),
               "individual_bracketed_shape":fitted_group(n,shape,[*names,*brackets])}
    from fermi_cycle2_fit import grid
    with fits.open(a.observation/"counts.fits") as h:
        pos=grid(h[0])
        lon=pos.l.wrap_at("180d").value
        lat=pos.b.value
    neighborhoods=np.zeros(n.shape[1:],bool)
    for row in manifest:
        close=(np.hypot((lon-row["longitude_deg"])*np.cos(np.deg2rad(lat)),
                        lat-row["latitude_deg"])<=1.4)
        neighborhoods|=close
    from residual_sky.residuals import poisson_residuals
    for result,prediction in scenarios.values():
        d=poisson_residuals(n,prediction)["deviance"]
        result["source_neighborhood_deviance"]=float(np.square(d[:,neighborhoods]).sum())
        result["other_sky_deviance"]=float(np.square(d[:,~neighborhoods]).sum())
    a.out.mkdir(exist_ok=True,parents=True)
    payload={"selected_sources":manifest,"source_neighborhood_threshold_degrees":1.4,
             "observed_count":int(n.sum()),"tested_foreground":a.family,
             "models":{k:v[0] for k,v in scenarios.items()},
             "scope":"Rank catalog candidates by catalog test statistic in the fit window. "
                     "Remove their individually folded nominal maps from the common point-source group. "
                     "Bracketed amplitudes mix two physically folded spectra with continuous nonnegative coefficients."}
    (a.out/"individual_catalog_sources.json").write_text(json.dumps(payload,indent=2)+"\n")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    prep=sub.add_parser("prepare")
    prep.add_argument("--model",type=Path,required=True)
    prep.add_argument("--out",type=Path,required=True)
    prep.add_argument("--limit",type=int,default=8)
    prep.add_argument("--tilts",type=int,default=4)
    run=sub.add_parser("fit")
    for key in ("observation","base","split","selection","out"):
        run.add_argument(f"--{key}",type=Path,required=True)
    run.add_argument("--family",default="base_min")
    a=parser.parse_args()
    if a.command=="prepare":
        prepare(a.model,a.out,a.limit,a.tilts)
    else:
        fit(a)


if __name__=="__main__":
    main()
