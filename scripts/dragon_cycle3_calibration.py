"""Calibrate high-rigidity injection corrections and rerun DRAGON2 for both transport laws."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import lsq_linear

from cr_observation_check import diagnostics,local,measure_grid,rebin
from dragon2_models import create_inputs,variant_plan


NOMINAL={"conventional":"base_public_input","radial":"radial_published_parameters"}
MASS=.938272
PIVOT=102.389


def signed_relative(points,grid,z,a):
    rigidity=np.sqrt(points[:,0]*points[:,1])
    full=np.sqrt((z/a*rigidity)**2+MASS**2)
    kinetic=full-MASS
    jac=(z/a)**2*rigidity/full
    pred=rebin(grid[0],local(grid,z,a),kinetic)*jac
    mask=(rigidity>=50)&np.isfinite(pred)&(points[:,2]>0)
    return rigidity[mask],kinetic[mask],pred[mask],points[mask,2],points[mask,3],points[mask,-1]


def fit_source(data,grid,z,a):
    r,t,pred,observed,stat,sys=signed_relative(data,grid,z,a)
    train=np.arange(len(t))%3!=0
    # Add a small model-error floor to avoid treating tabulated systematic
    # errors as the full covariance of the transport model.
    sigma=np.sqrt((stat/observed)**2+(sys/observed)**2+.025**2)
    x=np.column_stack((np.ones(len(t)),np.log(t/PIVOT)))
    y=np.log(observed/pred)
    bounds=([np.log(.72),-.19],[np.log(1.38),.19])
    solution=lsq_linear(x[train]/sigma[train,None],y[train]/sigma[train],bounds=bounds)
    return {"rigidity_GV":r.tolist(),"initial_ratio":(pred/observed).tolist(),
            "training_bin_mask":train.tolist(),"log_amplitude":float(solution.x[0]),
            "flux_tilt":float(solution.x[1]),"objective_training_before":float(np.sum((y[train]/sigma[train])**2)),
            "objective_training_proxy":float(2*solution.cost),
            "measurement_log_uncertainty_plus_model_floor":sigma.tolist()}


def revise_sources(raw,p,he):
    replace={}
    for identifier,pars,abundance in (
        ("1001",p,1.),("2004",he,np.exp(he["log_amplitude"]-p["log_amplitude"])),
    ):
        replace[identifier]=(pars["flux_tilt"],abundance)
    lines=[]
    for line in raw.decode().splitlines():
        fields=line.split()
        if fields and fields[0] in replace:
            tilt,abundance=replace[fields[0]]
            fields[1]=str(float(fields[1])*abundance)
            # Keep the untested low-rigidity index. Tilt all higher
            # segments by the same amount, leaving measured breaks intact.
            for i in range(4,len(fields),2):
                fields[i]=str(float(fields[i])-tilt)
            line="\t".join(fields)
        lines.append(line)
    return ("\n".join(lines)+"\n").encode()


def sha(path):
    with path.open("rb") as raw:
        return hashlib.file_digest(raw,"sha256").hexdigest()


def simulate(name,a,measurements):
    nominal=NOMINAL[name]
    initial=a.old/nominal if a.refine is None else a.old/name
    grid=measure_grid(initial/"output/model.fits.gz")
    p=fit_source(measurements["proton"],grid,1,1)
    he=fit_source(measurements["helium"],grid,2,4)
    bc=diagnostics(grid,measurements)["boron_to_carbon"]["median_predicted_to_measured_ratio"]
    if a.refine is None:
        recipe=variant_plan()[nominal]
    else:
        recipe=json.loads(a.refine.read_text())[name]["actual_propagated_variation"]
    d0=recipe.get("Galaxy/Diffusion/D0_1e28",6.15)*np.clip(bc,.80,1.20)
    norm=recipe.get("CR/ProtNormFlux",.0407)
    variant={**recipe,"Grid/DimR":35,"Grid/DimZ":35,"Grid/NuclearChain/Zmax":8,
             "Algorithm/OpSplit/Nrept":20,"CR/ProtNormFlux":norm*np.exp(p["log_amplitude"]),
             "Galaxy/Diffusion/D0_1e28":float(d0),"Output/feedback":0}
    xml,old_source=create_inputs(a.archive,variant)
    if a.refine is not None:
        old_source=(initial/"model.source.param").read_bytes()
    inject=revise_sources(old_source,p,he)
    root=a.work/name
    (root/"output").mkdir(parents=True,exist_ok=True)
    for folder in ("data","DM"):
        if not (root/folder).exists():
            (root/folder).symlink_to(a.dragon/folder,target_is_directory=True)
    xname=root/"model.xml"
    source=root/"model.source.param"
    saved=root/"output/model.fits.gz"
    if saved.exists() and (xname.read_text()!=xml or source.read_bytes()!=inject):
        raise ValueError(f"Incompatible cached calibrated model {name}")
    xname.write_text(xml)
    source.write_bytes(inject)
    if not saved.exists():
        with (root/"dragon.log").open("w") as log:
            subprocess.run([str(a.dragon/"DRAGON"),"model.xml"],cwd=root,stdout=log,
                           stderr=subprocess.STDOUT,check=True,env={**os.environ,"OMP_NUM_THREADS":"2"})
    new=measure_grid(saved)
    result={"original_grid":nominal if a.refine is None else f"first_calibrated_{name}",
            "source_calibration":{"proton":p,"helium":he},
            "fit_data":"AMS proton/He >= 50 GV, with every third ordered bin held out. B/C diagnostic above 25 GeV/n.",
            "delta_log_normalization_bounds":[float(np.log(.72)),float(np.log(1.38))],
            "delta_index_bounds":[-.19,.19],"B_C_grammage_D0_scale_bounds":[.80,1.20],
            "actual_propagated_variation":variant,"fit_diagnostics_before":diagnostics(grid,measurements),
            "fit_diagnostics_after":diagnostics(new,measurements),
            "product_sha256":{"xml":sha(xname),"source":sha(source),"propagated_grid":sha(saved)}}
    result["voyager_validation"]={}
    for species,z,a_mass in (("proton",1,1),("helium",2,4)):
        data=np.genfromtxt(a.measurements/f"voyager_{species}.csv",delimiter=",",skip_header=1)
        pred=rebin(new[0],local(new,z,a_mass),data[:,2]/1000)
        kept=np.isfinite(pred)
        result["voyager_validation"][species]={"overlapping_bins":int(kept.sum()),
            "median_predicted_to_local_interstellar_measurement":
                float(np.median(pred[kept]/(1000*data[kept,3])))}
    for label,z,aa in (("proton",1,1),("helium",2,4)):
        before=np.array(result["source_calibration"][label]["initial_ratio"])
        _,_,pred,y,_,_=signed_relative(measurements[label],new,z,aa)
        keep=~np.array(result["source_calibration"][label]["training_bin_mask"],bool)
        result["source_calibration"][label]["propagated_ratio"]=(pred/y).tolist()
        result["source_calibration"][label]["held_out_median_absolute_fractional_error"]={
            "before":float(np.median(abs(before[keep]-1))),"after":float(np.median(abs((pred/y)[keep]-1)))}
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("dragon","old","archive","measurements","work","out"):
        parser.add_argument(f"--{name}",type=lambda p:Path(p).resolve(),required=True)
    parser.add_argument("--refine",type=Path,help="Previous Cycle 3 parameter report to update")
    a=parser.parse_args()
    files={"proton":"ams201501_proton.csv","helium":"ams201502_helium.csv","bc":"ams201602_bc.csv",
           "electron":"ams202102_electron.csv","positron":"ams202102_positron.csv"}
    measured={k:np.genfromtxt(a.measurements/v,delimiter=",",skip_header=1) for k,v in files.items()}
    with ThreadPoolExecutor(max_workers=2) as workers:
        items=dict(zip(NOMINAL,workers.map(lambda label:simulate(label,a,measured),NOMINAL)))
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"calibrated_propagation.json").write_text(json.dumps(items,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
    for ax,species in zip(axes,("proton","helium")):
        for label,d in items.items():
            row=d["source_calibration"][species]
            r=row["rigidity_GV"]
            ax.plot(r,row["initial_ratio"],"--",label=f"{label} prior")
            ax.plot(r,row["propagated_ratio"],"-",label=f"{label} rerun")
        ax.set(xscale="log",xlabel="Rigidity [GV]",ylabel="Model / measured flux",title=species.capitalize())
        ax.axhline(1,color="black",linewidth=.7)
    axes[0].legend(frameon=False,fontsize=8)
    fig.savefig(a.out/"calibrated_propagation.pdf")


if __name__=="__main__":
    main()
