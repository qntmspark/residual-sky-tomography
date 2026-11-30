"""Audit propagated local spectra, public numerical references and grid convergence."""
import argparse
import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator


def load_grid(hdus):
    h=hdus[0].header
    energy=h["EKMIN"]*h["EKIN_FAC"]**np.arange(h["DIME"])
    radius=np.linspace(h["RMIN"],h["RMAX"],h["DIMR"])
    z=np.linspace(h["ZMIN"],h["ZMAX"],h["DIMZ"])
    nuclei={}
    for entry in hdus[1:]:
        data=entry.data
        z_num,a=entry.header.get("Z_"),entry.header.get("A")
        if data.shape!=(len(z),len(radius),len(energy)) or z_num is None or a is None:
            raise ValueError("Unexpected DRAGON2 FITS format")
        kind=(z_num,a)
        nuclei[kind]=nuclei.get(kind,0)+np.asarray(data,dtype=float)
    return energy,radius,z,nuclei


def measure_grid(path):
    with fits.open(path) as images:
        return load_grid(images)


def reference_grid(archive,member):
    with ZipFile(archive) as z:
        compressed=z.read(member)
        with fits.open(BytesIO(gzip.decompress(compressed))) as images:
            return load_grid(images)


def local(grid, z_n, a, radius=8.3, height=0.):
    e,r,z,f=grid
    if (z_n,a) not in f:
        return np.zeros(len(e))
    return RegularGridInterpolator((z,r),f[(z_n,a)])([[height,radius]])[0]


def rebin(e,flux,targets):
    use=flux>0
    if np.count_nonzero(use)<2:
        return np.full(len(targets),np.nan)
    return np.exp(np.interp(np.log(targets),np.log(e[use]),np.log(flux[use]),left=np.nan,right=np.nan))


def diagnostics(grid, measured):
    e=grid[0]
    v={}
    for name,z,a in (("proton",1,1),("helium",2,4)):
        source=measured.get(name)
        if source is None:
            continue
        lo,hi,y=source[:,0],source[:,1],source[:,2]
        r=np.sqrt(lo*hi)
        Ep=np.sqrt((z*r/a)**2+.938272**2)
        t=Ep-.938272
        Jacob=(z/a)**2*r/Ep
        pred=rebin(e,local(grid,z,a),t)*Jacob
        valid=(r>=50)&np.isfinite(pred)&(y>0)
        v[name]=measurement_difference(pred[valid],y[valid],"count_ams_bins_above_50_GV")
    for name, z in (("electron",-1),("positron",1)):
        source=measured[name]
        t,y=source[:,2]-.000511,source[:,6]
        pred=rebin(e,local(grid,z,0),t)
        valid=(t>=30)&np.isfinite(pred)&(y>0)
        v[name]=measurement_difference(pred[valid],y[valid],"count_ams_bins_above_30_GeV")
    source=measured["bc"]
    t=np.sqrt(source[:,0]*source[:,1])
    pred=rebin(e,ratio(grid,5,6),t)
    valid=(t>=25)&np.isfinite(pred)&(source[:,2]>0)
    v["boron_to_carbon"]=measurement_difference(pred[valid],source[valid,2],"count_ams_bins_above_25_GeV_per_nucleon")
    return v


def measurement_difference(pred, measured, label):
    if not pred.size:
        return {label:0}
    ratios=pred/measured
    return {label:int(len(ratios)), "median_predicted_to_measured_ratio":float(np.median(ratios)),
            "median_percent_absolute_difference":float(np.median(np.abs(ratios-1))*100),
            "shape_rms_log_ratio":float(np.std(np.log(ratios)))}


def ratio(grid,z1,z2):
    e,_,_,species=grid
    left=sum((local(grid,z,a) for z,a in species if z==z1),start=np.zeros(len(e)))
    right=sum((local(grid,z,a) for z,a in species if z==z2),start=np.zeros(len(e)))
    return np.divide(left,right,out=np.full_like(left,np.nan),where=right>0)


def compare(a,b):
    target=np.geomspace(5,1e5,120)
    ratio={}
    for name,z,a_num in (("protons",1,1),("helium",2,4),("electrons",-1,0),("positrons",1,0)):
        ref=rebin(a[0],local(a,z,a_num),target)
        test=rebin(b[0],local(b,z,a_num),target)
        valid=np.isfinite(ref)&np.isfinite(test)
        if valid.any():
            dev=test[valid]/ref[valid]-1
            ratio[name]={"median_fractional_error":float(np.median(np.abs(dev))),
                         "max_fractional_error":float(np.max(np.abs(dev)))}
    return ratio


def sha(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("base_archive","radial_archive","runs","measurements","out"):
        p.add_argument(f"--{key.replace('_','-')}",type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    ref={
      "base":reference_grid(a.base_archive,"Basemodel_Min.fits.gz"),
      "radial":reference_grid(a.radial_archive,"GammaOptimized-DA0.04DB0.17_v2Min.fits.gz"),
    }
    files=list(sorted(a.runs.glob("*/completed.json")))
    ams={s:np.loadtxt(a.measurements/f"ams20150{i}_{s}.csv",delimiter=",",skiprows=1)
         for i,s in ((1,"proton"),(2,"helium"))}
    for name,filename in (("electron","ams202102_electron.csv"),("positron","ams202102_positron.csv"),
                          ("bc","ams201602_bc.csv")):
        ams[name]=np.genfromtxt(a.measurements/filename,delimiter=",",skip_header=1)
    voyager={s:np.loadtxt(a.measurements/f"voyager_{s}.csv",delimiter=",",skiprows=1)
             for s in ("proton","helium")}
    labels={"trial_base":"Conventional benchmark","trial_radial":"Radial benchmark",
            "base_public_input":"Conventional public input","radial_published_parameters":"Radial public-parameter model"}
    payload={"published_density_comparison":{},"new_grid_comparison":{},"ams02":{},
             "voyager":{},"input_hashes":{"base":sha(a.base_archive),"gamma_optimized":sha(a.radial_archive)},
             "spectrum_normalization":"Differential flux per GeV per nucleon; AMS p/He geometric bin centers converted from rigidity with dT/dR above 50 GV; leptons use measured characteristic energies above 30 GeV; B/C uses kinetic energy per nucleon above 25 GeV.",
             "run_count":len(files)}
    fig,axes=plt.subplots(2,3,figsize=(11.2,6.7),layout="constrained")
    for name,model in ref.items():
        e=model[0]
        for index,(z,a_n) in enumerate(((1,1),(2,4),(-1,0),(1,0))):
            val=local(model,z,a_n)
            use=(e>.2)&(e<1e6)&(val>0)
            axes.flat[index].plot(e[use],val[use]*e[use]**2.65,lw=1.5,
                                  label="Published "+name,alpha=.8)
        bc=ratio(model,5,6)
        if np.isfinite(bc).any():
            axes.flat[4].plot(e,bc,label="Published "+name)
        x=[.3,1,2,4,6,8.3,10,11.8]
        idx=int(np.argmin(np.abs(e-10000)))
        profile=np.array([local(model,1,1,radius=r)[idx] for r in x])
        axes.flat[5].plot(x,profile/profile[5],label="Published "+name)
    for entry in files:
        value=json.loads(entry.read_text())
        name=value["case"]; family="radial" if "radial" in name else "base"
        model=measure_grid(entry.parent/value["density_file"])
        payload["published_density_comparison"][name]=compare(ref[family],model)
        payload["ams02"][name]=diagnostics(model,ams)
        payload["voyager"][name]={}
        for s,v in voyager.items():
            z,a_n={"proton":(1,1),"helium":(2,4)}[s]
            estimate=rebin(model[0],local(model,z,a_n),v[:,2]/1000)
            valid=np.isfinite(estimate)
            if valid.any():
                payload["voyager"][name][s]={"overlapping_bins":int(valid.sum()),
                    "median_model_to_measured_ratio":float(np.median(estimate[valid]/(1000*v[valid,3])))}
        if name not in labels:
            continue
        e=model[0]
        for index,(z,a_n) in enumerate(((1,1),(2,4),(-1,0),(1,0))):
            v=local(model,z,a_n)
            use=(e>.2)&(e<1e6)&(v>0)
            axes.flat[index].plot(e[use],v[use]*e[use]**2.65,linestyle="--",linewidth=1,
                                  label=labels[name])
        bc=ratio(model,5,6)
        if np.isfinite(bc).any():
            axes.flat[4].plot(e,bc,linestyle="--",label=labels[name])
        x=[.3,1,2,4,6,8.3,10,11.8]
        idx=int(np.argmin(np.abs(e-10000)))
        profile=np.array([local(model,1,1,radius=r)[idx] for r in x])
        axes.flat[5].plot(x,profile/profile[5],linestyle="--",label=labels[name])
    for index,(s,z,a_n) in enumerate((("proton",1,1),("helium",2,4))):
        rigid=np.sqrt(ams[s][:,0]*ams[s][:,1])
        total_e=np.sqrt((z/a_n*rigid)**2+.938272**2)
        t=total_e-.938272
        jac=(z/a_n)**2*rigid/total_e
        sel=rigid>=50
        axes.flat[index].scatter(t[sel],ams[s][sel,2]/jac[sel]*t[sel]**2.65,s=6,color="black",label="AMS-02")
        vv=voyager[s]
        t=vv[:,2]/1000
        axes.flat[index].scatter(t,vv[:,3]*1000*t**2.65,s=8,color="#978243",label="Voyager 1")
    for index,name in ((2,"electron"),(3,"positron")):
        t=ams[name][:,2]-.000511
        use=(t>=30)&np.isfinite(ams[name][:,6])
        axes.flat[index].scatter(t[use],ams[name][use,6]*t[use]**2.65,s=6,color="black")
    bc=ams["bc"]
    axes.flat[4].scatter(np.sqrt(bc[:,0]*bc[:,1]),bc[:,2],s=6,color="black")
    for index,ax in enumerate(axes.flat):
        ax.set_title(("Protons","Helium","Electrons","Positrons","Boron / carbon","10 TeV proton radial profile")[index])
        if index<5:
            ax.set(xscale="log",yscale="log",xlabel="Kinetic energy per nucleon [GeV]",xlim=(.2,1e6))
            if index<4:
                ax.set_ylabel(r"$T^{2.65} J(T)$")
        else:
            ax.set(xlabel="Galactocentric radius [kpc]",ylabel="Flux / local flux")
    handles,caption=axes.flat[0].get_legend_handles_labels()
    fig.legend(handles,caption,ncols=3,loc="outside lower center",fontsize=8,frameon=False)
    fig.savefig(a.out/"cosmic_ray_spectra.pdf")
    for family in ("base","radial"):
        anchor=next((f for f in files if f.parent.name==f"trial_{family}"),None)
        if not anchor: continue
        info=json.loads(anchor.read_text())
        nominal=measure_grid(anchor.parent/info["density_file"])
        for comparison in ("fine_space","fine_energy","long_integration","radius_large"):
            path=a.runs/f"trial_{family}_{comparison}"/"completed.json"
            if path.exists():
                record=json.loads(path.read_text())
                adjusted=measure_grid(path.parent/record["density_file"])
                payload["new_grid_comparison"][f"{family}_{comparison}"]=compare(nominal,adjusted)
    (a.out/"cosmic_ray_spectra.json").write_text(json.dumps(payload,indent=2)+"\n")
    print(f"{len(files)} completed grids included",flush=True)


if __name__=="__main__":
    main()
