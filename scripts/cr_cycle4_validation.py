"""Validate DRAGON2 nuclear spectra with CALET, DAMPE, CREAM, and the LHAASO knee."""

import argparse
import json
from pathlib import Path
import re

from astropy.io import fits
from lxml import html
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import lsq_linear

from cr_observation_check import local,measure_grid,rebin
from dragon_cycle3_calibration import sha


SOURCES={
 "calet_proton.fits.gz":"https://heasarc.gsfc.nasa.gov/FTP/calet/data/ccal/calsp/ccal_proton_flux_211231.fits.gz",
 "calet_helium.fits.gz":"https://heasarc.gsfc.nasa.gov/FTP/calet/data/ccal/calsp/ccal_helium_flux_220430.fits.gz",
 "dampe_proton.html":"https://pmc.ncbi.nlm.nih.gov/articles/PMC6868675/",
 "dampe_helium.html":"https://arxiv.org/html/2105.09073v2",
 "cream3.html":"https://arxiv.org/html/1704.02512",
 "lhaaso_knee_p.html":"https://arxiv.org/html/2505.14447v2",
 "lhaaso_knee_he.html":"https://arxiv.org/html/2511.05013v2",
}
MASSES={"proton":(1,1),"helium":(2,4)}
MASS=.938272


def web_rows(file,identity):
    root=html.fromstring(file.read_text())
    selected=root.xpath(identity)
    if len(selected)!=1:
        raise ValueError(f"Wrong table in {file.name}")
    table=selected[0]
    for node in table.xpath('.//*[local-name()="annotation" or local-name()="annotation-xml"]'):
        node.drop_tree()
    for power in table.xpath('.//*[local-name()="msup"]'):
        if len(power)==2:
            value="".join(power[0].itertext())+"^"+"".join(power[1].itertext())
            repl=html.Element("span")
            repl.text=value
            repl.tail=power.tail
            power.getparent().replace(power,repl)
    clean=lambda x:"".join(x.split()).replace("−","-")
    return [[clean(c.text_content()) for c in r.xpath("./td|./th")] for r in table.xpath(".//tr")]


def scalar(text):
    x=text.replace("×","*").replace(",", "").replace("−","-")
    if re.fullmatch(r"10\^?[+-]\d+",x):
        return float(10**float(x[2:].lstrip("^")))
    if x.startswith("10^"):
        return float(10**float(x[3:]))
    if "*10^" in x:
        number,power=x.split("*10^")
        return float(number)*10**float(power)
    return float(x)


def flux(text):
    text=text.strip()
    if "×" in text:
        content,scale=text.rsplit("×",1)
        power=scalar(scale)
    else:
        content,power=text,1.
    raw=content.strip("()")
    if "±" in raw:
        return power*np.array([scalar(s) for s in raw.split("±")])
    fields=[float(x) for x in re.findall(r"[+-]?[0-9]+(?:\.[0-9]+)?",raw)]
    if len(fields)==3:
        return power*np.array([fields[0],(abs(fields[1])+abs(fields[2]))/2])
    raise ValueError(f"Unrecognized flux values: {text}")


def data_file(path,name):
    file=path/name
    if name.startswith("calet"):
        with fits.open(file,checksum=True) as h:
            d=h["SPECTRUM"].data
            low,high,energy=d["EMIN"],d["EMAX"],d["ENERGY"]
            stat=d["STATERR_FL"]
            measurement=d["FLUX"]
            sigma=np.sqrt(stat**2+d["SYSERR_FLNORM"]**2+((d["SYSERR_FL_L"]+d["SYSERR_FL_U"])*.5)**2)
        # The helium table labels the reported characteristic energy GeV/n in
        # the FITS header, but the value is inside its tabulated GeV total
        # energy bin. The publication uses the 40 GeV total energy threshold.
        if not np.all((energy>=low)&(energy<=high)):
            raise ValueError(f"Characteristic energies outside measured bins: {name}")
        species="proton" if "proton" in name else "helium"
        return [(species,np.c_[low,high,energy,measurement,sigma])]
    if name=="dampe_proton.html":
        rows=web_rows(file,'//table[contains(@class,"content")]')
        if len(rows)<10:
            raise ValueError("DAMPE proton table is incomplete")
        records=[]
        for e,lower,higher,f in rows[1:]:
            v=flux(f)
            records.append([scalar(lower),scalar(higher),scalar(e),v[0],np.linalg.norm(v[1:])])
        return [("proton",np.array(records))]
    if name=="dampe_helium.html":
        rows=web_rows(file,'//table[@id="S1.T2.8"]')
        return [("helium",np.array([[1000*float(lo),1000*float(hi),1000*float(e),
                                    (v:=flux(f))[0],np.linalg.norm(v[1:])]
                                   for lo,hi,e,f in rows[2:] if lo and f]))]
    if name=="cream3.html":
        output=[]
        for species,id_,mass in (("proton","S4.T1.2",1),("helium","S4.T2.2",4)):
            rows=web_rows(file,f'//table[@id="{id_}"]')
            records=[]
            for lo,hi,f in rows[2:]:
                if not lo or not hi or not f:
                    continue
                l,h=mass*scalar(lo),mass*scalar(hi)
                v=flux(f)/mass
                # Statistical errors are tabulated; add 10% calibration/model floor later.
                records.append([l,h,np.sqrt(l*h),v[0],np.linalg.norm(v[1:])])
            output.append((species,np.array(records)))
        return output
    kind,identity,index=("proton","S6.T2.5",2) if name.endswith("_p.html") else ("helium","S4.T5.2",1)
    rows=web_rows(file,f'//table[@id="{identity}"]')
    output=[]
    for row in rows[2:]:
        bounds=re.findall(r"[+-]?[0-9]+(?:\.[0-9]+)?",row[0])
        lo,hi=1e6*10**np.array(bounds,dtype=float)
        v=flux(row[index])*1e-6
        output.append([lo,hi,np.sqrt(lo*hi),v[0],np.linalg.norm(v[1:])])
    return [(kind,np.array(output))]


def load(path):
    measurements={}
    for name,url in SOURCES.items():
        for kind,rows in data_file(path,name):
            if len(rows)<10 or not np.all(np.isfinite(rows)&(rows>0)):
                raise ValueError(f"Incomplete positive flux table: {name}")
            measurements[(name.split(".")[0],kind)]=rows
    return measurements


def compare(directory, models, datasets):
    out={}
    for name,grid_path in models.items():
        value=measure_grid(grid_path)
        predicted={}
        for (experiment,kind),rows in datasets.items():
            z,mass=MASSES[kind]
            lower,upper,energy,data,error=rows.T
            # Measurements use differential flux per GeV of total kinetic
            # energy. The FITS field uses GeV/nucleon.
            model=rebin(value[0],local(value,z,mass),energy/mass)/mass
            inside=np.isfinite(model)&(energy>=1000)
            v=model[inside]/data[inside]
            weight=np.hypot(error[inside]/data[inside],.10)
            predicted[f"{experiment}/{kind}"]={"points":int(inside.sum()),
                "median_absolute_fraction_error_above_1_TeV":float(np.median(abs(v-1))),
                "median_model_data_ratio_above_1_TeV":float(np.median(v)),
                "mean_squared_transformed_residual_with_10_percent_floor":
                    float(np.mean((np.log(v)/weight)**2)),
                "energy_GeV":energy[inside].tolist(),"model":model[inside].tolist(),
                "measured":data[inside].tolist(),"reported_uncertainty":error[inside].tolist()}
        out[name]={"propagated_grid_sha256":sha(grid_path),"comparisons":predicted}
    registry=[{"file":fname,"url":url,"sha256":sha(directory/fname)} for fname,url in SOURCES.items()]
    return {"public_archive":registry,"models":out,
            "scope":"Evaluate characteristic-energy points above 1 TeV in kinetic energy per particle. "
                    "Each experiment is compared independently. CREAM-III helium values were converted "
                    "from per nucleon. LHAASO knee comparisons use the QGSJET-II-04 scenario and "
                    "helium inferred by differencing light nuclei and protons. The summed residual "
                    "diagnostics do not assume a collaboration covariance."}


def correction(energy,observed,modeled,errors,threshold,soft):
    design=np.column_stack((np.maximum(0,np.log(energy/threshold)),
                            np.maximum(0,np.log(energy/soft))))
    sigma=np.hypot(errors/observed,.07)
    split=np.arange(len(energy))%3!=0
    fit=lsq_linear(design[split]/sigma[split,None],np.log(observed/modeled)[split]/sigma[split],
                   bounds=(-.65,.65))
    return fit.x,split


def run(a):
    measured=load(a.archive)
    doc=compare(a.archive,a.models,measured)
    corrections={}
    for label in a.models:
        corrections[label]={}
        for kind,soft in (("proton",13600.),("helium",34400.)):
            row=doc["models"][label]["comparisons"][f"dampe_{kind}/{kind}"]
            energy,data,model,sigma=(np.array(row[name]) for name in
                                    ("energy_GeV","measured","model","reported_uncertainty"))
            q,split=correction(energy,data,model,sigma,1000.,soft)
            corrections[label][kind]={"threshold_GeV":1000.,"softening_GeV":soft,
                "delta_flux_index":q.tolist(),"training_mask":split.tolist()}
    doc["DAMPE_source_correction_plan"]=corrections
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"nuclear_validation.json").write_text(json.dumps(doc,indent=2)+"\n")
    fig,ax=plt.subplots(1,2,figsize=(9.1,3.7),layout="constrained")
    for subplot,kind in zip(ax,MASSES):
        for (name,species),rows in measured.items():
            if kind!=species:
                continue
            _,_,e,flux,sigma=rows.T
            scale=e**2.6
            subplot.errorbar(e,flux*scale,yerr=sigma*scale,fmt=".",capsize=1,ms=4,label=name.split("_")[0].upper())
        for name,path in a.models.items():
            model=measure_grid(path)
            charge,mass=MASSES[kind]
            e=model[0]*mass
            use=(e>=100)&(e<2e7)
            subplot.plot(e[use],local(model,charge,mass)[use]*e[use]**2.6/mass,label=name)
        subplot.set(xscale="log",yscale="log",xlabel="Kinetic energy per particle [GeV]",title=kind.capitalize(),
                    xlim=(35,2e7))
    ax[0].legend(frameon=False,ncols=2,fontsize=7)
    ax[0].set_ylabel(r"$E^{2.6} J(E)$ [GeV$^{1.6}$ m$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    fig.savefig(a.out/"nuclear_validation.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--model",nargs=2,action="append",required=True)
    args=p.parse_args()
    args.models={name:Path(path) for name,path in args.model}
    run(args)
