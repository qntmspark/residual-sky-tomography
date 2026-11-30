"""Fold physical and catalog templates separately through the same official LAT response."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from astropy.io import fits

from fermi_cycle2_data import IRF, tool, valid_fits
from fermi_cycle2_models import GROUPS, library


COMMON = ("isotropic", "bipolar_basis", "catalog_point", "catalog_extended")


def fold(observation, products, xml, group, edisp):
    directory=products/group
    path=directory/"prediction.fits"
    if valid_fits(path,"GTI"):
        with fits.open(path) as hdus, fits.open(observation/"counts.fits") as counts:
            if hdus[0].data.shape == counts[0].data.shape and np.all(np.isfinite(hdus[0].data)):
                return group, float(hdus[0].data.sum(dtype=float))
    response={"expcube": observation/"livetime.fits", "bexpmap": observation/"exposure.fits",
              "irfs":IRF,"edisp_bins":edisp}
    srcmaps=directory/"source_maps.fits"
    if not valid_fits(srcmaps,"EBOUNDS") or not valid_fits(srcmaps,ET.parse(xml).find("source").get("name")):
        tool("gtsrcmaps",directory,scfile="NONE",cmap=observation/"counts.fits",srcmdl=xml,
             outfile=str(srcmaps),evtype=3,ptsrc="yes",convol="yes",psfcorr="yes",
             resample="no" if group.startswith(("catalog_extended","extended_")) else "yes",**response)
    tool("gtmodel",directory,srcmaps=srcmaps,srcmdl=xml, outfile=path,
         evtype=3,outtype="CCUBE",convol="yes",psfcorr="yes",**response)
    with fits.open(path) as h:
        mu=np.asarray(h[0].data)
        assert np.all(np.isfinite(mu)) and np.min(mu)>=0 and np.sum(mu)>0, group
        return group,float(mu.sum(dtype=float))


def catalog_batches(observation, out, xml, group, batches, edisp):
    sources=ET.parse(xml).findall("source")
    target=out/group
    target.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=batches) as pool:
        jobs=[]
        for index in range(batches):
            low,high=(index*len(sources))//batches,((index+1)*len(sources))//batches
            batch=sources[low:high]
            name=f"{group.removeprefix('catalog_')}_{index:02d}"
            path=target/f"{name}.xml"
            library(batch,path)
            jobs.append(pool.submit(fold,observation,target,path,name,edisp))
        total=None
        for job in jobs:
            name,_=job.result()
            with fits.open(target/name/"prediction.fits") as h:
                if total is None:
                    total=h[0].data.astype(float)
                    model_hdu=fits.HDUList([x.copy() for x in h])
                else:
                    total+=h[0].data
        model_hdu[0].data=total.astype(np.float32)
        model_hdu.writeto(target/"prediction.fits",overwrite=True,checksum=True)
    return group,float(total.sum())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("observation","models","out"):
        parser.add_argument(f"--{name}",required=True,type=lambda s:Path(s).resolve())
    parser.add_argument("--families",nargs="+",default=["base_min","gamma_optimized_min"])
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--edisp-bins",type=int,default=2)
    parser.add_argument("--catalog-batches",type=int,default=1)
    parser.add_argument("--extended-batches",type=int,default=1)
    parser.add_argument("--only",nargs="+",help="Queue selected groups when validating or resuming")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    common=list(COMMON)
    components=[f"{f}_{name}" for f in args.families for name in GROUPS]
    groups=args.only or [*common,*components]
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        jobs=[]
        for group in groups:
            xml=args.models/f"{group}.xml"
            batches={"catalog_point":args.catalog_batches,"catalog_extended":args.extended_batches}.get(group,1)
            if batches>1:
                job=executor.submit(catalog_batches,args.observation,args.out,xml,group,batches,args.edisp_bins)
            else:
                job=executor.submit(fold,args.observation,args.out,xml,group,args.edisp_bins)
            jobs.append(job)
        totals={}
        for job in jobs:
            name, total=job.result()
            totals[name]=total
            print(f"{name}: {total:.6g} predicted counts",flush=True)
    if args.only is None:
        (args.out/"fold.json").write_text(json.dumps({"edisp_bins":args.edisp_bins,"nominal_count_sums":totals},indent=2)+"\n")


if __name__=="__main__":
    main()
