"""Run published-input and original DRAGON2 transport calculations on native storage."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from astropy.io import fits


def published_base(archive):
    with ZipFile(archive) as data:
        text=data.read("Basemodel_Min.xml").decode()
        inject=data.read("Basemodel_Min.source.param")
    blocks=[]
    for tag in ("Output","Grid","Algorithm","Galaxy"):
        segment=re.search(rf"<{tag}\b[\s\S]*?</{tag}>",text).group()
        blocks.append(ET.fromstring(segment))
    # The public fragment has a legacy XML version, multiple top-level
    # elements, and an unfinished optional nuclei injection example in CR.
    # Read only the effective scalar and active electron/extra subtrees.
    source=ET.Element("CR")
    published=re.search(r"<CR>([\s\S]*?)</CR>",text).group(1)
    for tag in ("ProtNormEn_GeV","ElNormEn_GeV","ProtNormFlux","ElNormFlux",
                "ElNormEnExtra_GeV","ElNormFluxExtra"):
        source.append(ET.fromstring(re.search(rf"<{tag}\s+[^>]+/>",published).group()))
    for tag in ("InjectionIndexElectrons","InjectionIndexExtraComponent"):
        source.append(ET.fromstring(re.search(rf"<{tag}>[\s\S]*?</{tag}>",published).group()))
    blocks.append(source)
    return ET.Element("input"),blocks,inject


def create_inputs(archive, parameters):
    root,blocks,inject=published_base(archive)
    root.extend(blocks)
    for path,value in parameters.items():
        parent,tag=path.rsplit("/",1)
        branch=root.find(parent)
        if tag.startswith("@"):
            branch.set(tag[1:],str(value))
        else:
            node=branch.find(tag)
            if node is None:
                node=ET.SubElement(branch,tag)
            node.set("value",str(value))
    for block in root:
        ET.indent(block,space="  ")
    # DRAGON2 TinyXML expects each published top-level block as a sibling.
    xml='<?xml version="1.0"?>\n'+"\n".join(ET.tostring(x,encoding="unicode") for x in root)+"\n"
    return xml,inject


def variant_plan():
    reference={}
    test={
        "Grid/DimR":35,"Grid/DimZ":35,"Grid/Ekmax":2e6,
        "Grid/NuclearChain/Zmax":2,
        "Output/feedback":0,
        "Algorithm/OpSplit/Nrept":14,
    }
    radial={"Galaxy/Diffusion/VariableDelta":1,"Galaxy/Diffusion/deltaA":.04,
            "Galaxy/Diffusion/deltaB":.17,"Galaxy/Diffusion/DiffusionThreshold":11}
    result={"base_public_input":reference,"radial_published_parameters":radial,
            "trial_base":test,"trial_radial":{**test,**radial},
            "trial_base_fine_space":{**test,"Grid/DimR":57,"Grid/DimZ":55},
            "trial_radial_fine_space":{**test,**radial,"Grid/DimR":57,"Grid/DimZ":55},
            "trial_base_fine_energy":{**test,"Grid/Ekfactor":1.12},
            "trial_radial_fine_energy":{**test,**radial,"Grid/Ekfactor":1.12},
            "trial_base_long_integration":{**test,"Algorithm/OpSplit/Nrept":28},
            "trial_radial_long_integration":{**test,**radial,"Algorithm/OpSplit/Nrept":28}}
    for family,base in (("base",test),("radial",{**test,**radial})):
        for tag,mod in (
            ("halo_low",{"Grid/L":5.8,"Galaxy/Diffusion/D0_1e28":5.30}),
            ("halo_high",{"Grid/L":7.6,"Galaxy/Diffusion/D0_1e28":6.94}),
            ("radius_large",{"Grid/Rmax":18,"Grid/DimR":51}),
            ("diffusion_low",{"Galaxy/Diffusion/D0_1e28":5.55}),
            ("diffusion_high",{"Galaxy/Diffusion/D0_1e28":6.75}),
            ("lorimer",{"Galaxy/SNR/@type":"Lorimer","Galaxy/SNR_Extra/@type":"Lorimer"}),
            ("electron_hard",{"CR/InjectionIndexElectrons/alpha_3":2.64}),
        ):
            result[f"trial_{family}_{tag}"]={**base,**mod}
    result["trial_radial_slope_low"]={**test,**radial,"Galaxy/Diffusion/deltaA":.032,
                                    "Galaxy/Diffusion/deltaB":.2032}
    result["trial_radial_slope_high"]={**test,**radial,"Galaxy/Diffusion/deltaA":.048,
                                     "Galaxy/Diffusion/deltaB":.1368}
    return result


def hashfile(file):
    with file.open("rb") as data:
        return hashlib.file_digest(data,"sha256").hexdigest()


def run_model(executable,library,workspace,archive,name,parameters):
    target=workspace/name
    target.mkdir(parents=True,exist_ok=True)
    output=target/"output"
    output.mkdir(exist_ok=True)
    for directory in ("data","DM"):
        link=target/directory
        if not link.exists():
            link.symlink_to(library/directory,target_is_directory=True)
    xml,injection=create_inputs(archive,parameters)
    (target/"model.xml").write_text(xml)
    (target/"model.source.param").write_bytes(injection)
    cache=target/"completed.json"
    key=hashfile(target/"model.xml")
    if cache.exists():
        parsed=json.loads(cache.read_text())
        if parsed["xml_sha256"]==key and (target/parsed["density_file"]).exists():
            return parsed
        raise ValueError(f"Stale completed model directory for {name}")
    begin=time.monotonic()
    with (target/"dragon.log").open("w") as log:
        subprocess.run([str(executable),"model.xml"],cwd=target,stdout=log,stderr=subprocess.STDOUT,
                       env={**os.environ,"OMP_NUM_THREADS":"2"},check=True)
    maps=sorted(x for x in output.glob("*.fits*") if "spectrum" not in x.name)
    if len(maps)!=1:
        raise RuntimeError(f"Expected one density map for {name}, found {maps}")
    with fits.open(maps[0]) as h:
        shape=(h[0].header["DIMZ"],h[0].header["DIMR"],h[0].header["DIME"])
        particles=[]
        for layer in h[1:]:
            if layer.data.shape!=shape or not np.all(np.isfinite(layer.data)) or np.min(layer.data)<-1e-28:
                raise ValueError(f"Invalid propagated species {layer.header.get('Z_')} in {name}")
            particles.append((layer.header.get("Z_"),layer.header.get("A"),layer.header.get("SEC")))
    record={"case":name,"parameters_relative_to_released_base":parameters,"xml_sha256":key,
            "density_file":str(maps[0].relative_to(target)),"output_sha256":hashfile(maps[0]),
            "shape_z_r_energy":shape,"species":particles,"wall_seconds":time.monotonic()-begin}
    cache.write_text(json.dumps(record,indent=2)+"\n")
    print(name,shape,round(record["wall_seconds"],2),flush=True)
    return record


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for label in ("dragon","archive","work"):
        p.add_argument(f"--{label}",type=lambda x:Path(x).resolve(),required=True)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--cases",nargs="+",default=["trial_base","trial_radial"])
    a=p.parse_args()
    plan=variant_plan()
    rows=list(plan) if a.cases==["ensemble"] else a.cases
    a.work.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        jobs=[pool.submit(run_model,a.dragon/"DRAGON",a.dragon,a.work,a.archive,name,plan[name])
              for name in rows]
        summary=[job.result() for job in jobs]
    (a.work/f"runs_{'_'.join(a.cases)}.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    main()
