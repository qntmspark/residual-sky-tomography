"""Audit the historical FSSC model definitions and isolate the V2-to-V3 isotropic change."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np
import fermitools

from fermi_cycle2_data import tool
from fermi_fit_products import fitted_values

# The conda Fermitools 2.5.1 build places SWIG extensions in prefix/lib.
fermitools.__path__.append(str(Path(sys.prefix)/"lib"))
from fermitools import pyIrfLoader as irf  # noqa: E402
from fermitools import pyLikelihood as like  # noqa: E402


def digest(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data,"sha256").hexdigest()


def sampled_response(name):
    irf.Loader_go()
    factory=irf.IrfsFactory_instance()
    result={}
    for evtype in ("FRONT","BACK"):
        r=factory.create(f"{name}::{evtype}")
        measures=[]
        for energy in (100,316,1000,10000,100000,500000):
            for angle in (0,30,55,65):
                aeff=r.aeff().value(energy,angle,0)
                psf=r.psf().angularIntegral(energy,angle,0,1.)
                dispersion=r.edisp().value(1.05*energy,energy,angle,0.)
                measures.append([aeff,psf,dispersion])
        result[evtype]=np.array(measures)
    return result


def historical(archive,prior,out):
    product=Path(os.environ["FERMI_DIR"])/"refdata/fermi/galdiffuse"
    xml=archive/"3C279_binned_output.xml"
    observed=archive/"3C279_binned_ccube.fits"
    cuts=like.Cuts(str(observed),"",False,True,True)
    caldb=cuts.CALDB_implied_irfs()
    records={}
    for version in ("V2","V3"):
        path=out/version
        path.mkdir(parents=True,exist_ok=True)
        tree=ET.parse(xml)
        sky=tree.find("./source[@name='gll_iem_v07']/spatialModel")
        sky.set("file",str(product/"gll_iem_v07.fits"))
        table=product/f"iso_P8R3_SOURCE_{version}_v1.txt"
        spectrum=tree.find("./source[@name='iso_P8R3_SOURCE_V2_v1']/spectrum")
        spectrum.set("file",str(table))
        model=path/"input.xml"
        tree.write(model,encoding="utf-8")
        tool("gtlike",path,statistic="BINNED",cmap=prior/"benchmark_source_maps.fits",
             bexpmap=archive/"3C279_binned_allsky_expcube.fits",expcube=archive/"3C279_binned_ltcube.fits",
             srcmdl=model,irfs=caldb,optimizer="NEWMINUIT",edisp="no",edisp_bins=0,ftol="1e-5",
             refit="no",plot="no",sfile="fitted.xml")
        text=(path/"gtlike.log").read_text()
        records[version]={"sha256_iso_file":digest(table),
            "converged":"Minuit did successfully converge." in text,
            "negative_log_likelihood":float(re.findall(r"-log\(Likelihood\):\s*([0-9.]+)",text)[-1]),
            "fitted_anchor_values_at_1e_minus_5_tolerance":fitted_values(path/"fitted.xml")}
    functions=[sampled_response(f"P8R3_SOURCE_{v}") for v in ("V2","V3")]
    diff={key:np.abs(functions[1][key]-functions[0][key]).max(axis=0).tolist() for key in functions[0]}
    package_path=Path(sys.prefix)/"conda-meta"
    result={"event_cut_classes":128,"event_cut_types":3,
            "archive_counts_sha256":digest(observed),"xml_sha256":digest(xml),
            "caldb_resolved_by_Cuts_for_archive":caldb,
            "response_functions_test_energy_MeV":[100,316,1000,10000,100000,500000],
            "response_functions_test_angles_deg":[0,30,55,65],
            "response_columns":["Aeff_cm2","PSF containment within 1 deg","Edisp response density at Erec=1.05 Etrue"],
            "max_absolute_diff_caldb_v2_vs_v3":diff,
            "package_builds":[p.stem for p in sorted(package_path.glob("fermitools-*.json"))],
            "controlled_spectral_refits_same_maps_and_irf":records,
            "qualification":"Brackets file/config sensitivity for the V2 downloadable fit. The historical exact software and source map versions remain unknown; the published tutorial console uses a different 3C 279 spectrum."}
    (out/"historical_caldb_audit.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for label in ("archive","prior","out"):
        p.add_argument(f"--{label}",type=lambda q:Path(q).resolve(),required=True)
    a=p.parse_args()
    historical(a.archive,a.prior,a.out)


if __name__=="__main__":
    main()
