"""Acquire the additional Cycle 4 public inputs and verify tables after parsing."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from acquire import fetch
from cr_cycle4_validation import data_file


def tables_digest(directory,name):
    return {kind:hashlib.sha256(np.asarray(rows,dtype="<f8").tobytes()).hexdigest()
            for kind,rows in data_file(directory,name)}


def run(a):
    reference=json.loads(a.manifest.read_text())
    nuclei=a.research/"cycle4/cr_archive"
    results={"nuclear":[],"photon":[]}
    for item in reference["additional_nuclear_data"]:
        name=item["file"]
        html=name.endswith(".html")
        record=fetch(item["url"],nuclei/name,expected=None if html else item["sha256"])
        tables=tables_digest(nuclei,name)
        if tables!=item["normalized_numeric_tables_sha256"]:
            raise ValueError(f"Numerical table differs from the recorded release: {name}")
        record["normalized_numeric_tables_sha256"]=tables
        results["nuclear"].append(record)
    path={"WCDA source release":a.archive/"lhaaso/wcda-source",
          "KM2A source release":a.research/"cycle3/lhaaso/km2a-source-v2.tar.gz"}
    for dataset,item in reference["additional_photon_data"].items():
        results["photon"].append(fetch(item["url"],path[dataset],expected=item["sha256"]))
    a.receipt.parent.mkdir(parents=True,exist_ok=True)
    a.receipt.write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,default=Path("data/manifests/cycle4-inputs.json"))
    for field in ("research","archive","receipt"):
        p.add_argument("--"+field,type=Path,required=True)
    run(p.parse_args())
