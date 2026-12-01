"""Rerun the locally calibrated DRAGON2 models with bounded high-energy injection changes."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from cr_cycle4_validation import MASSES, compare, correction, load
from dragon_cycle3_calibration import sha


SCENARIOS={"soft_lower":.80,"soft_central":1.,"soft_upper":1.20}


def revised_source(source, adjustment, soft_factor):
    channels={"1001":"proton","2004":"helium"}
    lines=[]
    for row in source.splitlines():
        words=row.split()
        if words and words[0] in channels:
            kind=channels[words[0]]
            charge,mass=MASSES[kind]
            record=adjustment[kind]
            x1,x2=record["delta_flux_index"]
            threshold=record["threshold_GeV"]/charge
            soft=soft_factor*record["softening_GeV"]/charge
            old=np.array(words[2:],float)
            indices,bases=old[::2],old[1::2]
            knots=sorted(set([*bases,threshold,soft]))
            new=[words[0],words[1],str(indices[0])]
            for knot in knots:
                before=indices[np.searchsorted(bases,knot,side="right")]
                flux_index=x1*(knot>=threshold)+x2*(knot>=soft)
                new.extend((f"{knot:.10g}",f"{before-flux_index:.10g}"))
            row="\t".join(new)
            assert mass>=charge
        lines.append(row)
    return "\n".join(lines)+"\n"


def solve(a,name,recipe):
    family,wave=name
    src=a.anchors/family
    outdir=a.work/f"{family}_{wave}"
    (outdir/"output").mkdir(exist_ok=True,parents=True)
    model=src/"model.xml"
    data=revised_source((src/"model.source.param").read_text(),recipe,SCENARIOS[wave])
    signature={"base_xml_sha256":sha(model),"anchor_source_sha256":sha(src/"model.source.param"),
               "high_softening_factor":SCENARIOS[wave],"correction":recipe}
    for name_ in ("data","DM"):
        p=outdir/name_
        if not p.exists():
            p.symlink_to(a.dragon/name_,target_is_directory=True)
    local_source=outdir/"model.source.param"
    signature_file=outdir/"recipe.json"
    file=outdir/"output/model.fits.gz"
    if file.exists():
        if json.loads(signature_file.read_text())!=signature or local_source.read_text()!=data:
            raise ValueError("Cached high-energy run differs from its injection recipe")
    else:
        signature_file.write_text(json.dumps(signature,indent=2)+"\n")
        (outdir/"model.xml").write_bytes(model.read_bytes())
        local_source.write_text(data)
        with (outdir/"dragon.log").open("w") as stdout:
            subprocess.run([str(a.dragon/"DRAGON"),"model.xml"],cwd=outdir,stdout=stdout,
                           stderr=subprocess.STDOUT,check=True,env={**os.environ,"OMP_NUM_THREADS":"2"})
    print(family,wave,file,flush=True)
    return "_".join(name),file,signature


def run(a):
    baseline={"conventional":a.anchors/"conventional/output/model.fits.gz",
              "radial":a.anchors/"radial/output/model.fits.gz"}
    datasets=load(a.archive)
    support=compare(a.archive,baseline,datasets)
    plans={}
    for family,row in support["models"].items():
        plans[family]={}
        for kind,soft in (("proton",13600.),("helium",34400.)):
            points=row["comparisons"][f"dampe_{kind}/{kind}"]
            energy,model,observed,errors=[np.array(points[k]) for k in
                ("energy_GeV","model","measured","reported_uncertainty")]
            model_slopes,train=correction(energy,observed,model,errors,1000.,soft)
            plans[family][kind]={"threshold_GeV":1000.,"softening_GeV":soft,
                "delta_flux_index":model_slopes.tolist(),"fit_dataset":"DAMPE only, two out of every three bins above 1 TeV",
                "training_mask":train.tolist()}
    tasks=[(name,wave) for name in baseline for wave in SCENARIOS]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        outputs=list(pool.map(lambda task:solve(a,task,plans[task[0]]),tasks))
    validators=compare(a.archive,{name:where for name,where,_ in outputs},datasets)
    a.out.mkdir(parents=True,exist_ok=True)
    record={"baseline":support["models"],"repropagated_ensemble":validators["models"],
            "source_plans":plans,"case_provenance":{name:receipt for name,_,receipt in outputs},
            "scope":"DAMPE above 1 TeV informs two rigidity-hinge corrections. Low-energy anchor injection "
                    "and propagation configurations are unchanged. CALET, CREAM-III and the LHAASO knee "
                    "data validate independently. Softening alternatives are bracketing source scenarios, "
                    "with three runs per transport law."}
    for label,rec in record["repropagated_ensemble"].items():
        family=label.split("_")[0]
        rec["DAMPE_held_out_above_1_TeV"]={}
        for kind in MASSES:
            row=rec["comparisons"][f"dampe_{kind}/{kind}"]
            r=np.asarray(row["model"])/np.asarray(row["measured"])
            test=~np.asarray(plans[family][kind]["training_mask"])
            before=support["models"][family]["comparisons"][f"dampe_{kind}/{kind}"]
            old=np.asarray(before["model"])/np.asarray(before["measured"])
            rec["DAMPE_held_out_above_1_TeV"][kind]={"bins":int(test.sum()),
                "before_median_abs_fraction_error":float(np.median(abs(old[test]-1))),
                "after_median_abs_fraction_error":float(np.median(abs(r[test]-1)))}
    (a.out/"nuclear_ensemble.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("archive","anchors","dragon","work","out"):
        p.add_argument("--"+key,type=lambda x:Path(x).resolve(),required=True)
    p.add_argument("--workers",type=int,default=2)
    run(p.parse_args())
