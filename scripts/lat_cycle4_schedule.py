"""Schedule official response folds as fine HERMES foregrounds become available."""

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path
import time

from lat_cycle4_fold import fold


CASES = tuple(f"{kind}_{family}" for kind in ("released","original","calibrated")
              for family in ("base","radial"))
SHARED = ("base_min_inverse_compton","base_min_bremsstrahlung")


def observations(cache):
    a,b,c = (cache/f"cycle{k}" for k in (2,3,4))
    return {"early": (a/"lat104", "SOURCE"), "late": (b/"lat158_late","SOURCE"),
            **{key:(c/"selections"/key,key)
               for key in ("SOURCE","PSF0","PSF1","PSF2","PSF3","CLEAN")}}


def queue(a):
    old,cur = a.cache/"cycle2",a.cache/"cycle4"
    inventory = observations(a.cache)
    inventory.update({name:(cur/"lhaaso_lat"/name,"SOURCE") for name in ("inner","outer")})
    jobs = []
    for case in a.cases:
        for nside in a.levels:
            for particle in ("hi","h2"):
                tag=f"{particle}_{case}_{nside}"
                xml=cur/"bank"/f"{case}_{nside}"/f"{tag}.xml"
                receipt=xml.parent/f"hadronic_{particle}_emission.json"
                for name in a.observations:
                    jobs.append((name,tag,xml,receipt))
    for name in a.observations:
        if name in ("SOURCE","early","late"):
            continue
        for tag in SHARED:
            xml=old/"physical"/f"{tag}.xml"
            jobs.append((name,tag,xml,xml))
    expired=time.monotonic()+a.timeout
    running=set()
    failures=[]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        while jobs or running:
            ready = [j for j in jobs if j[-1].exists() and (inventory[j[0]][0]/"counts.fits").exists()]
            for job in ready[:a.workers-len(running)]:
                name,tag,xml,_=job
                obs,selection=inventory[name]
                running.add(pool.submit(fold,obs,cur/f"fold_{name}",xml,tag,selection))
                jobs.remove(job)
            if running:
                finished,running=wait(running,timeout=4.,return_when=FIRST_COMPLETED)
                for task in finished:
                    try:
                        task.result()
                    except Exception as exc:
                        print(f"Fold failed: {exc}",flush=True)
                        failures.append(exc)
            elif jobs:
                if time.monotonic()>expired:
                    raise TimeoutError(f"{len(jobs)} templates still awaiting emission or observations")
                time.sleep(4.)
        if failures:
            raise RuntimeError(f"{len(failures)} response folds failed")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=lambda x:Path(x).resolve(),required=True)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--timeout",type=float,default=9600.)
    p.add_argument("--cases",nargs="+",choices=CASES,default=CASES)
    p.add_argument("--levels",nargs="+",type=int,choices=(512,1024),default=(512,1024))
    p.add_argument("--observations",nargs="+",choices=("SOURCE","early","late","PSF0","PSF1","PSF2","PSF3","CLEAN","inner","outer"),
                   default=("SOURCE","early","late","PSF0","PSF1","PSF2","PSF3","CLEAN"))
    queue(p.parse_args())
