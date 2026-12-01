"""Forward-fold the older calibrated foregrounds for an independent resolution control."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from lat_cycle4_schedule import observations
from lat_cycle4_fold import fold


def run(cache,workers):
    previous,new=cache/"cycle3",cache/"cycle4"
    inventory=observations(cache)
    inventory.update({region:(new/"lhaaso_lat"/region,"SOURCE") for region in ("inner","outer")})
    cases=[]
    for name,(observation,event_class) in inventory.items():
        for family in ("base","radial"):
            for tag in ("hi","h2"):
                xml=previous/"foreground_models"/f"calibrated_{family}_{tag}.xml"
                cases.append((observation,new/f"fold_{name}",xml,f"{tag}_calibrated_{family}_64",event_class))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for value in pool.map(lambda job:fold(*job),cases):
            assert value.is_file()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=lambda x:Path(x).resolve(),required=True)
    p.add_argument("--workers",type=int,default=3)
    a=p.parse_args()
    run(a.cache,a.workers)
