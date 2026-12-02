
"""Verify the late and early SOURCE event identities without storing raw events."""

import argparse
from datetime import datetime
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from lat_cycle4_schedule import observations
from verify_final_profiles import digest


def verify(cache):
    folders = observations(cache)
    epochs, events, counts = {}, {}, {}
    for name in ("early", "late"):
        folder, selection = folders[name]
        assert selection == "SOURCE"
        observation = json.loads((folder/"observation.json").read_text())
        path = folder/"combined.fits"
        with fits.open(path, memmap=True) as hdus:
            rows = hdus["EVENTS"].data
            keys = np.rec.fromarrays([rows["RUN_ID"],rows["EVENT_ID"]],names=("run","event"))
            events[name] = np.unique(keys)
            duplicates = len(keys)-len(events[name])
        cube_path = folder/"counts.fits"
        counts[name] = fits.getdata(cube_path).astype(np.int64)
        epochs[name] = {"weeks": observation["weeks"], "start": observation["date_obs"],
                        "end": observation["date_end"], "input_table_events": len(keys),
                        "count_cube_events": int(counts[name].sum()), "repeated_event_keys": duplicates,
                        "combined_fits_sha256": digest(path), "counts_fits_sha256": digest(cube_path)}
    early, late = epochs["early"], epochs["late"]
    assert early["weeks"][-1] + 1 == late["weeks"][0]
    assert datetime.fromisoformat(early["end"]) < datetime.fromisoformat(late["start"])
    overlap = np.intersect1d(events["early"],events["late"],assume_unique=True).size
    repeated = early["repeated_event_keys"] + late["repeated_event_keys"]
    assert overlap == repeated == 0
    source, _ = folders["SOURCE"]
    np.testing.assert_array_equal(counts["early"]+counts["late"],fits.getdata(source/"counts.fits"))
    return {"epochs":epochs, "event_key_columns":["RUN_ID","EVENT_ID"],
            "duplicate_event_keys_across_epochs":int(overlap),
            "duplicate_event_keys_in_some_epoch":repeated,
            "exact_SOURCE_count_cube_closure":True,
            "SOURCE_counts_fits_sha256":digest(source/"counts.fits")}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    output=verify(a.cache)
    a.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8")
    print("Disjoint native event identities and exact SOURCE cube closure")
