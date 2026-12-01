"""Recover the full-longitude LAT plane using the original weekly archive and GTIs."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from fermi_cycle2_data import BINS, HIGH, LOW, tool, valid_fits
from lat_cycle4_fold import EVENTS


def week(number, raw, out):
    folder = out/f"week_{number:03d}"
    selected, good = folder/"selected.fits", folder/"good.fits"
    if valid_fits(good, "EVENTS"):
        return good
    photon = raw/f"lat_photon_weekly_w{number:03d}_p305_v001.fits"
    pointing = raw/f"lat_spacecraft_weekly_w{number:03d}_p310_v001.fits"
    tool("gtselect", folder, infile=photon, outfile=selected, ra=0, dec=0, rad=180,
         tmin=0,tmax=0,emin=LOW,emax=HIGH,zmax=90,evclass=128,evtype=3)
    tool("gtmktime", folder,scfile=pointing,evfile=selected,outfile=good,
         filter="(DATA_QUAL>0)&&(LAT_CONFIG==1)", roicut="no")
    selected.unlink()
    return good


def bin_tile(events, source, out, centre):
    if not valid_fits(out/"counts.fits","EBOUNDS"):
        tool("gtbin",out,evfile=events,scfile="NONE",outfile=out/"counts.fits",
             algorithm="CCUBE",ebinalg="LOG",emin=LOW,emax=HIGH,enumbins=BINS,
             nxpix=140,nypix=24,binsz=1,coordsys="GAL",xref=centre,yref=0,axisrot=0,proj="CAR")
    for name in ("livetime.fits","exposure.fits"):
        destination=out/name
        if not destination.exists():
            destination.symlink_to(source/name)
    with fits.open(out/"counts.fits") as h, fits.open(out/"livetime.fits") as livetime, \
            fits.open(out/"exposure.fits") as exposure:
        for column in ("START","STOP"):
            np.testing.assert_array_equal(h["GTI"].data[column],livetime["GTI"].data[column])
            np.testing.assert_array_equal(h["GTI"].data[column],exposure["GTI"].data[column])
        if exposure[0].data.shape[-2:]!=(180,360):
            raise ValueError("Matched tiles require the full-sky exposure map")
        observation={"longitude_centre_deg":centre,"selected_events":int(h[0].data.sum()),
                     "energy_range_GeV":[LOW/1000,HIGH/1000],"observation_period":[10,271],
                     "selection":EVENTS["SOURCE"][2],"source_history":"Weeks 10–271, all directions",
                     "identical_counts_livetime_exposure_gti_rows":len(h["GTI"].data)}
    observation["sha256"]={}
    for filename in ("counts.fits","exposure.fits","livetime.fits"):
        with (out/filename).open("rb") as stream:
            observation["sha256"][filename]=file_digest(stream,"sha256").hexdigest()
    (out/"observation.json").write_text(json.dumps(observation,indent=2)+"\n")


def run(a):
    weekly=a.out/"weekly"
    if not valid_fits(a.out/"all_events.fits","EVENTS"):
        a.out.mkdir(parents=True,exist_ok=True)
        with ThreadPoolExecutor(max_workers=a.workers) as executor:
            paths=list(executor.map(lambda number:week(number,a.raw,weekly),range(10,272)))
        stack=a.out/"events.txt"
        stack.write_text("".join(f"{path}\n" for path in paths))
        tool("gtselect",a.out,infile=f"@{stack}",outfile=a.out/"all_events.fits",
             ra=0,dec=0,rad=180,tmin=0,tmax=0,emin=LOW,emax=HIGH,zmax=90,evclass=128,evtype=3)
    for centre,name in ((70,"inner"),(180,"outer")):
        bin_tile(a.out/"all_events.fits",a.source,a.out/name,centre)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for item in ("raw","source","out"):
        parser.add_argument("--"+item,type=lambda x:Path(x).resolve(),required=True)
    parser.add_argument("--workers",type=int,default=3)
    run(parser.parse_args())
