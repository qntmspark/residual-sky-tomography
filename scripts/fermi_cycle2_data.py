"""Prepare non-overlapping Fermi LAT observations using official Fermitools."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from astropy import units as u
from astropy.io import fits


LOW, HIGH, BINS = 3162.27766, 316227.7660, 16
IRF = "P8R3_SOURCE_V3"


def tool(name, directory, **parameters):
    directory.mkdir(parents=True, exist_ok=True)
    pfiles = directory/"pfiles"
    pfiles.mkdir(exist_ok=True)
    system = Path(os.environ["FERMI_DIR"])/"syspfiles"
    env = {**os.environ, "PFILES": f"{pfiles};{system}"}
    cmd = [name, "mode=h", "clobber=yes", *[f"{k}={v}" for k,v in parameters.items()]]
    with (directory/f"{name}.log").open("w") as log:
        log.write(repr(cmd)+"\n")
        log.flush()
        subprocess.run(cmd, cwd=directory, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)


def valid_fits(path, extension=None):
    if not path.exists():
        return False
    try:
        with fits.open(path) as hdus:
            return len(hdus) > 0 if extension is None else extension in hdus
    except OSError:
        return False


def prepare_week(week, raw, checkpoint):
    path = checkpoint/f"week_{week:03d}"
    data, live = path/"good.fits", path/"livetime.fits"
    if valid_fits(data, "EVENTS") and valid_fits(live, "EXPOSURE"):
        return data, live
    photon = raw/f"lat_photon_weekly_w{week:03d}_p305_v001.fits"
    pointing = raw/f"lat_spacecraft_weekly_w{week:03d}_p310_v001.fits"
    tool("gtselect", path, infile=photon, outfile="selected.fits", ra=266.404988,
         dec=-28.936178, rad=105, tmin=0, tmax=0, emin=LOW, emax=HIGH, zmax=90,
         evclass=128, evtype=3)
    tool("gtmktime", path, scfile=pointing, evfile="selected.fits", outfile="selected_gti.fits",
         filter="(DATA_QUAL>0)&&(LAT_CONFIG==1)", roicut="no")
    tool("gtltcube", path, evfile="selected_gti.fits", scfile=pointing, outfile="selected_livetime.fits",
         dcostheta=0.025, binsz=1, zmax=90)
    (path/"selected_gti.fits").replace(data)
    (path/"selected_livetime.fits").replace(live)
    return data, live


def run(raw, checkpoint, out, first, last, workers):
    out.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        weeks = range(first,last+1)
        selected = list(executor.map(lambda week: prepare_week(week, raw, checkpoint), weeks))
    for label, index in (("events", 0), ("livetime", 1)):
        (out/f"{label}.txt").write_text("".join(f"{pair[index]}\n" for pair in selected))
    if not valid_fits(out/"combined.fits", "EVENTS"):
        tool("gtselect", out, infile="@events.txt", outfile="combined.fits", ra=266.404988,
             dec=-28.936178, rad=105, tmin=0, tmax=0, emin=LOW, emax=HIGH, zmax=90,
             evclass=128, evtype=3)
    if not valid_fits(out/"livetime.fits", "EXPOSURE"):
        tool("gtltsum", out, infile1="@livetime.txt", infile2="none", outfile="livetime.fits")
    if not valid_fits(out/"counts.fits", "EBOUNDS"):
        tool("gtbin", out, evfile="combined.fits", scfile="NONE", outfile="counts.fits",
             algorithm="CCUBE", ebinalg="LOG", emin=LOW, emax=HIGH, enumbins=BINS,
             nxpix=180, nypix=24, binsz=1, coordsys="GAL", xref=0, yref=0, axisrot=0, proj="CAR")
    if not valid_fits(out/"exposure.fits", "ENERGIES"):
        tool("gtexpcube2", out, infile="livetime.fits", cmap="none", outfile="exposure.fits",
             irfs=IRF, evtype=3, ebinalg="LOG", emin=LOW, emax=HIGH, enumbins=BINS, edisp_bins=2,
             nxpix=360, nypix=180, binsz=1, coordsys="GAL", xref=0, yref=0, axisrot=0, proj="CAR")
    with fits.open(out/"counts.fits") as h:
        gtis = h["GTI"].data
        bounds = h["EBOUNDS"].data
        data = {"weeks": [first,last], "selected_good_time_seconds": float(np.sum(gtis["STOP"]-gtis["START"])),
                "date_obs": h[0].header["DATE-OBS"], "date_end": h[0].header["DATE-END"],
                "counts_by_energy": h[0].data.sum(axis=(1,2)).astype(int).tolist(),
                "energy_bounds_GeV": (np.column_stack((bounds["E_MIN"],bounds["E_MAX"]))*u.Unit(h["EBOUNDS"].columns["E_MIN"].unit)).to_value(u.GeV).tolist(),
                "energy_bounds_table_unit": h["EBOUNDS"].columns["E_MIN"].unit}
    (out/"observation.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data,indent=2),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for path in ("raw", "checkpoint", "out"):
        parser.add_argument(f"--{path}", type=lambda p: Path(p).resolve(), required=True)
    parser.add_argument("--first", type=int, required=True)
    parser.add_argument("--last", type=int, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.last < args.first:
        parser.error("Invalid week range")
    run(args.raw,args.checkpoint,args.out,args.first,args.last,args.workers)


if __name__ == "__main__":
    main()
