"""Check LAT count and exposure sensitivity to PSF and event-class selections."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from fermi_cycle2_data import BINS, HIGH, LOW, valid_fits, tool


SELECTIONS = {
    "PSF0": (128, 4, "P8R3_SOURCE_V3"),
    "PSF1": (128, 8, "P8R3_SOURCE_V3"),
    "PSF2": (128, 16, "P8R3_SOURCE_V3"),
    "PSF3": (128, 32, "P8R3_SOURCE_V3"),
    "CLEAN": (256, 3, "P8R3_CLEAN_V3"),
}


def float_image(path):
    with fits.open(path) as h:
        return h[0].data.astype(float)


def selection(observation, output, setting):
    name, (event_class, event_type, irf) = setting
    home = output / name
    if not valid_fits(home / "events.fits", "EVENTS"):
        tool("gtselect", home, infile=observation / "combined.fits", outfile="events.fits",
             ra=266.404988, dec=-28.936178, rad=105, tmin=0, tmax=0,
             emin=LOW, emax=HIGH, zmax=90, evclass=event_class, evtype=event_type)
    if not valid_fits(home / "counts.fits", "EBOUNDS"):
        tool("gtbin", home, evfile="events.fits", scfile="NONE", outfile="counts.fits",
             algorithm="CCUBE", ebinalg="LOG", emin=LOW, emax=HIGH, enumbins=BINS,
             nxpix=180, nypix=24, binsz=1, coordsys="GAL", xref=0, yref=0, axisrot=0, proj="CAR")
    if not valid_fits(home / "exposure.fits", "ENERGIES"):
        tool("gtexpcube2", home, infile=observation / "livetime.fits", cmap="none",
             outfile="exposure.fits", irfs=irf, evtype=event_type, ebinalg="LOG",
             emin=LOW, emax=HIGH, enumbins=BINS, edisp_bins=2, nxpix=360,
             nypix=180, binsz=1, coordsys="GAL", xref=0, yref=0, proj="CAR")
    return name, float_image(home / "counts.fits"), float_image(home / "exposure.fits")


def run(observation, output):
    reference = float_image(observation / "counts.fits")
    exposure = float_image(observation / "exposure.fits")
    with ThreadPoolExecutor(max_workers=5) as workers:
        jobs = list(workers.map(lambda setting: selection(observation, output, setting), SELECTIONS.items()))
    psf_sum = sum(count for name, count, _ in jobs if name.startswith("PSF"))
    np.testing.assert_array_equal(psf_sum, reference)
    exp_sum = sum(image for name, _, image in jobs if name.startswith("PSF"))
    result = {
        "source_counts": int(reference.sum()),
        "psf_counts_add_exactly": True,
        "psf_sum_vs_front_back_exposure_fractional_l1": float(np.abs(exp_sum-exposure).sum()/exposure.sum()),
        "selection": {},
        "scope": "Official count and exposure comparisons on the five-year period. "
                 "CLEAN is a subset of SOURCE. PSF partitions are disjoint. "
                 "This check does not refit foregrounds under these event selections.",
    }
    for name, counts, image in jobs:
        if name == "CLEAN" and np.any(counts > reference):
            raise ValueError("CLEAN counts exceed the SOURCE counts in a voxel")
        data_sum = counts.reshape(4, 4, -1).sum(axis=(1, 2))
        ref_sum = reference.reshape(4, 4, -1).sum(axis=(1, 2))
        # Sample the four energy bands at their central true-energy nodes.
        ratio = image[4:20:4] / exposure[4:20:4]
        result["selection"][name] = {
            "event_class": SELECTIONS[name][0],
            "event_type": SELECTIONS[name][1],
            "response": SELECTIONS[name][2],
            "selected_photons": int(counts.sum()),
            "counts_by_four_energy_bands": data_sum.astype(int).tolist(),
            "fraction_of_SOURCE_by_band": (data_sum/ref_sum).tolist(),
            "all_sky_exposure_ratio_p10_median_p90_at_band_centers": np.quantile(
                ratio, [.1, .5, .9], axis=(1, 2)).T.tolist(),
        }
    (output / "lat_selection_checks.json").write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observation", type=lambda p: Path(p).resolve(), required=True)
    parser.add_argument("--out", type=lambda p: Path(p).resolve(), required=True)
    args = parser.parse_args()
    run(args.observation, args.out)
