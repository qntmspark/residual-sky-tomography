"""Fetch external survey and benchmark products from their official archives."""
import argparse
import json
from subprocess import CalledProcessError
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from acquire import fetch


FSSC = "https://fermi.gsfc.nasa.gov/ssc/data/analysis/scitools/data/BinnedLikelihood"
WEEKLY = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly"
LAT_CATALOG = "https://fermi.gsfc.nasa.gov/ssc/data/access/lat/14yr_catalog"
HESS = "https://www.mpi-hd.mpg.de/hfm/HESS/hgps/data"
HAWC = "https://data.hawc-observatory.org/datasets/3hwc-survey"
PLANCK = "https://irsa.ipac.caltech.edu/data/Planck/release_2/all-sky-maps/maps/component-maps/foregrounds"
SOURCES = {
    "benchmark": [
        (FSSC, "3C279_binned_gti.fits"),
        (FSSC, "L181126210218F4F0ED2738_SC00.fits"),
        (FSSC, "3C279_binned_ccube.fits"),
        (FSSC, "3C279_binned_ltcube.fits"),
        (FSSC, "3C279_binned_allsky_expcube.fits"),
        (FSSC, "3C279_binned_srcmaps.fits"),
        (FSSC, "3C279_output_model.xml"),
        (FSSC, "3C279_binned_output.xml"),
    ],
    "hess": [(HESS, f"hgps_map_{quantity}_{r}deg_v1.fits.gz")
             for quantity in ("significance", "flux", "flux_err", "flux_ul", "sensitivity")
             for r in ("0.1", "0.2")] + [(HESS, "hgps_catalog_v1.fits.gz")],
    "hawc": [(HAWC, "aerie-apps_bin1-9__allsky_1024_i2.5_r0.0_p1.0_fc2Flux_negSigMap.fits.gz")],
    "fermi": [
        (f"{WEEKLY}/photon", f"lat_photon_weekly_w{w:03}_p305_v001.fits") for w in range(10, 14)
    ] + [
        (f"{WEEKLY}/spacecraft", f"lat_spacecraft_weekly_w{w:03}_p310_v001.fits") for w in range(10, 14)
    ] + [
        (LAT_CATALOG, "gll_psc_v35.fit"),
        (LAT_CATALOG, "gll_psc_v32.xml"),
        (LAT_CATALOG, "LAT_extended_sources_14years.tgz"),
    ],
    "gas": [("https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI", "NHI_HPX.fits")],
    "planck": [(PLANCK, "COM_CompMap_CO-commander_0256_R2.00.fits"),
               (PLANCK, "COM_CompMap_dust-commander_0256_R2.00.fits")],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collection", choices=SOURCES)
    parser.add_argument("--cache", required=True, type=Path)
    args = parser.parse_args()
    dest = args.cache / args.collection
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {name: pool.submit(fetch, f"{url}/{name}", dest / name)
                for url, name in SOURCES[args.collection]}
        records = []
        for name, job in jobs.items():
            try:
                records.append(job.result())
            except (OSError, ValueError, RuntimeError) as error:
                records.append({"file": name, "error": str(error)})
            except CalledProcessError as error:
                records.append({"file": name, "error": f"curl exit {error.returncode}"})
    (args.cache / f"{args.collection}-downloads.json").write_text(
        json.dumps(records, indent=2) + "\n", encoding="utf-8")
    if any("error" in record for record in records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
