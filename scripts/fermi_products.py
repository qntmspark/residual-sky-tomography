"""Verify the FSSC counts-cube benchmark and assemble the observed LAT pilot."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np
from astropy import units as u
from astropy.io import fits


def benchmark(official, run):
    with fits.open(official / "3C279_binned_ccube.fits") as reference, fits.open(
        run / "3C279_counts_reproduced.fits"
    ) as reproduced:
        a, b = reference[0].data, reproduced[0].data
        if a.shape != b.shape:
            raise ValueError("Counts-cube benchmark dimensions differ")
        for field in ("E_MIN", "E_MAX"):
            assert np.allclose(reference["EBOUNDS"].data[field], reproduced["EBOUNDS"].data[field],
                               rtol=5e-7, atol=0)
        result = {"shape": list(a.shape), "reference_counts": int(a.sum()),
                  "reproduced_counts": int(b.sum()), "differing_bins": int(np.sum(a!=b)),
                  "max_absolute_bin_difference": int(np.max(np.abs(a-b))),
                  "reference_epoch": [reference[0].header["DATE-OBS"], reference[0].header["DATE-END"]]}
    with fits.open(official / "3C279_binned_srcmaps.fits") as source:
        result["reference_source_map_extensions"] = [ext.name for ext in source[1:]
                                                     if ext.name not in ("EBOUNDS", "GTI")]
    return result


def observed_pilot(run, out):
    total = None
    exposure = None
    weekly = []
    for week in range(10, 14):
        with fits.open(run / f"counts_{week:03}.fits") as source, fits.open(
            run / f"exposure_{week:03}.fits"
        ) as response:
            counts = source[0].data.astype(np.int64)
            aeff_time = response[0].data.astype(float)
            if np.any(counts < 0) or np.any(~np.isfinite(aeff_time)) or np.any(aeff_time <= 0):
                raise ValueError(f"Invalid input in mission week {week}")
            if total is None:
                total = np.zeros_like(counts)
                exposure = np.zeros_like(aeff_time)
                header = source[0].header.copy()
                exp_header = response[0].header.copy()
                exposure_energies = response["ENERGIES"].copy()
                edges = source["EBOUNDS"].copy()
            for key in ("NAXIS1", "NAXIS2", "CTYPE1", "CTYPE2", "CRPIX1", "CRPIX2",
                        "CRVAL1", "CRVAL2", "CDELT1", "CDELT2"):
                assert header[key] == source[0].header[key]
                assert exp_header[key] == response[0].header[key]
                assert header[key] == exp_header[key]
            for key in ("E_MIN", "E_MAX"):
                assert np.array_equal(edges.data[key], source["EBOUNDS"].data[key])
            total += counts
            exposure += aeff_time
            gti = source["GTI"].data
            if week == 10:
                start = source[0].header["DATE-OBS"]
            end = source[0].header["DATE-END"]
            weekly.append({"mission_week": week, "counts_by_energy": counts.sum(axis=(1,2)).tolist(),
                           "good_time_s": float(np.sum(gti["STOP"]-gti["START"]))})
    header = fits.Header({key: header[key] for key in header
                          if key.startswith(("CTYPE", "CRPIX", "CRVAL", "CDELT", "CUNIT", "CROT"))})
    header.update({"BUNIT": "count", "TELESCOP": "FERMI", "INSTRUME": "LAT",
                   "DATE-OBS": start, "DATE-END": end, "EVCLASS": 128, "EVTYPE": 3,
                   "ZMAX": 90.0, "IRF": "P8R3_SOURCE_V3"})
    exp_header = fits.Header({key: exp_header[key] for key in exp_header
                              if key.startswith(("CTYPE", "CRPIX", "CRVAL", "CDELT", "CUNIT", "CROT"))})
    exp_header["BUNIT"] = "cm2 s"
    fits.HDUList([fits.PrimaryHDU(total.astype(np.int32), header), edges,
                  fits.ImageHDU(exposure.astype(np.float32), exp_header, name="EXPOSURE"),
                  exposure_energies]).writeto(out / "fermi_lat_observed_counts.fits", overwrite=True, checksum=True)
    bound_unit = u.Unit(edges.columns["E_MIN"].unit)
    lows = (edges.data["E_MIN"]*bound_unit).to_value(u.GeV)
    highs = (edges.data["E_MAX"]*bound_unit).to_value(u.GeV)
    fig, axes = plt.subplots(2, 1, figsize=(10, 4.7), layout="constrained")
    for i, ax in enumerate(axes):
        maximum = max(2, int(np.max(total[i])))
        image = ax.imshow(total[i], origin="lower", extent=(90,-90,-12,12),
                          cmap="viridis", norm=PowerNorm(0.5, vmin=0, vmax=maximum), aspect="auto")
        ax.set(ylabel="Galactic latitude (deg)", title=f"{lows[i]:.1f}–{highs[i]:.1f} GeV")
        fig.colorbar(image, ax=ax, label="Counts per pixel")
    axes[-1].set_xlabel("Galactic longitude (deg)")
    fig.savefig(out / "fermi_lat_observed_counts.pdf")
    plt.close(fig)
    return {"evidence_type": "observed selected photon counts and calculated exposure",
            "epoch": [start, end], "weekly": weekly,
            "bounds_GeV": np.column_stack((lows, highs)).tolist(),
            "total_counts_by_energy": total.sum(axis=(1,2)).tolist(),
            "exposure_min_cm2_s_by_sampling_energy": exposure.min(axis=(1,2)).tolist(),
            "exposure_max_cm2_s_by_sampling_energy": exposure.max(axis=(1,2)).tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=("benchmark", "pilot"))
    parser.add_argument("--run", required=True, type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.kind == "benchmark":
        if args.archive is None:
            parser.error("--archive is needed for the benchmark")
        result = benchmark(args.archive, args.run)
        filename = "fermi_counts_benchmark.json"
    else:
        result = observed_pilot(args.run, args.out)
        filename = "fermi_lat_observed_counts.json"
    (args.out / filename).write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
