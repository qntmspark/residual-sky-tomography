
"""Add a central native angular tier to the calibrated late-epoch radiation bank."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from fermi_cycle2_models import diffuse, geometry, library, write_cube
from hermes_cycle4_bank import ENERGIES, compose, native_case, pixel_weights, render
from hermes_transport_maps import integrators, sig


LATITUDE = 2.0
SUBPIXELS = 8


def main(cache, out, member, component):
    case = f"calibrated_{member}"
    constant_co = component == "constant_co"
    gas = "hi" if component == "hi" else "h2"
    nside = 512 if gas == "hi" else 2048
    density = native_case(cache, case)
    folder = (cache / "final" / "co_bank") if constant_co else (cache / "cycle4" / "bank")
    prior = folder / f"{case}_1024" / f"{gas}_{case}_1024.fits"
    mode = "runtime_default" if constant_co else "published_2023"
    name = f"{component}_{case}_2048"
    work = out / name
    work.mkdir(parents=True, exist_ok=True)
    receipt = work / "radiation.json"
    cube_path = work / f"{name}.fits"
    xml = work / f"{name}.xml"
    if receipt.exists():
        archived = json.loads(receipt.read_text(encoding="utf-8"))
        assert archived["sha256"]["car"] == sig(cube_path)
        assert archived["sha256"]["previous_car"] == sig(prior)
        return
    lon, lat, area, header = geometry(.25)
    rows = np.abs(lat[:, 0]) < LATITUDE
    central_lon, central_lat, central_area = (field[rows] for field in (lon, lat, area))
    samples = pixel_weights([("fine", nside, 0, LATITUDE)], SUBPIXELS,
                            central_lon, central_lat, .25)
    cube = fits.getdata(prior).copy()
    if cube.shape != (len(ENERGIES), *lat.shape):
        raise ValueError("The previous cube has a different spatial or energy grid")
    (_, integrator), = integrators(density, [f"hadronic_{gas}"], False, "aafrag",
                                  [48, 48, 24], 360, 8.3, mode, ["proton", "helium"])
    native = {}
    zero_pixels = {}
    for i, energy in enumerate(ENERGIES):
        bitmap = work / f"native_{i:02d}.fits"
        intensities = {"fine": render(bitmap, nside, energy, integrator, LATITUDE + .5)}
        image, _ = compose(central_area, samples, intensities, central_lat.shape)
        if not np.any(image > 0):
            raise ValueError("The refined strip contains no positive intensity")
        zero_pixels[str(energy)] = int(np.count_nonzero(image == 0))
        cube[i, rows] = image
        native[str(energy)] = sig(bitmap)
        print(name, f"{i + 1}/{len(ENERGIES)}", energy, flush=True)
    write_cube(cube_path, cube, np.array(ENERGIES)*1000, header)
    library([diffuse(name, cube_path.resolve())], xml)
    record = {"case": case, "component": component, "native_nside": nside,
              "central_car_latitude_limit_deg": LATITUDE, "hermes_mask_margin_deg": .5,
              "car_subpixels_per_axis": SUBPIXELS,
              "fallback": "unchanged Level 1024 CAR bins outside the refined strip",
              "co_mode": mode, "valid_zero_intensity_pixels": zero_pixels, "car_integrated_differential_flux": (cube * area).sum(axis=(1, 2)).tolist(),
              "sha256": {"density": sig(density), "previous_car": sig(prior), "car": sig(cube_path),
                         "native": native}}
    receipt.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--member", choices=("base", "radial"), required=True)
    parser.add_argument("--component", choices=("hi", "h2", "constant_co"), required=True)
    args = parser.parse_args()
    main(args.cache, args.out, args.member, args.component)
