"""Generate standalone DRAGON2 FITS fixtures and compare HERMES to known interpolation."""
import argparse
import json
from pathlib import Path

from astropy import units as u
from astropy.io import fits
import numpy as np
from scipy.constants import c
from scipy.interpolate import RegularGridInterpolator


SPECIES = ((1, 1, "Proton"), (2, 4, "Helium"), (-1, 0, "Electron"), (1, 0, "Positron"))
CASES = {
    "constant": ((0., 4., 5), (-2., 3., 6), 0),
    "linear": ((0., 5., 8), (-2.25, 3., 8), 1),
    "nonlinear_offset": ((1.25, 7.5, 6), (-.75, 3.25, 5), 2),
    "nonlinear_fine": ((0., 12., 19), (-4., 6., 27), 2),
}


def write_fixture(path, radial, vertical, order):
    r, z = np.linspace(*radial), np.linspace(*vertical)
    e = 1.5 * 1.7 ** np.arange(5)
    p = fits.PrimaryHDU()
    p.header.update({"RMIN": r[0], "RMAX": r[-1], "DIMR": len(r),
                     "ZMIN": z[0], "ZMAX": z[-1], "DIMZ": len(z),
                     "EKMIN": e[0], "EKIN_FAC": 1.7, "DIME": len(e)})
    zz, rr, ee = np.meshgrid(z, r, e, indexing="ij")
    field = np.ones(zz.shape) * 12
    if order >= 1:
        field += 1.1 * rr + .72 * zz
    if order == 2:
        field += .4 * rr**2 + .15 * zz**2 + .19 * rr * zz
    spectra = []
    for i, (charge, mass, name) in enumerate(SPECIES):
        intensity = ((1 + .31 * i) * field * (ee / e[0]) ** (-.9 - .27 * i)).astype(np.float32)
        hdu = fits.ImageHDU(intensity, name=name.upper())
        hdu.header["Z_"] = charge
        hdu.header["A"] = mass
        hdu.header["BUNIT"] = "GeV^-1 m^-2 s^-1 sr^-1"
        spectra.append(hdu)
    fits.HDUList([p, *spectra]).writeto(path, checksum=True, overwrite=True)
    return r, z, e


def check(path, r, z, e):
    import pyhermes as h

    radius, height = np.meshgrid(r, z)
    nodes = np.column_stack((height.ravel(), radius.ravel()))
    mids_r, mids_z = (r[:-1] + r[1:]) / 2, (z[:-1] + z[1:]) / 2
    radius, height = np.meshgrid(mids_r, mids_z)
    centres = np.column_stack((height.ravel(), radius.ravel()))
    boundary = np.array([[z[0],r[0]], [z[0],r[-1]], [z[-1],r[0]], [z[-1],r[-1]],
                         [z[len(z)//2],r[0]], [z[len(z)//2],r[-1]]])
    points = {"node": nodes, "cell_center": centres, "boundary": boundary}
    beyond = {"radial_upper": (z[len(z)//2], r[-1] + .05),
              "vertical_lower": (z[0] - .05, r[len(r)//2]),
              "vertical_upper": (z[-1] + .05, r[len(r)//2])}
    if r[0] > 0:
        beyond["radial_lower"] = (z[len(z)//2], r[0] - .05)
    kpc, gev = h.units.kpc, h.units.GeV
    physical_conversion = c * (1*u.GeV).to_value(u.J) / (4*np.pi)

    def position(pair, phi=0.):
        zz, rr = pair
        return h.Vector3QLength(rr*np.cos(phi)*kpc, rr*np.sin(phi)*kpc, zz*kpc)

    def values(model, energy, coordinates, rotated=False):
        angle = .713 if rotated else 0.
        return np.array([float(model.getDensityPerEnergy(energy, position(p, angle))) *
                         physical_conversion for p in coordinates])

    output = {}
    with fits.open(path) as hdus:
        for i, (_, _, name) in enumerate(SPECIES, 1):
            model = h.cosmicrays.Dragon2D(str(path), [getattr(h, name)])
            axis = model.getEnergyAxis()
            energy_check = float(np.max(np.abs(np.asarray([float(q) for q in axis])/(e*float(gev))-1)))
            result = {"strata": {}, "energy_axis_max_relative_error": energy_check}
            inp = np.asarray(hdus[i].data, dtype=float)
            for key, group in points.items():
                relative = []
                for j, q in enumerate(axis):
                    expected = RegularGridInterpolator((z, r), inp[:, :, j])(group)
                    predicted = values(model, q, group)
                    relative.extend(abs(predicted/expected-1))
                result["strata"][key] = {"samples": len(relative), "max_relative_error": float(max(relative)),
                                          "median_relative_error": float(np.median(relative))}
            interior = centres[::max(1, len(centres)//12)]
            unrotated = values(model, axis[2], interior)
            rotated = values(model, axis[2], interior, rotated=True)
            results_outside = {region: float(values(model, axis[2], [pair])[0])
                               for region, pair in beyond.items()}
            result["outside_domain_flux"] = results_outside
            result["cylindrical_rotation_max_relative_error"] = float(np.max(abs(rotated/unrotated-1)))
            try:
                values(model, np.sqrt(e[1]*e[2])*gev, interior[:1])
            except (IndexError, RuntimeError, ValueError) as exc:
                result["non_node_energy"] = {"behavior": "raises", "exception": type(exc).__name__}
            else:
                result["non_node_energy"] = {"behavior": "returns"}
            demonstrate = (mids_z[0], mids_r[0])
            result["example"] = {
                "z_kpc": float(demonstrate[0]), "r_kpc": float(demonstrate[1]),
                "kinetic_energy_GeV": float(e[2]),
                "expected_flux": float(RegularGridInterpolator((z,r),inp[:,:,2])([demonstrate])[0]),
                "measured_flux": float(values(model, axis[2], [demonstrate])[0])
            }
            output[name] = result
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fixtures", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--build-label", required=True)
    p.add_argument("--require-spatial-tolerance", action="store_true")
    p.add_argument("--require-domain", action="store_true")
    a = p.parse_args()
    a.fixtures.mkdir(parents=True, exist_ok=True)
    data = {}
    for name, (radial, vertical, order) in CASES.items():
        path = a.fixtures / (name + ".fits")
        coords = write_fixture(path, radial, vertical, order)
        data[name] = {"radial_coordinates_kpc": coords[0].tolist(), "vertical_coordinates_kpc": coords[1].tolist(),
                      "kinetic_energy_GeV": coords[2].tolist(), "species":check(path, *coords)}
    cases = [species for x in data.values() for species in x["species"].values()]
    max_error = max(v["max_relative_error"] for case in cases for v in case["strata"].values())
    outside = max(abs(v) for case in cases for v in case["outside_domain_flux"].values())
    outcome = {"build": a.build_label, "cases": data, "max_relative_spatial_error": max_error,
               "maximum_absolute_flux_outside_domain": outside, "spatial_tolerance": 2e-6,
               "spatial_queries": sum(v["samples"] for case in cases for v in case["strata"].values()),
               "unit": "GeV^-1 m^-2 s^-1 sr^-1 after 4 pi / (c GeV[J]) conversion"}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(outcome, indent=2) + "\n")
    print({k: v for k, v in outcome.items() if k != "cases"}, flush=True)
    if a.require_spatial_tolerance and max_error > outcome["spatial_tolerance"]:
        raise SystemExit("Manufactured in-domain spatial regression failed")
    if a.require_domain and outside > 0:
        raise SystemExit("Out-of-domain manufactured flux is nonzero")


if __name__ == "__main__":
    main()
