"""Quantify ideal right-ascension projection after public true-space acceptance."""
import argparse
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix

from residual_sky.halo import decay_column
from residual_sky.instruments.icecube_cascade import load_kra


TRUE_ENERGY_GEV = (1e4, 1e5)
DETECTORS = ("IC40", "IC59", "IC79", "IC86")


def geometric_transfer(grid):
    ra, dec = grid.healpix_to_lonlat(np.arange(grid.npix))
    _, rings, counts = np.unique(np.round(np.sin(dec.rad), 12), return_inverse=True, return_counts=True)
    assert len(counts) == 4*grid.nside-1
    return ra, dec, rings, counts


def project_right_ascension(values, rings, counts):
    means = np.bincount(rings, weights=values) / counts
    return values-means[rings]


def fold(templates, energies_left, root, declination):
    energies_right = np.r_[energies_left[1:], energies_left[-1]*1.1]
    exposure = np.zeros(len(declination))
    for detector in DETECTORS:
        area_file = root/"irfs"/f"{detector}_effectiveArea.csv"
        area = np.loadtxt(area_file)
        livetime = 0.0
        for table in (root/"uptime").glob(f"{detector}*_exp.csv"):
            intervals = np.loadtxt(table)
            livetime += float(np.sum(intervals[:, 1]-intervals[:, 0]))*86400
        for lower, upper in np.unique(area[:, 2:4], axis=0):
            rows = area[(area[:, 2] == lower) & (area[:, 3] == upper)]
            lo = np.maximum(10**rows[:, 0], TRUE_ENERGY_GEV[0])
            hi = np.minimum(10**rows[:, 1], TRUE_ENERGY_GEV[1])
            overlap = np.maximum(0, np.minimum(hi[:, None], energies_right) -
                                 np.maximum(lo[:, None], energies_left))
            energy_weights = livetime * (rows[:, 4] @ overlap)
            mask = (declination >= lower) & (declination < upper)
            exposure[mask] += templates[mask] @ energy_weights
    assert np.all(exposure >= 0) and exposure.sum() > 0
    return exposure/exposure.sum()


def run(root, cascade, kra):
    pi0 = np.load(cascade/"Fermi-LAT_pi0_map.npy")
    grid = HEALPix(nside=int(np.sqrt(len(pi0)/12)), order="ring", frame="icrs")
    ra, dec, rings, ring_size = geometric_transfer(grid)
    bands = np.geomspace(*TRUE_ENERGY_GEV, 202)[:-1]
    galactic = SkyCoord(ra=ra, dec=dec).galactic
    halo = decay_column(np.cos(galactic.l.rad)*np.cos(galactic.b.rad), "nfw")
    physical_maps = {}
    for model, template in (("pi0_fixed_gamma_2p7", pi0), ("nfw_fixed_gamma_2p7", halo),
                            ("isotropic_fixed_gamma_2p7", np.ones(len(pi0)))):
        physical_maps[model] = fold(template[:, None]*((bands/1e5)**-2.7)[None, :],
                                    bands, root, dec.to_value(u.deg))
    for model in ("kra5", "kra50"):
        intensity, energy = load_kra(kra/f"KRA-gamma_{model[3:]}PeV_maps_energies.tuple.npy", model)
        if len(intensity) != grid.npix:
            raise ValueError("Template geometry does not match the pi0 release")
        physical_maps[model] = fold(intensity, energy, root, dec.to_value(u.deg))
        del intensity
    modes = {name: project_right_ascension(v, rings, ring_size) for name, v in physical_maps.items()}
    order = [name for name in modes if not name.startswith("isotropic")]
    vectors = np.stack([modes[name] for name in order])
    lengths = np.linalg.norm(vectors, axis=1)
    cosine = (vectors @ vectors.T) / np.outer(lengths, lengths)
    return {
        "evidence_type": "true-direction response model diagnostic",
        "true_neutrino_energy_GeV": list(TRUE_ENERGY_GEV),
        "nside": grid.nside, "detectors": list(DETECTORS),
        "metric": "squared norm fraction retained after exact equal-area RA-ring projection",
        "fraction_retained": {name: float((modes[name] @ modes[name])/(v @ v))
                              for name, v in physical_maps.items()},
        "projected_cosine_order": order, "projected_cosine": cosine.tolist(),
        "limitations": "Effective area and measured livetime only; reconstructed direction, smearing, energy proxy and empirical noise excluded.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--cascade", type=Path, required=True)
    parser.add_argument("--kra", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.data, args.cascade, args.kra)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
