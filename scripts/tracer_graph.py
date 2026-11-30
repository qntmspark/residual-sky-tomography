"""Build reproducible Galactic H I and CO graph operators from archival tracers."""

import argparse
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from residual_sky.tomography import laplacian, spherical_edges


def aggregate(data, native_nside, ordering, output_nside, explicit_indices=None):
    if native_nside % output_nside or ordering not in ("RING", "NESTED"):
        raise ValueError("Incompatible HEALPix map")
    target = np.zeros(12*output_nside**2)
    weights = np.zeros_like(target)
    hierarchy = (native_nside//output_nside)**2
    grid = HEALPix(nside=native_nside, order=ordering.lower())
    for start in range(0, len(data), 250_000):
        stop = min(start+250_000, len(data))
        index = np.arange(start, stop) if explicit_indices is None else explicit_indices[start:stop]
        child = grid.ring_to_nested(index) if ordering == "RING" else index
        if np.any(child < 0) or np.any(child >= grid.npix):
            raise ValueError("Out-of-range HEALPix index")
        parent = child // hierarchy
        values = data[start:stop]
        valid = (values > -1e20) & np.isfinite(values)
        target += np.bincount(parent[valid], weights=values[valid], minlength=len(target))
        weights += np.bincount(parent[valid], minlength=len(target))
    return np.divide(target, weights, out=np.full_like(target, np.nan), where=weights>0)


def run(cache, dest):
    nside = 64
    with fits.open(cache/"gas"/"NHI_HPX.fits", memmap=True) as archive:
        survey = archive[1]
        hi = aggregate(survey.data["NHI"], survey.header["NSIDE"], survey.header["ORDERING"], nside,
                       survey.data["HPXINDEX"])
    with fits.open(cache/"planck"/"COM_CompMap_CO-commander_0256_R2.00.fits", memmap=True) as archive:
        survey = archive["COMP-MAP-co10"]
        co = aggregate(survey.data["I_ML"].ravel(), survey.header["NSIDE"], survey.header["ORDERING"], nside)

    grid = HEALPix(nside=nside, order="nested")
    lon, lat = grid.healpix_to_lonlat(np.arange(grid.npix))
    ell, bee = lon.wrap_at(180*u.deg).rad, lat.rad
    keep = ((np.abs(np.rad2deg(ell))<90) & (np.abs(lat.deg)<12)
            & np.isfinite(hi) & np.isfinite(co) & (hi>0))
    xyz = np.column_stack((np.cos(ell)*np.cos(bee), np.sin(ell)*np.cos(bee), np.sin(bee)))[keep]
    i, j, angle = spherical_edges(xyz, np.deg2rad(2.05))
    geometry = np.exp(-0.5*(np.rad2deg(angle)/1.25)**2)
    hi_label = np.log(hi[keep]/1e20)
    # Arcsinh retains signed CO measurement noise and compresses strong lines.
    co_label = np.arcsinh(co[keep] / 2.0)
    atomic = np.exp(-0.5*((hi_label[i]-hi_label[j])/0.42)**2)
    molecular = np.exp(-0.5*((co_label[i]-co_label[j])/0.75)**2)
    random = np.random.default_rng(20261130)
    lat_bins = np.floor(lat.deg[keep]/2).astype(int)
    hi_control, co_control = hi_label.copy(), co_label.copy()
    for band in np.unique(lat_bins):
        members = np.flatnonzero(lat_bins == band)
        indices = random.permutation(members)
        hi_control[members], co_control[members] = hi_label[indices], co_label[indices]
    control = np.exp(-0.5*(((hi_control[i]-hi_control[j])/0.42)**2
                           + ((co_control[i]-co_control[j])/0.75)**2))
    weight = {"angular": geometry, "atomic": geometry*atomic, "molecular": geometry*molecular,
              "joint": geometry*atomic*molecular, "latitude_shuffled_joint": geometry*control}
    summary = {"evidence_type": "graphs built from archived gas tracers",
               "nside": nside, "ordering": "NESTED", "nodes": int(keep.sum()),
               "candidate_edges": len(i), "weights": {}}
    dest.mkdir(parents=True, exist_ok=True)
    arrays = {"pixel": np.flatnonzero(keep), "hi_cm2_inv": hi[keep], "co_krj_km_s_inv": co[keep],
              "first_index": i, "second_index": j, "separation_deg": np.rad2deg(angle)}
    for name, w in weight.items():
        l = laplacian(keep.sum(), i, j, w)
        components, _ = connected_components(l, directed=False)
        normalized = w/w.sum()
        summary["weights"][name] = {
            "numerical_components": components,
            "weight_mean_separation_deg": float(normalized @ np.rad2deg(angle)),
            "effective_edges": float(1/(normalized @ normalized)),
        }
        assert np.max(np.abs(np.asarray(l.sum(axis=1)).ravel())) < 1e-12
        sparse.save_npz(dest/f"graph_{name}.npz", l)
        arrays[name] = w
    np.savez_compressed(dest/"tracer_graph_geometry.npz", **arrays)
    (dest/"tracer_graph_geometry.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.cache, args.out)


if __name__ == "__main__":
    main()
