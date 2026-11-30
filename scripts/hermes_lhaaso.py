"""Project public HERMES Galactic intensities through the WCDA publication mask."""
import argparse
import gzip
from io import BytesIO
import json
from pathlib import Path
import shutil
import tarfile
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import Galactic, SkyCoord
from astropy.io import fits
from astropy_healpix import HEALPix
from scipy.linalg import cho_factor, cho_solve
from scipy.spatial import cKDTree

from acquire import fetch


MASK_URL = "https://arxiv.org/src/2411.16021v4"
COMPONENTS = {"Abs_HI": "hadronic", "Abs_H2": "hadronic", "IC_cmb": "inverse_compton",
              "IC_isrf": "inverse_compton", "BremsHI": "bremsstrahlung", "BremsH2": "bremsstrahlung"}
FACTORS = (0.0, 0.5, 1.0)


def vectors(sky):
    return sky.cartesian.xyz.value.T


def sky_weights(mask_table, in_nside, sampling_nside):
    sample = HEALPix(nside=sampling_nside, order="nested", frame=Galactic())
    native = HEALPix(nside=in_nside, order="ring", frame=Galactic())
    pixel = np.arange(sample.npix)
    lon, lat = sample.healpix_to_lonlat(pixel)
    use = (lon.deg>=15) & (lon.deg<235) & (np.abs(lat.deg)<5)
    lon, lat = lon[use], lat[use]
    neighbors = cKDTree(vectors(SkyCoord(l=lon, b=lat, frame=Galactic())))
    sources = SkyCoord(ra=mask_table[:, 0]*u.deg, dec=mask_table[:, 1]*u.deg).galactic
    keep = np.ones(len(lon), dtype=bool)
    for x, radius in zip(vectors(sources), mask_table[:, 2]):
        excluded = neighbors.query_ball_point(x, 2*np.sin(np.deg2rad(radius)/2))
        keep[excluded] = False
    parent = native.lonlat_to_healpix(lon, lat)
    masks = {"inner": lon.deg<125, "outer": lon.deg>=125}
    weights, coverage = {}, {}
    for region, selection in masks.items():
        good = selection & keep
        weights[region] = np.bincount(parent[good], minlength=native.npix)/np.sum(good)
        coverage[region] = {"retained_area_fraction": float(good.sum()/selection.sum()),
                            "retained_solid_angle_sr": float(good.sum()*sample.pixel_area.to_value(u.sr))}
    return weights, coverage


def project_map(hdus, weight, energies):
    components = {"inner": [], "outer": []}
    native_energy = []
    for layer in hdus[1:]:
        if layer.header["ORDERING"] != "RING" or layer.header["COORDSYS"] != "G":
            raise ValueError("Expected Galactic RING intensity")
        energy = (layer.header["ENERGY"]*u.J).to_value(u.TeV)
        if energy < 0.6 or energy > 125:
            continue
        values = layer.data["TFLOAT"]
        if any(len(w) != len(values) for w in weight.values()):
            raise ValueError("Unexpected native map resolution")
        if layer.header["TUNIT1"] != "GeV^-1 m^-2 s^-1 sr^-1":
            raise ValueError("Unexpected HERMES intensity units")
        native_energy.append(energy)
        for region, w in weight.items():
            selected = w>0
            if np.any(~np.isfinite(values[selected])) or np.any(values[selected]<0):
                raise ValueError("Unsupported model pixel in WCDA mask")
            # Convert per GeV and per square metre to per TeV and per square centimetre.
            components[region].append(float(w[selected] @ values[selected]) * 0.1)
    out = {}
    for region, curve in components.items():
        curve = np.array(curve)
        assert np.all(curve > 0) and np.all(np.diff(native_energy)>0)
        assert np.all((energies[region]>=native_energy[0]) & (energies[region]<=native_energy[-1]))
        out[region] = np.exp(np.interp(np.log(energies[region]), np.log(native_energy), np.log(curve)))
    return out


def fit_scale(data, predicted, rho):
    stat = (data.stat_error_lower.to_numpy()+data.stat_error_upper.to_numpy())/2
    sys = data.systematic_error.to_numpy()
    # Dimensionless re-expression preserves precision of the factorization.
    units = 1e-12
    stat, sys = stat/units, sys/units
    y, pred = data.flux.to_numpy()/units, predicted/units
    covariance = np.diag(stat**2+(1-rho)*sys**2)+rho*np.outer(sys, sys)
    factor = cho_factor(covariance)
    inv_pred = cho_solve(factor, pred)
    amplitude = max(0, (y @ inv_pred)/(pred @ inv_pred))

    def chi2(a):
        difference = y-a*pred
        return float(difference @ cho_solve(factor, difference))

    return {"normalization": float(amplitude), "conditional_normalization_sd": float((pred@inv_pred)**-0.5),
            "chi2_nominal_normalization": chi2(1), "chi2_fitted_normalization": chi2(amplitude),
            "nominal_dof_after_fit": len(y)-1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    args = parser.parse_args()
    source = args.cache/"lhaaso"/"wcda-source"
    mask_file = fetch(MASK_URL, source)
    with tarfile.open(source, "r:*") as tar:
        mask = np.loadtxt(tar.extractfile("anc/Mask.txt"))
    measured = pd.read_csv(args.results/"lhaaso_wcda_spectrum.csv")
    region_data = {name: frame for name, frame in measured.groupby("region", sort=False)}
    energies = {name: frame.mean_energy_TeV.to_numpy() for name, frame in region_data.items()}
    output = {"evidence_type": "archival published WCDA flux fit",
              "HERMES_release_doi": "10.5281/zenodo.12802088",
              "WCDA_mask_archive": mask_file, "mask_circles": len(mask),
              "approximation": "Equal-solid-angle projection at published effective energy, matched by region and mask; selection weighting and covariance may differ from collaboration likelihood.",
              "models": {}}
    provenance = args.cache/"hermes"
    all_predictions = []
    for model, native in (("base_min", 64), ("gamma_optimized_min", 512)):
        weight, coverage = sky_weights(mask, native, 512)
        predictions = {name: {} for name in energies}
        for tag, kind in COMPONENTS.items():
            if model == "base_min":
                member = f"BaseMin-{tag}_nside64.fits.gz"
                with ZipFile(provenance/"BaseModel_All.zip") as archive:
                    content = BytesIO(gzip.decompress(archive.read(member)))
                with fits.open(content) as hdus:
                    projected = project_map(hdus, weight, energies)
            else:
                # Map layers are large. Decompress once so FITS can memory-map
                # the selected layers without replaying the compressed stream.
                source_file = provenance/f"VariableMin-{tag}_nside512.fits.gz"
                with TemporaryDirectory(dir=provenance) as temporary:
                    uncompressed = Path(temporary)/"map.fits"
                    with gzip.open(source_file, "rb") as source, uncompressed.open("wb") as sink:
                        shutil.copyfileobj(source, sink, 1 << 22)
                    with fits.open(uncompressed, memmap=True) as hdus:
                        projected = project_map(hdus, weight, energies)
            print(f"Projected {model} {tag}", flush=True)
            for name, values in projected.items():
                predictions[name][kind] = predictions[name].get(kind, 0) + values
        output["models"][model] = {"mask_coverage": coverage, "regions": {}}
        for name, spectrum in predictions.items():
            total = sum(spectrum.values())
            data = region_data[name]
            fits_by_rho = {str(rho): fit_scale(data, total, rho) for rho in FACTORS}
            output["models"][model]["regions"][name] = fits_by_rho
            all_predictions.append(pd.DataFrame({"model": model, "region": name, "energy_TeV": energies[name],
                                                  **spectrum, "total": total}))
    path = args.results/"lhaaso_hermes_comparison"
    pd.concat(all_predictions).to_csv(path.with_suffix(".csv"), index=False)
    path.with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
