"""Calibrate graph and matched-template diagnostics on held-out synthetic skies."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy_healpix import HEALPix
from scipy import sparse
from scipy.stats import rankdata

from residual_sky.tomography import (energy, laplacian, null_energy_trace,
                                     pearson_after_refit, spherical_edges, symmetric_adjacency)


METHODS = ("angular", "physical_graphs", "matched_templates")
SCENARIOS = ("baseline", "source", "transport", "halo", "leptonic",
             "foreground_twin", "foreground_out_of_model")


def setup(config):
    grid = HEALPix(nside=config["nside"], order="ring")
    lon, lat = grid.healpix_to_lonlat(np.arange(grid.npix))
    ell, bee = lon.wrap_at(180*u.deg).rad, lat.rad
    vectors = np.column_stack((np.cos(ell)*np.cos(bee), np.sin(ell)*np.cos(bee), np.sin(bee)))
    gc_angle = np.arccos(np.clip(vectors[:, 0], -1, 1))
    plane = np.exp(-0.5*(bee / 0.043)**2)
    ridge = np.exp(-0.5*((bee - 0.026*np.sin(4*ell)) / 0.024)**2)
    gas = 0.075 + plane*(0.75 + 0.27*np.cos(6*ell)**2) + 0.45*ridge*np.cos(4*ell)**4
    broad = np.exp(-0.5*(bee / 0.19)**2) * (0.7+0.3*np.cos(ell)**2)
    exposure = 0.82 + 0.18 * np.cos(2*ell + bee) ** 2
    source = np.zeros(grid.npix)
    positions = np.deg2rad([-66, -44, -18, 12, 37, 64])
    for longitude, amplitude in zip(positions, (1.0, 0.8, 1.9, 1.1, 1.5, 0.8)):
        dist = np.arccos(np.clip(vectors[:, 0]*np.cos(longitude) +
                                 vectors[:, 1]*np.sin(longitude), -1, 1))
        source += amplitude * np.exp(-0.5 * (dist / 0.038) ** 2)
    sky = {
        "baseline": gas + 0.45*broad + 0.18,
        "source": source,
        "transport": gas*(0.2+np.exp(-0.5*(ell/0.48)**2)),
        "halo": 1/(1+(gc_angle/0.23)**2),
        "leptonic": broad*(0.6+0.4*np.cos(3*ell+0.6)**2),
        "foreground_out_of_model": gas*(0.3+np.cos(8*ell+1.3)**4),
    }
    width = np.deg2rad(config["psf_degrees"])
    i, j, angle = spherical_edges(vectors, 4 * width)
    psf = symmetric_adjacency(grid.npix, i, j, np.exp(-0.5 * (angle / width)**2))
    psf += sparse.eye(grid.npix, format="csr")
    psf = psf @ sparse.diags(1 / np.asarray(psf.sum(axis=0)).ravel())
    assert np.max(np.abs(np.asarray(psf.sum(axis=0)).ravel()-1)) < 1e-12
    mask = ((np.abs(ell) < np.deg2rad(config["roi_longitude_degrees"])) &
            (np.abs(bee) < np.deg2rad(config["roi_latitude_degrees"])) &
            (gc_angle > np.deg2rad(config["central_mask_degrees"])))
    folded = {}
    for name, intensity in sky.items():
        pixel_counts = (psf @ (exposure * intensity))[mask]
        folded[name] = pixel_counts / pixel_counts.sum()
    folded["foreground_twin"] = folded["transport"].copy()

    i, j, angle = spherical_edges(vectors[mask], np.deg2rad(config["edge_radius_degrees"]))
    angular = np.exp(-0.5*(np.rad2deg(angle) / config["edge_sigma_degrees"])**2)
    tracer = np.log(gas[mask])
    latitude_bin = np.floor(np.rad2deg(bee[mask])/2).astype(int)
    shuffled = tracer.copy()
    random = np.random.default_rng(config["graph_seed"])
    for band in np.unique(latitude_bin):
        index = latitude_bin == band
        shuffled[index] = random.permutation(tracer[index])
    weights = {
        "angular": angular,
        "gas": angular * np.exp(-0.5*((tracer[i]-tracer[j])/config["gas_log_sigma"])**2),
        "shuffled_gas": angular * np.exp(-0.5*((shuffled[i]-shuffled[j])/config["gas_log_sigma"])**2),
        "halo": angular * np.exp(-0.5*((gc_angle[mask][i] - gc_angle[mask][j])/0.035)**2),
    }
    graphs = {name: laplacian(mask.sum(), i, j, weight) for name, weight in weights.items()}
    degrees = np.bincount(np.r_[i, j], minlength=mask.sum())
    return folded, graphs, {"nodes": int(mask.sum()), "candidate_edges": len(i),
                             "edge_radius_degrees": config["edge_radius_degrees"],
                             "unweighted_degree_range": [int(degrees.min()), int(degrees.max())]}


def scores(counts, null, graphs, matched):
    residual = pearson_after_refit(counts, null)
    centered = {name: energy(residual, matrix) - null_energy_trace(matrix, null)
                for name, matrix in graphs.items()}
    features = np.column_stack((centered["angular"], centered["gas"]-centered["shuffled_gas"],
                                centered["halo"]-centered["angular"]))
    return features, residual @ matched


def detection_scores(features, matched, mean, scale):
    standardized = (features - mean) / scale
    return np.column_stack((standardized[:, 0], np.max(np.abs(standardized), axis=1),
                            np.max(matched, axis=1)))


def wilson(successes, total):
    fraction = successes / total
    z = 1.959963984540054
    denominator = 1 + z*z/total
    center = (fraction + z*z/(2*total))/denominator
    radius = z*np.sqrt(fraction*(1-fraction)/total + z*z/(4*total*total))/denominator
    return [max(0, center-radius), min(1, center+radius)]


def run(config):
    maps, graphs, geometry = setup(config)
    null = maps["baseline"]
    directions = np.column_stack([(maps[name]-null)/np.sqrt(null) for name in SCENARIOS[1:5]])
    directions /= np.linalg.norm(directions, axis=0)
    total = config["expected_baseline_counts"]
    independent = np.random.SeedSequence(config["simulation_seed"]).spawn(2+len(SCENARIOS))

    def draw(count, seed, template, fraction):
        rate = total * (null + fraction * template)
        rng = np.random.default_rng(seed)
        batches = [scores(rng.poisson(rate, size=(min(128, count-i), len(null))), null, graphs,
                          directions) for i in range(0, count, 128)]
        return tuple(np.vstack(group) for group in zip(*batches))

    train, _ = draw(config["training_trials"], independent[0], null, 0)
    mean, scale = train.mean(axis=0), train.std(axis=0, ddof=1)
    val = draw(config["calibration_trials"], independent[1], null, 0)
    reference = detection_scores(*val, mean, scale)
    threshold = np.quantile(reference, 1-config["alpha"], axis=0, method="higher")
    samples = {}
    entries = {}
    count = config["test_trials_per_scenario"]
    for scenario, seed in zip(SCENARIOS, independent[2:]):
        fraction = 0 if scenario == "baseline" else config["signal_fraction_of_baseline"]
        stats = detection_scores(*draw(count, seed, maps[scenario], fraction), mean, scale)
        samples[scenario] = stats
        exceed = (stats > threshold).sum(axis=0)
        entries[scenario] = {
            "injected_fraction": fraction, "rejections": exceed.tolist(),
            "fraction_rejected": (exceed/count).tolist(),
            "wilson_interval_95pct": [wilson(n, count) for n in exceed],
        }
    for scenario, stats in samples.items():
        if scenario == "baseline":
            continue
        ranking = rankdata(np.vstack((stats, samples["baseline"])), axis=0)
        entries[scenario]["auc_against_matched_baseline"] = (
            (ranking[:count].sum(axis=0) - count*(count+1)/2)/count**2).tolist()
    return {
        "evidence_type": "synthetic single-band pilot",
        "config": config,
        "geometry": geometry,
        "methods": list(METHODS),
        "calibrated_thresholds": threshold.tolist(),
        "training_graph_contrast_means": mean.tolist(),
        "training_graph_contrast_sd": scale.tolist(),
        "null_energy_traces": {name: null_energy_trace(matrix, null) for name, matrix in graphs.items()},
        "transport_foreground_twin_max_probability_delta": float(
            np.max(np.abs(maps["transport"]-maps["foreground_twin"]))),
        "held_out": entries,
    }


def plot(results, path):
    results = results["held_out"]
    fig, ax = plt.subplots(figsize=(9.2, 3.9), layout="constrained")
    labels = ("Null", "Source", "Transport", "Halo", "Leptonic", "Foreground twin", "Other gas error")
    x = np.arange(len(results))
    colors = ("#608298", "#166c61", "#b4582c")
    for j, (label, color) in enumerate(zip(("Angular graph", "Physical graph scan", "Matched scores"), colors)):
        rates = [entry["fraction_rejected"][j] for entry in results.values()]
        intervals = np.array([entry["wilson_interval_95pct"][j] for entry in results.values()])
        offsets = x + (j-1)*0.18
        ax.errorbar(offsets, rates, yerr=[rates-intervals[:, 0], intervals[:, 1]-rates],
                    fmt="o", color=color, capsize=2, label=label)
    ax.axhline(0.05, linestyle=":", color="#697477")
    ax.set(xticks=x, xticklabels=labels, ylabel="Held-out rejection fraction", ylim=(0, 1.035))
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncols=3, frameon=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    result = run(config)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "graph_pilot.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    plot(result, args.out / "graph_pilot.pdf")
    print(json.dumps(result["held_out"], indent=2))


if __name__ == "__main__":
    main()
