"""Check paired-fit closure and parity with the verified production contrast bank."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(root, data):
    baseline = root / "results/cycle4/production/production_likelihood.json"
    old = json.loads(baseline.read_text())["results"]
    controls = {}
    for sample in ("SOURCE", "early"):
        archive = data / sample / "response_bank.npz"
        map_file = data / sample / "local_deviance.npz"
        profile = data / sample / "profile.json"
        rows = json.loads(profile.read_text())
        contrasts = rows["results"]
        if not {
            "nominal",
            "ic_only",
            "ic_and_bands",
            "physical_mixture",
            "gas_and_spectral",
        }.issubset(rows["profiles"]):
            raise ValueError(f"Incomplete foreground profiles for {sample}")
        np.testing.assert_allclose(
            rows["energy_bands_GeV"],
            [3.1622776602, 10, 31.622776602, 100, 316.22776602],
        )
        maximum_delta = 0.0
        max_closure = 0.0
        max_kkt = 0.0
        checks = 0
        constant_co_shapes = {}
        with np.load(archive) as r, np.load(map_file) as fields:
            if sample == "SOURCE":
                with np.load(baseline.parent / "source_response_bank.npz") as source:
                    for key in source.files:
                        np.testing.assert_array_equal(source[key], r[key])
            shape = r["counts"].shape
            for kind, domains in contrasts.items():
                for member in ("base", "radial"):
                    tag = f"{kind}_{member}"
                    coarse, fine = (
                        r[f"{tag}_{level}_constant_co"].astype(float)
                        for level in (512, 1024)
                    )
                    differ = fine - coarse
                    relative_l1 = np.abs(differ).sum() / fine.sum()
                    band_sum = fine.reshape(4, -1).sum(axis=1)
                    band_drift = np.abs(differ.reshape(4, -1).sum(axis=1)) / band_sum
                    constant_co_shapes[tag] = {
                        "relative_l1": float(relative_l1),
                        "relative_band_total_drift": band_drift.tolist(),
                        "passes_2_percent": bool(
                            relative_l1 <= 0.02 and np.max(band_drift) <= 0.02
                        ),
                    }
                for domain, detail in domains.items():
                    selected = np.broadcast_to(r[f"region_{domain}"], shape)
                    assert r["counts"][selected].sum() == detail["counts"]
                    for level, row in detail["levels"].items():
                        reference = old[sample]["contrasts"][kind][domain][
                            f"nside{level}"
                        ]
                        delta = row["profiles"]["nominal"]["delta_deviance"]
                        maximum_delta = max(maximum_delta, abs(delta - reference))
                        np.testing.assert_allclose(delta, reference, atol=8e-4, rtol=0)
                        for name, p in row["profiles"].items():
                            max_closure = max(max_closure, abs(p["closure"]))
                            max_kkt = max(
                                max_kkt, max(f["kkt"] for f in p["models"].values())
                            )
                            if level == "1024":
                                map_value = fields[f"{kind}_{domain}_{name}"]
                                assert np.array_equal(np.isfinite(map_value), selected)
                                np.testing.assert_allclose(
                                    np.nansum(map_value),
                                    p["delta_deviance"],
                                    atol=1e-7,
                                    rtol=0,
                                )
                                for i, ch in enumerate(np.split(map_value, 4)):
                                    np.testing.assert_allclose(
                                        np.nansum(ch),
                                        p["decomposition"][f"band{i + 1}"]["value"],
                                        atol=1e-7,
                                        rtol=0,
                                    )
                                checks += 1
                        if level == "1024":
                            for comparison, regions in row["paired_changes"].items():
                                second, first = comparison.split("_minus_")
                                shift = (
                                    fields[f"{kind}_{domain}_{second}"]
                                    - fields[f"{kind}_{domain}_{first}"]
                                )
                                for region in ("west", "inner", "east"):
                                    region_mask = np.broadcast_to(
                                        r[f"region_{region}"], shape
                                    )
                                    np.testing.assert_allclose(
                                        np.nansum(shift[region_mask]),
                                        regions[region]["value"],
                                        atol=1e-7,
                                        rtol=0,
                                    )
            assert max_closure <= 1e-7
            assert max_kkt <= 2e-6
        controls[sample] = {
            "finest_local_fields_checked": checks,
            "maximum_nominal_difference_from_cycle4": maximum_delta,
            "maximum_local_global_difference": max_closure,
            "maximum_projected_gradient": max_kkt,
            "constant_co_count_shape_controls": constant_co_shapes,
            "SHA256": {p.name: digest(p) for p in (archive, map_file, profile)},
        }
    previous = json.loads(
        (
            root / "results/cycle4/foreground_profiles/observed_nuisance_profile.json"
        ).read_text()
    )
    observed = previous["results"]["calibrated"]["full"]["contrasts"]
    np.testing.assert_allclose(
        [observed["nominal"], observed["gas_and_spectral"]],
        [-137.29, 265.16],
        atol=0.011,
    )
    return controls


def rerun_anchor(data):
    """Fit the central two-year comparison from the portable archive alone."""
    from lat_cycle4_production import supported_fit
    from lat_final_profile import design, local_contrast

    sample = data / "early"
    with np.load(sample / "response_bank.npz") as file:
        archive = dict(file)
    observed = archive["counts"].ravel()
    archived = json.loads((sample / "profile.json").read_text())
    reference = archived["results"]["calibrated"]["full"]["levels"]["1024"]["profiles"]
    output = {}
    for name in ("nominal", "ic_and_bands", "physical_mixture", "gas_and_spectral"):
        matrices = [
            design(archive, f"calibrated_{family}_1024", name)[0]
            for family in ("base", "radial")
        ]
        results = [supported_fit(observed, m) for m in matrices]
        means = [m @ f.scale for m, f in zip(matrices, results)]
        delta = results[1].deviance - results[0].deviance
        local, _ = local_contrast(observed, *means)
        np.testing.assert_allclose(local.sum(), delta, atol=1e-7, rtol=0.0)
        np.testing.assert_allclose(
            delta, reference[name]["delta_deviance"], atol=1e-6, rtol=0.0
        )
        output[name] = delta
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=Path(__file__).resolve().parent.parent
    )
    parser.add_argument("--profiles", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--rerun-calibrated", action="store_true")
    a = parser.parse_args()
    result = verify(a.root, a.profiles)
    if a.rerun_calibrated:
        result["independent_early_full_calibrated_refit"] = rerun_anchor(a.profiles)
    serialized = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if a.out:
        a.out.write_text(serialized, encoding="utf-8")
    print(serialized, end="")


if __name__ == "__main__":
    main()
