"""Populate the manuscript from checked numerical products."""

import argparse
import json
from pathlib import Path

CASES = {
    "released": "Released",
    "original": "Regenerated",
    "calibrated": "Recalibrated",
}
PROFILES = (
    "nominal",
    "ic_only",
    "ic_and_bands",
    "physical_mixture",
    "gas_and_spectral",
)


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def fmt(number):
    return "$" + f"{number:+.2f}" + "$"


def rows(values):
    return " \\\\\n".join(" & ".join(row) for row in values) + " \\\\"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parent.parent
    c4 = root / "results/cycle4"
    production = load(c4 / "production/production_likelihood.json")["results"]
    matched = load(c4 / "matched/matched_photons.json")[
        "geometric_coverage_and_profiles"
    ]
    data = {
        sample: load(args.profiles / sample / "profile.json")
        for sample in ("SOURCE", "early")
    }
    lines = []
    for sample, title in (("SOURCE", "Five years"), ("early", "104 weeks")):
        for case, label in CASES.items():
            for domain in ("full", "retained"):
                r = data[sample]["results"][case][domain]["levels"]["1024"]["profiles"]
                values = [
                    fmt(r[p]["delta_deviance"]) if p in r else "---" for p in PROFILES
                ]
                lines.append([title, label, domain.capitalize(), *values])
    complete = all("gas_and_spectral" in r["profiles"] for r in data.values())
    best = "gas_and_spectral" if complete else "ic_and_bands"
    info, matrix, final_gates = [], [], []
    for sample, title in (("SOURCE", "Five years"), ("early", "104 weeks")):
        for domain in ("full", "retained"):
            calibrated = data[sample]["results"]["calibrated"][domain]
            r = calibrated["levels"]["1024"]
            s = r["paired_changes"][f"{best}_minus_nominal"]
            ratios = [
                v["models"]["conventional"]["transport_information_fraction_all"]
                for v in (r["profiles"]["nominal"], r["profiles"][best])
            ]
            info.append(
                [
                    title,
                    domain.capitalize(),
                    *(f"{100 * v:.2f}" for v in ratios),
                    f"{s['total']['fixed_prediction_sigma']:.2f}",
                ]
            )
            for name in ("west", "inner", "east"):
                matrix.append(
                    [
                        title,
                        domain.capitalize(),
                        name.capitalize(),
                        *[fmt(s[f"{name}_band{i + 1}"]["value"]) for i in range(4)],
                    ]
                )
            for profile, case in calibrated["refinement"].items():
                final_gates.append(
                    [
                        title,
                        domain.capitalize(),
                        profile.replace("_", r"\_"),
                        fmt(case["nside512"]),
                        fmt(case["nside1024"]),
                        "Yes" if case["passes"] else "No",
                    ]
                )
    d = data["SOURCE"]["results"]["calibrated"]["full"]["levels"]["1024"]
    spatial = d["paired_changes"][f"{best}_minus_nominal"]
    bins = [spatial[f"band{i + 1}"]["value"] for i in range(4)]
    text_geo = (
        f"The broadest five-year full-domain profile changes the calibrated contrast by "
        f"{fmt(spatial['total']['value'])}. The central longitude sector contributes "
        f"{fmt(spatial['inner']['value'])}, with contributions of "
        f"{fmt(spatial['west']['value'])} west and {fmt(spatial['east']['value'])} east. "
        f"In ascending reconstructed band order the shifts are "
        f"{', '.join(fmt(x) for x in bins[:-1])} and {fmt(bins[-1])}."
    )

    def value(sample, domain, name):
        return fmt(
            data[sample]["results"]["calibrated"][domain]["refinement"][name][
                "nside1024"
            ]
        )

    if complete:
        text_co = (
            f"With a same-grid constant-CO component in addition to alternate IC, "
            f"the early calibrated full contrast is {value('early', 'full', 'physical_mixture')} with tied gas amplitudes "
            f"and {value('early', 'full', best)} with independent bands. The early retained values are "
            f"{value('early', 'retained', 'physical_mixture')} and {value('early', 'retained', best)}. "
            f"The same comparison on five years gives {value('SOURCE', 'full', 'physical_mixture')} and "
            f"{value('SOURCE', 'full', best)} for the full sky region and "
            f"{value('SOURCE', 'retained', 'physical_mixture')} and {value('SOURCE', 'retained', best)} for the retained region."
        )
    else:
        text_co = "The same-grid constant-CO mixture is still being calculated in this working compilation."
    abstract = (
        f"For the recalibrated pair on identical early photons, the full-domain deviance contrast "
        f"changes from {value('early', 'full', 'nominal')} to {value('early', 'full', 'ic_and_bands')} with flexible gas spectra."
    )
    if complete:
        abstract += f" Including constant CO gives {value('early', 'full', best)} in the flexible profile."
    detector = [
        [
            name.replace("_", " "),
            *[
                fmt(production[name]["contrasts"]["calibrated"][dom]["nside1024"])
                for dom in ("full", "retained")
            ],
        ]
        for name in (
            "SOURCE",
            "early",
            "late",
            "PSF0",
            "PSF1",
            "PSF2",
            "PSF3",
            "PSF_joint",
            "CLEAN",
        )
    ]
    tev = []
    for region, title in (("inner", "Inner"), ("outer", "Outer")):
        for instr in ("WCDA", "KM2A"):
            data_row = matched[region][instr]["0.8"]["models"]
            seq = [data_row["calibrated_" + m] for m in ("base", "radial")]
            tev.extend(
                [
                    [
                        title,
                        "LAT / " + instr,
                        *[f"{r['LAT']['normalization']:.3f}" for r in seq],
                    ],
                    [
                        title,
                        instr,
                        *[
                            f"{r['TeV']['hadronic_scale']['0.0']['0.5']['normalization']:.3f}"
                            for r in seq
                        ],
                    ],
                ]
            )
    macros = {
        "FinalAbstract": abstract,
        "FinalProfileRows": rows(lines),
        "FinalCOResult": text_co,
        "FinalSpatialResult": text_geo,
        "FinalInformationRows": rows(info),
        "FinalDetectorRows": rows(detector),
        "FinalMatchedRows": rows(tev),
        "FinalBandPartitionRows": rows(matrix),
        "FinalGateRows": rows(final_gates),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        "% Generated by scripts/write_final_tex.py from archived results.\n"
        + "\n".join(rf"\newcommand{{\{k}}}{{{v}}}" for k, v in macros.items())
        + "\n",
        encoding="ascii",
    )


if __name__ == "__main__":
    main()
