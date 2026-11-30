"""Validate DR2 time coverage and conditional public response normalization."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def blocks(path, cols=None):
    return pd.read_csv(path, sep=r"\s+", skiprows=1, header=None, usecols=cols, chunksize=180_000)


def inspect(root):
    output = {"release": "IceTracks-DR2 v3.0", "seasons": {}, "responses": {}}
    for path in sorted((root / "events").glob("*.csv")):
        data = pd.concat(blocks(path), ignore_index=True).to_numpy()
        uptime = pd.concat(blocks(root / "uptime" / path.name), ignore_index=True).to_numpy()
        if data.shape[1] != 10 or uptime.shape[1] != 2:
            raise ValueError(f"Unexpected column count for {path.name}")
        start, stop = uptime.T
        if not (np.all(np.isfinite(data)) and np.all(stop > start) and
                np.all((data[:, 6] >= 0) & (data[:, 6] <= 360)) and
                np.all(np.abs(data[:, 7]) <= 90)):
            raise ValueError(f"Invalid rows in {path.name}")
        output["seasons"][path.stem] = {
            "events": len(data), "uptime_rows": len(uptime), "live_days_sum": float(np.sum(stop-start)),
            "first_event_mjd_utc": float(data[:, 3].min()),
            "last_event_mjd_utc": float(data[:, 3].max()),
            "duplicate_run_event_subevent_rows": int(len(data)-len(np.unique(data[:, :3], axis=0))),
        }

    for detector in ("IC40", "IC59", "IC79", "IC86"):
        area = pd.concat(blocks(root/"irfs"/f"{detector}_effectiveArea.csv")).to_numpy()
        if not (np.all(np.isfinite(area)) and np.all(area[:, 1] > area[:, 0]) and
                np.all(area[:, 3] > area[:, 2]) and np.all(area[:, 4] >= 0)):
            raise ValueError(f"Invalid effective area for {detector}")
        sums = None
        rows = 0
        zero_width_rows = 0
        positive_mass_nonpositive_width_rows = 0
        for chunk in blocks(root/"irfs"/f"{detector}_smearing.csv"):
            arr = chunk.to_numpy()
            if not (np.all(np.isfinite(arr))
                    and np.all(arr[:, [1,3]] > arr[:, [0,2]])
                    and np.all((arr[:, 10] >= 0) & (arr[:, 10] <= 1))):
                raise ValueError(f"Invalid smearing cells for {detector}")
            width_problem = np.any(arr[:, [5,7,9]] <= arr[:, [4,6,8]], axis=1)
            zero_width_rows += int(np.sum(width_problem & (arr[:, 10] == 0)))
            positive_mass_nonpositive_width_rows += int(np.sum(width_problem & (arr[:, 10] > 0)))
            partial = chunk.groupby([0, 1, 2, 3])[10].sum()
            sums = partial if sums is None else sums.add(partial, fill_value=0)
            rows += len(chunk)
        supported = sums[sums > 0].to_numpy()
        output["responses"][detector] = {
            "effective_area_rows": len(area), "max_true_log10_energy_GeV_edge": float(area[:, 1].max()),
            "smearing_rows": rows, "conditional_true_bins": len(sums),
            "zero_mass_bins": int((sums==0).sum()),
            "zero_mass_cells_with_nonpositive_width": zero_width_rows,
            "positive_mass_cells_with_nonpositive_width": positive_mass_nonpositive_width_rows,
            "positive_conditional_mass_range": [float(supported.min()), float(supported.max())],
            "positive_bins_within_1e-6_of_unit_mass": int(np.sum(np.abs(supported-1) < 1e-6)),
        }
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    output = inspect(args.data)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
