"""Run the public SkyLLH v26.1.0 NGC 1068 fit on DR2 v3 CSV products."""

import argparse
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np
import skyllh
from skyllh.analyses.i3.publicdata_ps.time_integrated_ps import create_analysis
from skyllh.core.config import Config
from skyllh.core.random import RandomStateService
from skyllh.core.source_model import PointLikeSource


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Root with events, uptime and irfs")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = args.data.resolve()
    config = Config()
    config.set_ncpu(1)
    config["repository"]["download_from_origin"] = False
    datasets = skyllh.create_datasets("IceTracks-DR2", cfg=config, base_path=str(data.parent),
                                      sub_path_fmt=data.name)
    source = PointLikeSource(ra=np.deg2rad(40.67), dec=np.deg2rad(-0.01), name="NGC 1068")
    analysis = create_analysis(cfg=config, datasets=datasets, source=source,
                               construct_sig_generator=False)
    ts, fit, status = analysis.unblind(RandomStateService(seed=1))
    result = {
        "evidence_type": "public point-source benchmark reproduction",
        "source": "NGC 1068",
        "data_version": "IceTracks-DR2 v3.0, with v2.0 response bin corrections",
        "skyllh_version": version("skyllh"),
        "ts": float(ts), "n_s": float(fit["ns"]), "gamma": float(fit["gamma"]),
        "fit_warnflag": int(status["warnflag"]),
        "reference": {"n_s": 79.55, "gamma": 3.20, "ts": 28.767},
        "seed": 1,
    }
    result["within_tolerance"] = (
        abs(result["n_s"]-79.55) < 1 and abs(result["gamma"]-3.20) < 0.03 and abs(ts-28.767) < 0.2
        and result["fit_warnflag"] == 0
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    if not result["within_tolerance"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
