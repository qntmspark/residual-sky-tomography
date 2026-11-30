"""Check Cycle 2 science products and write a portable derived-output ledger."""
import argparse
import hashlib
import json
from pathlib import Path

from astropy.io import fits
import numpy as np


PERIODS={"lat04":16613,"lat52":199940,"lat104":390096,
         "lat104_original":390096,"lat104_xco":390096}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def check_atlas(path, photons):
    with fits.open(path,checksum=True) as h:
        h.verify("exception")
        n=h[0].data
        mean=h["PREDICTION"].data
        fitted_components=h["PARAMETERS"].data["COMPONENT"]
        expected=sum(h[name].data.astype(float) for name in fitted_components)
        if n.shape!=(16,24,180) or n.sum()!=photons or np.any(mean<=0):
            raise ValueError(f"Unexpected LAT events or detector grid in {path}")
        np.testing.assert_allclose(mean,expected,rtol=2e-6,atol=2e-6,err_msg=str(path))
        residual=h["SIGNED_COUNT"].data
        np.testing.assert_allclose(residual,n-mean,rtol=3e-5,atol=.002,err_msg=str(path))
        if not (residual.min()<0<residual.max()):
            raise ValueError(f"Missing signed residuals in {path}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."))
    args=parser.parse_args()
    root=args.root.resolve()
    results=root/"results/cycle2"
    check={"atlas_files":0,"emission_runs":0,"emission_cubes":0}
    for dirname,expected in PERIODS.items():
        period=results/dirname
        observed=json.loads((period/"lat_fit.json").read_text())
        assert sum(observed["observation"]["counts_by_energy"])==expected
        for family in observed["models"]:
            check_atlas(period/f"{family}_residual.fits",expected)
            check["atlas_files"]+=1
    for model in sorted((results/"physical").rglob("emission_summary.json")):
        recipe=json.loads(model.read_text())
        check["emission_runs"]+=1
        for product in recipe["channels"].values():
            path=model.parent/product["file"]
            if digest(path)!=product["sha256"]:
                raise ValueError(f"Emission FITS hash mismatch in {path}")
            with fits.open(path,checksum=True) as h:
                h.verify("exception")
                if len(h)!=1+len(recipe["energy_GeV"]):
                    raise ValueError(f"Missing energy layer in {path}")
                for row in h[1:]:
                    header=row.header
                    if (header["NSIDE"]!=recipe["nside"] or header["COORDSYS"]!="G" or
                        header["ORDERING"]!="RING" or header["TUNIT1"]!="GeV^-1 m^-2 s^-1 sr^-1"):
                        raise ValueError(f"Unexpected coordinates or units in {path}")
            check["emission_cubes"]+=1
    manuscript=root/"manuscript/cycle2.pdf"
    if not manuscript.is_file():
        raise FileNotFoundError(manuscript)
    files=sorted([*(x for x in results.rglob("*") if x.is_file()),manuscript])
    ledger=[{"file":p.relative_to(root).as_posix(),"bytes":p.stat().st_size,"sha256":digest(p)}
            for p in files]
    out=root/"data/manifests/cycle2-derived-products.json"
    out.write_text(json.dumps({"verification":check,"products":ledger},indent=2)+"\n")
    print({**check,"checksummed_products":len(ledger)})


if __name__=="__main__":
    main()
