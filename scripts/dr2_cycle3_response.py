"""Cache two independent numerical integrations of the public IceTracks response."""
import argparse
import hashlib
import json
from pathlib import Path

from astropy_healpix import HEALPix
import numpy as np

from dr2_reconstructed import DETECTORS,forward,read_hermes,sample_events


def hash_file(file):
    with file.open("rb") as record:
        return hashlib.file_digest(record,"sha256").hexdigest()


def run(args):
    # Unused Cycle 2 comparison columns remain flat and do not contribute
    # to the saved kernels. The physical columns share the same proposals.
    grid=HEALPix(nside=1,order="ring",frame="icrs")
    ones=np.ones(grid.npix)
    physical={name:read_hermes((Path(hi),Path(h2))) for name,hi,h2 in args.hermes}
    root=args.cache/"dr2"
    seasons=sample_events(root)
    observed=np.stack([row[3] for row in seasons])
    result={"draws_per_detector":args.draws,"seed":args.seed,"models":{},
            "true_energy_range_GeV":[10000,100000],"configuration":{}}
    reco,true={},{}
    for index,name in enumerate(DETECTORS):
        true[name],reco[name],audit=forward(root,name,(grid,ones,ones,{},physical),args.draws,args.seed+index)
        result["configuration"][name]=audit
        print(name,audit["unsupported_draws"],flush=True)
    normalization=2*np.pi*1e4**2.6*1e-4
    arrays={"observed":observed,"season_names":np.array([r[0] for r in seasons]),
            "season_livetime_seconds":np.array([r[2] for r in seasons])}
    for name,hi,h2 in args.hermes:
        for label,bank in (("true_direction",true),("reconstructed",reco)):
            expected=np.stack([bank[d][name]*t*normalization for _,d,t,_ in seasons])
            arrays[f"{name}_{label}"]=expected
        tracks=arrays[f"{name}_reconstructed"]
        ideal=arrays[f"{name}_true_direction"]
        np.testing.assert_allclose(tracks.sum(),ideal.sum(),rtol=2e-12)
        result["models"][name]={"emission_fits_sha256":[hash_file(Path(x)) for x in (hi,h2)],
            "event_count_for_earth_track_flux_equal_to_table_flux":float(tracks.sum()),
            "event_count_if_table_all_flavor_and_earth_track_fraction_one_third":float(tracks.sum()/3)}
    result["absolute_response_convention"]=(
        "Integrate the numerical table intensity per GeV per m² sr s. Convert public effective area "
        "from cm² to m² and sum elapsed good-time seconds. The event counts specify two conditional "
        "flavor conventions and carry no assumption that the table is already a muon track flux."
    )
    args.out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(args.out/"track_response.npz",**arrays)
    (args.out/"track_response.json").write_text(json.dumps(result,indent=2)+"\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--draws",type=int,required=True)
    p.add_argument("--seed",type=int,required=True)
    p.add_argument("--hermes",nargs=3,action="append",required=True,metavar=("NAME","HI_FITS","H2_FITS"))
    a=p.parse_args()
    if len({r[0] for r in a.hermes})!=len(a.hermes):
        p.error("Expected unique physical model names")
    run(a)


if __name__=="__main__":
    main()
