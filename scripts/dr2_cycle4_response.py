"""Integrate flavor-resolved track predictions in independent true-energy strata."""

import argparse
import json
from pathlib import Path

from astropy_healpix import HEALPix
import numpy as np

import dr2_reconstructed as tracks
from dr2_cycle3_response import hash_file


STRATA=((3.,4.),(4.,5.),(5.,6.))


def run(a):
    data=a.cache/"dr2"
    identity=HEALPix(nside=1,order="ring",frame="icrs")
    ones=np.ones(identity.npix)
    physical={}
    receipts={}
    for model,hi,h2 in a.hermes:
        for gas,path in (("hi",hi),("h2",h2)):
            hp,energy,spectrum=tracks.read_hermes((Path(path),Path(path)))
            physical[f"{model}_{gas}"]=(hp,energy,spectrum/2.)
            receipts[f"{model}_{gas}"]=hash_file(Path(path))
    seasons=tracks.sample_events(data)
    if not seasons:
        raise FileNotFoundError(data/"events")
    metadata={"inputs":receipts,"strata_log10_true_GeV":STRATA,
              "draws_per_stratum_and_detector_class":a.draws,"seed":a.seed,"integrations":{},
              "effective_area_convention":"Use the single public track effective area with Earth muon neutrino plus "
                 "antineutrino intensity. Detector response does not expose separate charge contributions."}
    arrays={"observed":np.stack([r[3] for r in seasons])}
    normalization=2*np.pi*1e4**2.6*1e-4
    expected={key:[] for key in physical}
    for index,energy_bounds in enumerate(STRATA):
        tracks.RANGE=energy_bounds
        output={}
        portable={}
        for j,detector in enumerate(tracks.DETECTORS):
            _,reconstructed,audit=tracks.forward(data,detector,(identity,ones,ones,{},physical),
                                                a.draws,a.seed+10*index+j)
            portable[detector]=audit
            output[detector]=reconstructed
            print(energy_bounds,detector,audit["unsupported_draws"],flush=True)
        for name in expected:
            expected[name].append(np.stack([output[cls][name]*t*normalization for _,cls,t,_ in seasons]))
        metadata["integrations"][str(index)]=portable
    metadata["expected_unit_amplitude_track_counts_by_stratum"]={}
    for key,bins in expected.items():
        arrays[key]=np.stack(bins)
        metadata["expected_unit_amplitude_track_counts_by_stratum"][key]=[float(v.sum()) for v in bins]
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"flavored_response.json").write_text(json.dumps(metadata,indent=2)+"\n")
    np.savez_compressed(a.out/"flavored_response.npz",**arrays)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--hermes",nargs=3,action="append",required=True)
    p.add_argument("--draws",type=int,default=250000)
    p.add_argument("--seed",type=int,required=True)
    run(p.parse_args())
