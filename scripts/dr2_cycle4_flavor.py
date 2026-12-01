"""Build a flavor-resolved AAfrag Earth-muon table for the pinned HERMES reader."""

import argparse
import gzip
import hashlib
from io import TextIOWrapper
import json
from pathlib import Path

import aafragpy
import numpy as np
from scipy.interpolate import RegularGridInterpolator


PROJECTILES=(("p-p",1),("p-He",1),("He-p",4),("He-He",4))
SPECIES=("nu_e","anu_e","nu_mu","anu_mu")
SETTINGS={"sin2_theta12":0.307,"sin2_theta23":0.561,"sin2_theta13":0.02195,"delta_cp_deg":177.}
SOURCE="https://arxiv.org/abs/2410.05380"


def mix(theta12,theta23,theta13,phase):
    s12,s23,s13=np.sqrt([theta12,theta23,theta13])
    c12,c23,c13=np.sqrt(1-np.array([theta12,theta23,theta13]))
    cp=np.exp(1j*np.deg2rad(phase))
    coefficients=np.array([[c12*c13,s12*c13,s13/cp],
        [-s12*c23-c12*s23*s13*cp,c12*c23-s12*s23*s13*cp,s23*c13],
        [s12*s23-c12*c23*s13*cp,-c12*s23-s12*c23*s13*cp,c23*c13]])
    np.testing.assert_allclose(coefficients@coefficients.conj().T,np.eye(3),atol=2e-14)
    probability=np.abs(coefficients)**2
    average=probability@probability.T
    np.testing.assert_allclose(average.sum(axis=1),1.,atol=1e-14)
    return average


def fetch_grid(p,secondary,total):
    values,_,energy=aafragpy.get_cross_section(p[0],p[1],total,secondary)
    np.testing.assert_allclose(energy,secondary,rtol=1e-9)
    return values


def tabulate(a):
    legacy=a.runtime/"Interactions/AAfrag2021Neutrino.txt.gz"
    x=np.loadtxt(legacy).reshape(1024,768,6)
    axis=(np.log10(x[:,0,0]),np.log10(x[0,:,1]))
    p=mix(*SETTINGS.values())
    target=a.out/"Interactions"
    target.mkdir(parents=True,exist_ok=True)
    for item in a.runtime.iterdir():
        if item.is_file() or item.name=="Interactions":
            continue
        link=a.out/item.name
        if not link.exists():
            link.symlink_to(item.resolve(),target_is_directory=True)
    for item in (a.runtime/"Interactions").iterdir():
        link=target/item.name
        if item.name!=legacy.name and not link.exists():
            link.symlink_to(item.resolve())

    log_t=np.linspace(np.log10(5.),8,257)
    log_energy=np.linspace(-5,8,521)
    approx=[]
    verify={}
    kinetic=10**log_t
    shape=x.shape[:2]
    requested=np.stack([np.broadcast_to(axis[0][:,None],shape),
                         np.log10(x[...,0]*x[...,1])],axis=-1)
    for index,(projectile,mass) in enumerate(PROJECTILES):
        full=np.zeros((*shape,4))
        for channel,flavor in enumerate(SPECIES):
            grid=fetch_grid((flavor,projectile),10**log_energy,mass*(kinetic+.938272))
            q=RegularGridInterpolator((log_t,log_energy),np.log(np.maximum(grid,1e-70)),bounds_error=False,
                                       fill_value=np.log(1e-70))
            full[...,channel]=np.exp(q(requested))
        first=full[...,:2].sum(axis=-1)
        second=full[...,2:].sum(axis=-1)
        expected=first+second
        at_earth=p[0,1]*first+p[1,1]*second
        antineutrino=p[0,1]*full[...,1]+p[1,1]*full[...,3]
        # Cross-check the legacy convention where the new and old interpolation
        # both have support and injection contributes to our high-energy response.
        test=(x[...,0]>=100)&(x[...,0]<=1e6)&(x[...,1]>=.003)&(x[...,1]<=.3)&(expected>1e-35)
        previous=x[...,index+2][test]
        safe=test&(at_earth>0)
        verify[projectile]={"legacy_to_flavor_sum_p10_p50_p90":
                            np.quantile(previous/expected[test],[.1,.5,.9]).tolist(),
                            "earth_muon_fraction_p10_p50_p90":
                            np.quantile(at_earth[safe]/expected[safe],[.1,.5,.9]).tolist(),
                            "earth_muon_antineutrino_fraction_p10_p50_p90":
                            np.quantile(antineutrino[safe]/at_earth[safe],[.1,.5,.9]).tolist()}
        approx.append(np.where(at_earth>1e-65,at_earth,0.))
        print(projectile,verify[projectile],flush=True)
    output=np.column_stack([x[...,0].ravel(),x[...,1].ravel(),*[m.ravel() for m in approx]])
    converted=target/legacy.name
    with converted.open("wb") as raw:
        with TextIOWrapper(gzip.GzipFile(filename="",fileobj=raw,mode="wb",compresslevel=4,mtime=0),
                           encoding="ascii",newline="\n") as sink:
            np.savetxt(sink,output,fmt="%.8e",header=(
                "T_primary [GeV/n] x dSigma/dE(muon neutrino plus antineutrino) "
                "pp pHe Hep HeHe [mb/GeV]"))
    with legacy.open("rb") as data:
        signature=hashlib.file_digest(data,"sha256").hexdigest()
    with converted.open("rb") as data:
        result_hash=hashlib.file_digest(data,"sha256").hexdigest()
    with gzip.open(converted,"rb") as data:
        content_hash=hashlib.file_digest(data,"sha256").hexdigest()
    record={"mixing_reference":SOURCE,"oscillation_parameters":SETTINGS,"averaged_probabilities":p.tolist(),
            "source_cross_sections":"aafragpy==2.0.3 with explicit electron and muon flavors and both charges",
            "source_shape":list(x.shape),"legacy_sha256":signature,"generated_sha256":result_hash,
            "generated_payload_sha256":content_hash,
            "diagnostics":verify,
            "scope":"Controlled comparison of the legacy convention to the sum of four resolved flavors "
                    "and charges. Oscillations use the averaged vacuum law. The generated file combines "
                    "muon neutrinos and antineutrinos, with no separation in the public track area."}
    a.record.parent.mkdir(exist_ok=True,parents=True)
    a.record.write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("runtime","out","record"):
        p.add_argument("--"+key,type=Path,required=True)
    tabulate(p.parse_args())
