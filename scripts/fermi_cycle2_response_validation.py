"""Check a fully specified V3 diffuse response and count likelihood independently."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from scipy.integrate import simpson

from residual_sky.identifiability import fit_components, poisson_nll


ACCEPTANCE={"total_fractional_count_error":.012,
            "max_band_fractional_count_error":.022,
            "median_pixel_fractional_error":.025,
            "amplitude_relative_error":5e-6,
            "delta_nll_relative_error":1e-8}


def benchmark(observation, iso_model, spectrum):
    with fits.open(observation/"counts.fits") as h:
        counts=h[0].data.astype(int)
        grid=WCS(h[0].header,naxis=2)
        y,x=np.indices(counts.shape[-2:])
        pos=grid.pixel_to_world(x,y)
        bounds=h["EBOUNDS"].data
        ev_unit=u.Unit(h["EBOUNDS"].columns["E_MIN"].unit)
        e=(np.r_[bounds["E_MIN"],bounds["E_MAX"][-1]]*ev_unit).to_value(u.MeV)
    with fits.open(observation/"exposure.fits") as h:
        u0,v0=WCS(h[0].header,naxis=2).world_to_pixel(pos)
        exposure=h[0].data[:,np.rint(v0).astype(int),np.rint(u0).astype(int)].astype(float)
        value=h["ENERGIES"]
        energy=(value.data.field(0)*u.Unit(value.columns[0].unit or "MeV")).to_value(u.MeV)
    spec=np.loadtxt(spectrum)
    lat=pos.b.rad
    pixel_width=np.deg2rad(abs(grid.wcs.cdelt[0]))
    solid=pixel_width*(np.sin(lat+pixel_width/2)-np.sin(lat-pixel_width/2))
    independent=[]
    for a,b in zip(e[:-1],e[1:]):
        ev=np.geomspace(a,b,85)
        loc=np.searchsorted(energy,ev).clip(1,len(energy)-1)
        w=((np.log(ev)-np.log(energy[loc-1]))/(np.log(energy[loc])-np.log(energy[loc-1])))[:,None,None]
        log_area=(1-w)*np.log(exposure[loc-1])+w*np.log(exposure[loc])
        flux=np.exp(np.interp(np.log(ev),np.log(spec[:,0]),np.log(spec[:,1])))
        independent.append(solid*simpson(np.exp(log_area)*flux[:,None,None],x=ev,axis=0))
    expected=np.stack(independent)
    with fits.open(iso_model) as h:
        official=h[0].data.astype(float)
    assert official.shape==expected.shape
    lam=float(counts.sum()/official.sum())
    fit=fit_components(counts.ravel(),official.reshape(-1,1))
    diff=(expected-official)/official
    band=np.abs((expected-official).sum(axis=(1,2))/official.sum(axis=(1,2)))
    t=1.12
    numeric=poisson_nll(counts,t*lam*official)-poisson_nll(counts,lam*official)
    exact=int(counts.sum())*(t-1-np.log(t))
    values={"total_fractional_count_error":abs(expected.sum()/official.sum()-1),
            "max_band_fractional_count_error":float(max(band)),
            "median_pixel_fractional_error":float(np.median(np.abs(diff))),
            "amplitude_relative_error":abs(fit.scale[0]/lam-1),
            "delta_nll_relative_error":abs(numeric/exact-1)}
    return {"evidence_type":"independent response and known-amplitude likelihood validation",
            "configuration":"P8R3_SOURCE_V3 FRONT+BACK; tabulated matching isotropic spectrum; edisp disabled only for the isotropic component",
            "independent_method":"Exposure times differential intensity times exact CAR pixel solid angle, integrated with numerical quadrature",
            "fermitools_total":float(official.sum()),"independent_total":float(expected.sum()),
            "fractional_error_by_energy":band.tolist(),"measures":values,"acceptance_criteria":ACCEPTANCE,
            "passes":{k:bool(v<=ACCEPTANCE[k]) for k,v in values.items()},
            "qualification":"This replacement validates numerical response and likelihood contractions for a controlled isotropic component. It does not recreate the historical blazar spectral fit, or independently validate a structured template PSF."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("observation","model","spectrum","out"):
        p.add_argument(f"--{k}",required=True,type=Path)
    a=p.parse_args()
    result=benchmark(a.observation,a.model,a.spectrum)
    with a.spectrum.open("rb") as h:
        result["isotropic_spectrum_sha256"]=hashlib.file_digest(h,"sha256").hexdigest()
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
