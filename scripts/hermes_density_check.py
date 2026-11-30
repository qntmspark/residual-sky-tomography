"""Check the HERMES DRAGON2 interpolation against physical FITS grid coordinates."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
from astropy import units as u
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.constants import c
import pyhermes as hermes


def check(path):
    with fits.open(path) as hdus:
        header=hdus[0].header
        layers=[np.asarray(h.data,dtype=float) for h in hdus[1:]
                if h.header.get("Z_")==1 and h.header.get("A")==1]
        image=np.sum(layers,axis=0)
        rr=np.linspace(header["RMIN"],header["RMAX"],header["DIMR"])
        zz=np.linspace(header["ZMIN"],header["ZMAX"],header["DIMZ"])
        ee=header["EKMIN"]*header["EKIN_FAC"]**np.arange(header["DIME"])
    unit=hermes.units
    source=hermes.cosmicrays.Dragon2D(str(path),[hermes.Proton])
    energy=source.getEnergyAxis()
    np.testing.assert_allclose([float(q) for q in energy],
                               ee*float(unit.GeV),rtol=2e-12)
    p_r=[0.0,rr[1],1.7,4.4,8.3,rr[-2]]
    p_z=[0.0,.12,.75]
    indices=[int(np.argmin(np.abs(np.log(ee/t)))) for t in (3,10,100,10000)]
    kev=(1*u.GeV).to_value(u.J)
    points=[(z,r) for z in p_z for r in p_r]
    observation=[]
    for i in indices:
        interp=RegularGridInterpolator((zz,rr),image[:,:,i],bounds_error=True)
        expected=interp(points)
        for (z,r),value in zip(points,expected):
            x=hermes.Vector3QLength(r*unit.kpc,0*unit.kpc,z*unit.kpc)
            physical_density=source.getDensityPerEnergy(energy[i],x)
            reconstructed_flux=float(physical_density)*c*kev/(4*np.pi)
            rel=(reconstructed_flux-value)/value if value>0 else None
            observation.append({"r_kpc":r,"z_kpc":z,"kinetic_energy_GeV_per_nucleon":float(ee[i]),
                             "fits_flux":float(value),"hermes_density_reconverted_to_flux":reconstructed_flux,
                             "fractional_difference":float(rel) if rel is not None else None})
    err=np.array([abs(row["fractional_difference"]) for row in observation if row["fractional_difference"] is not None])
    return {"path_basename":path.name,"flux_units":"GeV^-1 m^-2 s^-1 sr^-1",
            "density_conversion":"J_n = c (GeV in joules) n_J/(4 pi), where J_n is per GeV",
            "max_relative_error":float(err.max()),"median_relative_error":float(np.median(err)),
            "meets_tolerance":bool(err.max()<2e-6),"required_relative_tolerance":2e-6,
            "comparison":observation}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--density",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--require-tolerance",action="store_true")
    a=p.parse_args()
    result=check(a.density)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print({k:v for k,v in result.items() if k!="comparison"},flush=True)
    if a.require_tolerance and not result["meets_tolerance"]:
        raise SystemExit("HERMES reader disagrees with the independent FITS-grid interpolation")


if __name__=="__main__":
    main()
