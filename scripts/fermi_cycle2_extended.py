"""Aggregate official 4FGL extended morphologies before LAT spatial response folding."""
import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

from fermi_cycle2_models import diffuse, geometry, library, write_cube


def params(model):
    return {p.get("name"):float(p.get("value"))*float(p.get("scale")) for p in model.findall("parameter")}


def evaluate(model,energy):
    p=params(model)
    kind=model.get("type")
    if kind=="PowerLaw":
        return p["Prefactor"]*(energy/p["Scale"])**p["Index"]
    if kind=="LogParabola":
        t=np.log(energy/p["Eb"])
        return p["norm"]*np.exp(-p["alpha"]*t-p["beta"]*t**2)
    if kind=="PLSuperExpCutoff4":
        b,d=p["Index2"],p["ExpfactorS"]
        t=np.log(energy/p["Scale"])
        if abs(b)<1e-8:
            curvature=-d*t**2/2
        else:
            x=b*t
            curvature=d/(b*b)*(x-np.expm1(x))
        return p["Prefactor"]*np.exp(p["IndexS"]*t+curvature)
    raise ValueError(f"Unrecognised catalog spectrum {kind}")


def trial_morphology(source,sky):
    shape=source.find("spatialModel")
    p=params(shape)
    kind=shape.get("type")
    if kind=="SpatialMap":
        with fits.open(shape.get("file")) as image:
            native=image[0]
            px,py=WCS(native.header,naxis=2).world_to_pixel(sky)
            good=np.isfinite(px)&np.isfinite(py)
            raster=np.zeros(len(px))
            output=np.asarray(native.data,dtype=float).squeeze()
            raster[good]=map_coordinates(output,[py[good],px[good]],order=1,mode="constant",cval=0)
            return np.maximum(raster,0)
    center=SkyCoord(p["RA"]*u.deg,p["DEC"]*u.deg,frame="icrs")
    theta=sky.separation(center).deg
    if kind=="RadialDisk":
        return (theta<=p["Radius"]).astype(float)
    if kind=="RadialGaussian":
        return np.exp(-.5*(theta/p["Sigma"])**2)
    raise ValueError(kind)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models",type=Path,required=True)
    parser.add_argument("--pixel",type=float,default=.5)
    args=parser.parse_args()
    models=args.models.resolve()
    ll,bb,area,head=geometry(args.pixel)
    en=np.geomspace(800,1600000,52)
    total=np.zeros((len(en),ll.size))
    sources=ET.parse(models/"catalog_extended.xml").findall("source")
    report=[]
    for source in sources:
        center=SkyCoord(float(source.get("RA"))*u.deg,float(source.get("DEC"))*u.deg).galactic
        shift=np.abs(((ll-center.l.deg+180)%360)-180)
        radius=max(6,6*float(source.get("Extension","0")))
        mask=(shift<=np.minimum(radius/max(np.cos(center.b.rad),.1),180.))&(np.abs(bb-center.b.deg)<=radius)
        region,lat=ll[mask],bb[mask]
        region_area=np.broadcast_to(area,ll.shape)[mask]
        m=np.zeros(len(region))
        # Subpixel integration preserves narrow sources on the 0.5 degree model grid.
        samples=(np.arange(6)+.5)/6-.5
        for x in samples:
            for y in samples:
                sky=SkyCoord(l=((region+x*args.pixel)%360)*u.deg,
                             b=np.clip(lat+y*args.pixel,-90,90)*u.deg,frame="galactic")
                m+=trial_morphology(source,sky)
        integral=region_area@m
        if integral<=0 or not np.isfinite(integral):
            raise ValueError(f"No support for {source.get('name')}")
        m/=integral
        spectrum=evaluate(source.find("spectrum"),en)
        if not np.all(np.isfinite(spectrum)) or min(spectrum)<0:
            raise ValueError(source.get("name"))
        total[:,mask.ravel()]+=spectrum[:,None]*m
        report.append({"name":source.get("name"),"spatial":source.find("spatialModel").get("type"),
                       "spectrum":source.find("spectrum").get("type"),"intensity_integral":float(m@region_area),
                       "flux_density_at_3GeV":float(evaluate(source.find("spectrum"),np.array([3000]))[0])})
    path=models/"catalog_extended_aggregate.fits"
    write_cube(path,np.maximum(total.reshape((len(en),*ll.shape)),1e-30),en,head)
    library([diffuse("catalog_extended_aggregate",path)],models/"catalog_extended_aggregate.xml")
    (models/"catalog_extended_aggregate.json").write_text(json.dumps(report,indent=2)+"\n")
    print(f"Integrated {len(sources)} catalog extended morphologies and spectra",flush=True)


if __name__=="__main__":
    main()
