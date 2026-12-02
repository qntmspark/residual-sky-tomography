"""Render a common HERMES hadronic foreground bank with fine Galactic-plane sampling."""

import argparse
import fcntl
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
from astropy import units as u
from astropy_healpix import HEALPix
import numpy as np
import pyhermes as h

from fermi_cycle2_models import diffuse, geometry, library, write_cube
from hermes_transport_maps import PUBLISHED_XCO, integrators, sig


ENERGIES = (1., 1.77827941, 3.1622776602, 5.6234132519, 10., 17.7827941004,
            31.6227766017, 56.234132519, 100., 177.827941004, 316.227766017,
            562.34132519, 1000.)
CHANNELS = ("hadronic_h2", "hadronic_hi")
PATCHED_SOURCE = "6ef9144308d189bf76c44ea5bf98e4f62be06c16"


def native_case(cache, label):
    old, previous = cache/"cycle2", cache/"cycle3"
    source, family = label.split("_")
    if source == "released":
        stem = "BASE" if family == "base" else "RADIAL"
        return old/"propagation_inputs"/f"density_{stem}.fits.gz"
    if source == "original":
        return old/"dragon_runs"/f"trial_{family}"/"output/model.fits.gz"
    if source == "calibrated":
        name = "conventional" if family == "base" else "radial"
        return previous/"propagation_refined"/name/"output/model.fits.gz"
    raise ValueError(label)


def render(path, nside, energy, integrator, latitude):
    if not path.exists():
        sky = h.GammaSkymap(nside, energy*h.units.GeV)
        if latitude:
            sky.setMask(h.RectangularWindow([-latitude*h.units.deg, latitude*h.units.deg],
                                             [0*h.units.deg, 0*h.units.deg]))
        sky.setIntegrator(integrator)
        sky.compute()
        with TemporaryDirectory(dir=path.parent) as temp:
            stage = Path(temp)/"native.fits"
            sky.save(h.outputs.HEALPixFormat(str(stage)))
            stage.replace(path)
    with fits.open(path) as doc:
        record = doc[1]
        assert (record.header["NSIDE"], record.header["COORDSYS"], record.header["ORDERING"]) == (
            nside, "G", "RING")
        assert np.isclose((record.header["ENERGY"]*u.J).to_value(u.GeV), energy, rtol=1e-7)
        return record.data.field(0).copy()


def pixel_weights(regions, samples, ll, bb, pixel):
    """Grid-index quadrature for the disjoint latitude bands."""
    south = np.sin(np.deg2rad(bb[:,0]-.5*pixel))
    north = np.sin(np.deg2rad(bb[:,0]+.5*pixel))
    offsets = (np.arange(samples)+.5)/samples
    longitude = [((ll[0]+(i-.5)*pixel)%360)[None,:]*u.deg for i in offsets]
    latitude = [np.arcsin(south+i*(north-south))[:,None]*u.rad for i in offsets]
    inventory = {}
    for label,nside,minimum,maximum in regions:
        grid=HEALPix(nside,order="ring")
        rows=np.flatnonzero((np.abs(bb[:,0])>=minimum)&(np.abs(bb[:,0])<maximum))
        indexes=[grid.lonlat_to_healpix(lon,lat[rows]).astype(np.int32)
                 for lat in latitude for lon in longitude]
        inventory[label]=(rows,indexes)
    if sum(len(row) for row,_ in inventory.values())!=bb.shape[0]:
        raise ValueError("Adaptive latitude bands do not tile the projection")
    return inventory


def compose(area, mapping, intensities, shape):
    projected = np.empty(shape)
    for label,(latitude,indexes) in mapping.items():
        values=intensities[label]
        out = np.zeros((len(latitude), shape[1]))
        for index in indexes:
            sample = values[index]
            if np.any(~np.isfinite(sample) | (sample<0)):
                raise ValueError("Projected ray outside simulated support")
            out += sample
        projected[latitude] = out*(1e-7/len(indexes))
    return projected, float(np.sum(projected*area))


def run(a, out):
    density = native_case(a.cache, a.case)
    metadata = {"case":a.case, "density_sha256":sig(density), "molecular_nside_in_plane":a.nside,
                "atomic_nside_in_plane":a.nside//4,
                "nside_outside_plane":64, "native_latitude_limit_deg":a.latitude,
                "energy_GeV":ENERGIES, "car_deg":.25, "car_subpixels_per_axis":a.quadrature,
                "los_steps":360, "cache":[48,48,24], "cross_section":"AAfrag",
                "observer_kpc":8.3, "co_ring_profile":PUBLISHED_XCO,
                "hermes_base_commit":PATCHED_SOURCE, "hermes_version":h.__version__}
    if a.co_profile == "runtime_default":
        metadata["co_ring_profile"] = [1.] * len(PUBLISHED_XCO)
    if a.nside==1024:
        metadata["molecular_maximum_fine_latitude_deg"]=8.0
        metadata["atomic_maximum_fine_latitude_deg"]=10.0
        metadata["intermediate_latitude_boundary_deg"]=a.latitude-1
    provenance = out/"provenance.json"
    if provenance.exists() and json.loads(provenance.read_text()) != json.loads(json.dumps(metadata)):
        raise ValueError(f"Stale radiation cache: {out}")
    provenance.write_text(json.dumps(metadata, indent=2)+"\n")
    ll,bb,area,header = geometry(.25)
    base = a.out / f"{a.case}_coarse"
    base.mkdir(exist_ok=True)
    required=[x for x in a.channels if not (out/f"{x}_emission.json").is_file()]
    if not required:
        return
    for tag, intg in integrators(density, required, False, "aafrag", [48,48,24], 360, 8.3,
                                 a.co_profile, ["proton","helium"]):
        nside = a.nside//4 if tag=="hadronic_hi" else a.nside
        limit=a.latitude-1
        finest=limit if a.nside==512 else 10. if tag=="hadronic_hi" else 8.
        regions=[("high",nside,0.,finest),("allsky",64,limit,91.)]
        if a.nside==1024:
            regions.append(("shoulder",nside//2,finest,limit))
        weights = pixel_weights(regions, a.quadrature, ll, bb, .25)
        name = f"{tag.removeprefix('hadronic_')}_{a.case}_{a.nside}"
        car = out/f"{name}.fits"
        xml = out/f"{name}.xml"
        cube, sums, native = [], [], []
        for i, energy in enumerate(ENERGIES):
            hi = out/f"{tag}_{i:02d}.fits"
            lower = base/f"{tag}_{i:02d}.fits"
            low = render(lower,64,energy,intg,0)
            high = render(hi,nside,energy,intg,finest+1)
            native_rows={"energy_GeV":energy,"finest_sha256":sig(hi),"outside_sha256":sig(lower)}
            layers={"high":high,"allsky":low}
            if a.nside==1024:
                intermediate=a.out/f"{a.case}_512"/f"{tag}_{i:02d}.fits"
                if not intermediate.is_file():
                    raise FileNotFoundError(f"Intermediate plane required: {intermediate}")
                layers["shoulder"]=render(intermediate,nside//2,energy,intg,a.latitude)
                native_rows["intermediate_sha256"]=sig(intermediate)
            image,total=compose(area,weights,layers,ll.shape)
            cube.append(image.astype(np.float32))
            sums.append(total)
            native.append(native_rows)
            print(name,energy,total,flush=True)
        write_cube(car,np.array(cube),np.array(ENERGIES)*1000,header)
        library([diffuse(name,car.resolve())],xml)
        product = {"car_file":car.name,"car_sha256":sig(car),"native":native,
                     "actual_high_resolution_nside":nside,
                     "integrated_differential_flux_cm2_s_MeV":sums}
        audit=out/f"{tag}_emission.json"
        audit.write_text(json.dumps({**metadata,"output":product},indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--case",choices=[f"{s}_{f}" for s in ("released","original","calibrated")
                                         for f in ("base","radial")],required=True)
    parser.add_argument("--nside",type=int,choices=[512,1024],required=True)
    parser.add_argument("--latitude",type=float,default=26.)
    parser.add_argument("--quadrature",type=int,default=8)
    parser.add_argument("--channels",choices=CHANNELS,nargs="+",default=CHANNELS)
    parser.add_argument("--co-profile", choices=("published_2023", "runtime_default"),
                        default="published_2023")
    args=parser.parse_args()
    out=args.out/f"{args.case}_{args.nside}"
    out.mkdir(parents=True,exist_ok=True)
    with (out/".writer-lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        run(args,out)
