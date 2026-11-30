"""Convert published HERMES HEALPix intensities and package a pinned LAT source model."""
import argparse
from contextlib import contextmanager
import gzip
from io import BytesIO
from itertools import count
import json
from pathlib import Path
import shutil
import tarfile
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy_healpix import HEALPix


GROUPS = {"hadronic_hi": ("Abs_HI",), "hadronic_h2": ("Abs_H2",),
          "inverse_compton": ("IC_cmb", "IC_isrf"), "bremsstrahlung": ("BremsHI","BremsH2")}
FAMILIES = {"base_min": ("BaseMin", 64), "gamma_optimized_min": ("VariableMin",512)}


def parameter(parent, name, value, minimum=0, maximum=10, free=False):
    ET.SubElement(parent, "parameter", name=name, value=str(value), min=str(minimum),
                  max=str(maximum), scale="1", free=str(int(free)))


def diffuse(name, file, iso=False):
    source = ET.Element("source", name=name, type="DiffuseSource")
    spectrum = ET.SubElement(source, "spectrum", type="FileFunction" if iso else "PowerLaw",
                             apply_edisp="false" if iso else "true")
    if iso:
        spectrum.set("file",str(file))
        parameter(spectrum,"Normalization",1,0.001,30)
        shape = ET.SubElement(source,"spatialModel",type="ConstantValue")
        parameter(shape,"Value",1)
    else:
        parameter(spectrum,"Prefactor",1,0,30)
        parameter(spectrum,"Index",0,-1,1)
        parameter(spectrum,"Scale",1000,100,10000)
        shape = ET.SubElement(source,"spatialModel",type="MapCubeFunction",file=str(file))
        parameter(shape,"Normalization",1,0.001,30)
    return source


def library(sources, destination):
    root = ET.Element("source_library", title=destination.stem)
    root.extend(sources)
    ET.indent(root, space="  ")
    ET.ElementTree(root).write(destination, encoding="UTF-8",xml_declaration=True)


@contextmanager
def hermes_input(cache, family, tag):
    model, nside = FAMILIES[family]
    filename = f"{model}-{tag}_nside{nside}.fits.gz"
    if family == "base_min":
        with ZipFile(cache/"BaseModel_All.zip") as archive:
            with fits.open(BytesIO(gzip.decompress(archive.read(filename)))) as hdus:
                yield hdus
    else:
        # Only decompress the prefix needed through 1.8 TeV.
        with fits.open(cache/filename,memmap=False) as hdus:
            yield hdus


def geometry(pixel):
    nx, ny = int(round(360/pixel)), int(round(180/pixel))
    longitude = ((nx-1)/2-np.arange(nx))*pixel
    latitude = (np.arange(ny)-(ny-1)/2)*pixel
    ll, bb = np.meshgrid(longitude,latitude)
    area = np.deg2rad(pixel)*(np.sin(np.deg2rad(latitude+pixel/2))
                             -np.sin(np.deg2rad(latitude-pixel/2)))
    assert abs(nx*np.sum(area)-4*np.pi)<1e-10
    header = fits.Header({"CTYPE1":"GLON-CAR","CTYPE2":"GLAT-CAR","CUNIT1":"deg","CUNIT2":"deg",
                          "CRPIX1":(nx+1)/2,"CRPIX2":(ny+1)/2,"CRVAL1":0.0,"CRVAL2":0.0,
                          "CDELT1":-pixel,"CDELT2":pixel,"CRVAL3":1000.0,"CDELT3":1.0,
                          "BUNIT":"ph cm-2 s-1 sr-1 MeV-1"})
    return ll,bb,area[:,None],header


def project(hdus, nside, ll, bb, area):
    grid = HEALPix(nside=nside,order="ring")
    lon, lat = (ll % 360)*u.deg, bb*u.deg
    with np.errstate(divide="ignore", invalid="ignore"):
        indices, weights = grid.bilinear_interpolation_weights(lon,lat)
    invalid = ~np.all(np.isfinite(weights),axis=0)
    indices[:,invalid] = grid.lonlat_to_healpix(lon[invalid],lat[invalid])
    weights[:,invalid] = np.array([1,0,0,0])[:,None]
    assert np.max(np.abs(weights.sum(axis=0)-1)) < 1e-10
    maps, energies, flux_error = [], [], []
    for index in count(1):
        try:
            layer=hdus[index]
        except IndexError:
            break
        header=layer.header
        energy = (header["ENERGY"]*u.J).to_value(u.MeV)
        if energy > 2e6:
            break
        assert header["NSIDE"]==nside and header["ORDERING"]=="RING" and header["COORDSYS"]=="G"
        assert header["TUNIT1"]=="GeV^-1 m^-2 s^-1 sr^-1"
        values = np.asarray(layer.data["TFLOAT"],dtype=np.float64)
        assert np.all(np.isfinite(values)) and np.min(values)>=0
        sampled = (values[indices]*weights).sum(axis=0)*1e-7
        reference = values.sum() * (4*np.pi/len(values))*1e-7
        integral = np.sum(sampled*area)
        flux_error.append(float(integral/reference-1) if reference>0 else 0.0)
        maps.append(sampled)
        energies.append(energy)
    return np.array(energies), np.array(maps), flux_error


def write_cube(path,array,energies,header):
    bounds = fits.BinTableHDU.from_columns([fits.Column(name="energy",format="D",unit="MeV",array=energies)],
                                           name="ENERGIES")
    header = header.copy()
    header["CRVAL3"] = energies[0]
    fits.HDUList([fits.PrimaryHDU(array.astype(np.float32),header),bounds]).writeto(path,overwrite=True,checksum=True)


def catalog_sources(catalog, extended, out):
    templates = out/"extended"
    templates.mkdir(exist_ok=True)
    with tarfile.open(extended) as archive:
        for m in archive.getmembers():
            if m.isfile() and "/Templates/" in m.name and m.name.endswith(".fits"):
                with archive.extractfile(m) as original, (templates/Path(m.name).name).open("wb") as target:
                    shutil.copyfileobj(original,target)
    sources = ET.parse(catalog).findall("source")
    def coordinate(source, name):
        if source.get(name) is not None:
            return float(source.get(name))
        prm = source.find(f"spatialModel/parameter[@name='{name}']")
        return float(prm.get("value"))*float(prm.get("scale"))

    coords = SkyCoord(ra=[coordinate(s,"RA") for s in sources]*u.deg,
                      dec=[coordinate(s,"DEC") for s in sources]*u.deg).galactic
    ls = coords.l.wrap_at(180*u.deg).deg
    groups = {"catalog_point": [], "catalog_extended": []}
    metadata = []
    for s,lon,lat in zip(sources,ls,coords.b.deg):
        # Modeling margin includes sources outside the fitted square. For extended sources
        # add a generous 4 times the catalog size to the 8 degree base padding.
        extended_shape = s.get("type")=="DiffuseSource"
        margin=8+4*float(s.get("Extension","0")) if extended_shape else 8
        if abs(lon)>90+margin or abs(lat)>12+margin:
            continue
        shape=s.find("spatialModel")
        if shape.get("file"):
            template = templates/Path(shape.get("file")).name
            if not template.is_file():
                raise FileNotFoundError(template)
            shape.set("file",str(template))
        spec=s.find("spectrum")
        spec.set("apply_edisp","true")
        for p in s.findall(".//parameter"):
            p.set("free","0")
        group="catalog_extended" if extended_shape else "catalog_point"
        groups[group].append(s)
        metadata.append({"name":s.get("name"),"longitude_deg":float(lon), "latitude_deg":float(lat),
                         "group":group,"size_deg":float(s.get("Extension","0")),
                         "test_statistic":float(s.get("TS_value","0"))})
    return groups,metadata


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for label in ("cache", "out", "isotropic"):
        parser.add_argument(f"--{label}",required=True,type=lambda p:Path(p).resolve())
    parser.add_argument("--families", nargs="+",choices=FAMILIES,default=list(FAMILIES))
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    ll,bb,area,header=geometry(0.5)
    groups, rows=catalog_sources(args.cache/"fermi"/"gll_psc_v32.xml",
                                  args.cache/"fermi"/"LAT_extended_sources_14years.tgz",args.out)
    (args.out/"catalog_roi.json").write_text(json.dumps(rows,indent=2)+"\n")
    may_include = set()
    for group,sources in groups.items():
        library(sources,args.out/f"{group}.xml")
        may_include.update(s.get("name") for s in sources)
    iso=diffuse("isotropic",args.isotropic,iso=True)
    library([iso],args.out/"isotropic.xml")
    # A prescribed broad bipolar foreground basis. Geometry and spectrum are placeholders
    # for an envelope test, with no empirical Fermi-bubble flux assigned.
    envelope = np.clip(1-((ll/24)**2+((np.abs(bb)-26)/27)**2),0,None)**0.5
    e = np.geomspace(700,2e6,32)
    bubbles = args.out/"bipolar_basis.fits"
    write_cube(bubbles,1e-10*(e[:,None,None]/3000)**-2.05*envelope,e,header)
    bipolar = diffuse("bipolar_basis",bubbles)
    library([bipolar],args.out/"bipolar_basis.xml")

    for family in args.families:
        components=[]
        diagnostics={}
        for label,tags in GROUPS.items():
            model_sum = None
            for tag in tags:
                with hermes_input(args.cache/"hermes",family,tag) as h:
                    energy,cube,error=project(h,FAMILIES[family][1],ll,bb,area)
                if model_sum is None:
                    expected=energy
                    model_sum=cube
                else:
                    if not np.allclose(energy,expected,rtol=1e-7): raise ValueError(tag)
                    model_sum+=cube
                diagnostics[tag]={"max_abs_relative_all_sky_integral_error":max(np.abs(error))}
                print(f"{family} {tag} reprojected {len(energy)} planes",flush=True)
            path=args.out/f"{family}_{label}.fits"
            write_cube(path,model_sum,expected,header)
            new=diffuse(label,path)
            components.append(new)
            library([new],args.out/f"{family}_{label}.xml")
        library(components,args.out/f"{family}_physical.xml")
        library([*components,iso,bipolar,*groups["catalog_point"],*groups["catalog_extended"]],
                args.out/f"{family}_all.xml")
        (args.out/f"{family}_projection.json").write_text(json.dumps(diagnostics,indent=2)+"\n")


if __name__=="__main__":
    main()
