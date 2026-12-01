"""Fold one LAT event selection with dedicated Pass 8 responses and source spectra."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import xml.etree.ElementTree as ET

from astropy.io import fits
import numpy as np

from fermi_cycle2_data import tool, valid_fits
from fermi_cycle2_models import diffuse, library
from lat_cycle3_selections import SELECTIONS


EVENTS = {"SOURCE": (128, 3, "P8R3_SOURCE_V3"), **SELECTIONS}
CATALOG = ("catalog_point", "catalog_extended", "isotropic", "bipolar_basis")


def merge_source_map_parts(response, parts, destination):
    """Present the Fermitools split source HDUs as a single input to gtmodel."""
    with ExitStack() as stack:
        base=stack.enter_context(fits.open(response))
        objects=list(base)
        for path in parts:
            block=stack.enter_context(fits.open(path))
            objects.extend(block[1:])
        names=[h.name for h in objects]
        if len(set(names))!=len(names):
            raise ValueError("Duplicate extensions in split Fermitools source maps")
        temp=destination.with_name(destination.stem+"-partial.fits")
        fits.HDUList(objects).writeto(temp,overwrite=True)
        temp.replace(destination)
    return destination


def fold(observation, out, xml, name, selection):
    from fcntl import LOCK_EX, flock

    work=out/name
    work.mkdir(parents=True,exist_ok=True)
    with (work/".fold.lock").open("a") as lock:
        flock(lock,LOCK_EX)
        return fold_locked(observation,work,xml,name,selection)


def fold_locked(observation, work, xml, name, selection):
    evtype, irfs = EVENTS[selection][1:]
    response = work / "source_maps.fits"
    pred = work / "prediction.fits"
    stamp = work / "response_inputs.json"
    spectrum = ET.parse(xml).find(".//spectrum[@file]") if name == "isotropic" else None
    identity = {"xml_sha256": hashlib.sha256(xml.read_bytes()).hexdigest(),
                "observation": str(observation), "irf": irfs, "event_type": evtype,
                "edisp_bins": 2}
    if spectrum is not None:
        identity["isotropic_sha256"] = hashlib.sha256(Path(spectrum.attrib["file"]).read_bytes()).hexdigest()
    if not stamp.exists():
        stamp.write_text(json.dumps(identity, indent=2)+"\n")
    elif json.loads(stamp.read_text()) != identity:
        raise ValueError(f"Cached template has a different response recipe: {work}")
    params = {"expcube": observation / "livetime.fits", "bexpmap": observation / "exposure.fits",
              "irfs": irfs, "edisp_bins": 2, "evtype": evtype}
    if not valid_fits(pred, "GTI"):
        parts=sorted(work.glob(f"{response.name}_*.fits"))
        if not valid_fits(response,"EBOUNDS") or (not parts and
                not valid_fits(response,ET.parse(xml).find("source").get("name"))):
            tool("gtsrcmaps", work, scfile="NONE", cmap=observation/"counts.fits", srcmdl=xml,
                 outfile=response, ptsrc="yes", convol="yes", psfcorr="yes",
                 resample="no" if name.startswith("catalog_extended") else "yes", **params)
            parts=sorted(work.glob(f"{response.name}_*.fits"))
        source_maps=merge_source_map_parts(response,parts,work/"source_maps_joined.fits") if parts else response
        tool("gtmodel", work, srcmaps=source_maps, srcmdl=xml, outfile=pred,
             outtype="CCUBE", convol="yes", psfcorr="yes", **params)
    mu = fits.getdata(pred)
    if mu.shape != fits.getdata(observation / "counts.fits").shape or not np.all(np.isfinite(mu)):
        raise ValueError(f"Invalid response: {pred}")
    if mu.min() < 0:
        # LAT convolution can leave floating-point error around a compact template's zero support.
        resolution=64*np.finfo(np.float64).eps*max(1.,float(mu.max()))
        if mu.min() < -resolution:
            raise ValueError(f"Negative counts exceed round-off tolerance: {pred}")
        with fits.open(pred,memmap=False) as h:
            h[0].data=np.maximum(mu,0.)
            h[0].header["RSTNEG"]=(int(np.count_nonzero(mu<0)),"Round-off pixels set to zero")
            h[0].header["RSTMIN"]=(float(mu.min()),"Original minimum before correction")
            temporary=work/"prediction-clean.fits"
            h.writeto(temporary,overwrite=True,checksum=True)
        temporary.replace(pred)
        mu=np.maximum(mu,0.)
    print(name, float(mu.sum(dtype=float)), flush=True)
    return pred


def catalog_xml(catalog, bright, out, groups, selection, batches):
    out.mkdir(parents=True, exist_ok=True)
    sources = []
    if "catalog_point" in groups:
        entries = ET.parse(catalog / "catalog_point.xml").findall("source")
        for index in range(batches):
            subset = entries[index*len(entries)//batches:(index+1)*len(entries)//batches]
            path = out / f"catalog_point_{index:02d}.xml"
            library(subset, path)
            sources.append(path)
    if "catalog_extended" in groups:
        sources.append(catalog / "catalog_extended.xml")
    if "isotropic" in groups:
        suffix = "_"+selection if selection.startswith("PSF") else ""
        irf = EVENTS[selection][-1]
        curve = (Path(os.environ["FERMI_DIR"]) / "refdata/fermi/galdiffuse" /
                 f"iso_{irf}{suffix}_v1.txt")
        if not curve.is_file():
            raise FileNotFoundError(curve)
        xml = out / "isotropic.xml"
        library([diffuse("isotropic", curve, iso=True)], xml)
        sources.append(xml)
    if "bipolar_basis" in groups:
        sources.append(catalog / "bipolar_basis.xml")
    if bright and "bright" in groups:
        sources.extend(sorted(bright.glob("source_*.xml")))
    return sources


def run(args):
    args.out.mkdir(exist_ok=True, parents=True)
    jobs = catalog_xml(args.catalog, args.bright, args.out / "model", args.groups, args.selection,
                       args.catalog_batches)
    if args.diffuse:
        jobs.extend([args.diffuse/f"{name}.xml" for name in args.diffuse_groups])
    missing = [job for job in jobs if not job.is_file()]
    if missing:
        raise FileNotFoundError(missing)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(lambda xml: fold(args.observation, args.out, xml, xml.stem, args.selection), jobs))
    if "catalog_point" in args.groups:
        paths = [args.out / f"catalog_point_{index:02d}" / "prediction.fits"
                 for index in range(args.catalog_batches)]
        target = args.out / "catalog_point"
        target.mkdir(exist_ok=True)
        with fits.open(paths[0]) as h:
            total = h[0].data.astype(float)
            for path in paths[1:]:
                total += fits.getdata(path)
            h[0].data = total.astype(np.float32)
            h.writeto(target / "prediction.fits", overwrite=True, checksum=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for item in ("observation", "catalog", "out"):
        parser.add_argument("--"+item,type=lambda x:Path(x).resolve(),required=True)
    parser.add_argument("--selection",choices=EVENTS,required=True)
    parser.add_argument("--bright",type=lambda x:Path(x).resolve())
    parser.add_argument("--diffuse",type=lambda x:Path(x).resolve())
    parser.add_argument("--groups",nargs="*",default=[*CATALOG,"bright"])
    parser.add_argument("--diffuse-groups",nargs="*",default=[])
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--catalog-batches",type=int,default=3)
    run(parser.parse_args())
