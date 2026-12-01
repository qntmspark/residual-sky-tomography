"""Construct matched longitude catalogs and compare LAT and LHAASO in common regions."""

import argparse
import json
from pathlib import Path
import tarfile
import xml.etree.ElementTree as ET

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree

from fermi_cycle2_fit import grid
from fermi_cycle2_models import library
from hermes_lhaaso import vectors
from lat_cycle4_production import counts_template,supported_fit


NUISANCE = ("base_min_inverse_compton","base_min_bremsstrahlung","isotropic",
            "catalog_point","catalog_extended","bipolar_basis")


def catalog(xml, templates, shared, out, centre):
    rows = ET.parse(xml).findall("source")
    data = {"catalog_point":[], "catalog_extended":[]}
    positions = []
    for source in rows:
        shape = source.find("spatialModel")
        def coord(key):
            if key in source.attrib:
                return float(source.attrib[key])
            parameter = shape.find(f".//parameter[@name='{key}']")
            return float(parameter.attrib["value"])*float(parameter.attrib["scale"])
        positions.append((coord("RA"),coord("DEC")))
    sky = SkyCoord(np.array(positions)*u.deg,frame="icrs",representation_type="unitspherical").galactic
    lon = (sky.l.deg-centre+180)%360-180
    lat = sky.b.deg
    for source,x,y in zip(rows,lon,lat):
        extended = source.get("type")=="DiffuseSource"
        margin=10+4*float(source.get("Extension","0")) if extended else 10
        if abs(x)>70+margin or abs(y)>12+margin:
            continue
        shape = source.find("spatialModel")
        if "file" in shape.attrib:
            target = (templates/Path(shape.attrib["file"]).name).resolve()
            if not target.is_file():
                raise FileNotFoundError(target)
            shape.set("file",str(target))
        source.find("spectrum").set("apply_edisp","true")
        for parameter in source.findall(".//parameter"):
            parameter.set("free","0")
        data["catalog_extended" if extended else "catalog_point"].append(source)
    out.mkdir(parents=True,exist_ok=True)
    for name,sources in data.items():
        library(sources,out/f"{name}.xml")
    # Reuse the same all-sky physical bipolar nuisance shape, with a refitted amplitude.
    (out/"bipolar_basis.xml").write_bytes((shared/"bipolar_basis.xml").read_bytes())
    print(out,{name:len(sources) for name,sources in data.items()},flush=True)


def fractional_geometry(lon,lat,bounds,circles,samples=8):
    edges=np.sin(np.deg2rad(lat[...,None]+[-.5,.5]))
    offsets=(np.arange(samples)+.5)/samples
    coordinates=SkyCoord(ra=circles[:,0]*u.deg,dec=circles[:,1]*u.deg).galactic
    radius=2*np.sin(np.deg2rad(circles[:,2])/2)
    signs=vectors(coordinates)
    fraction=np.zeros(lon.shape)
    for y in offsets:
        y=np.rad2deg(np.arcsin(edges[...,0]+y*(edges[...,1]-edges[...,0])))
        for x in offsets:
            x=(lon+x-.5)%360
            inside=(x>=bounds[0])&(x<bounds[1])&(np.abs(y)<5.)
            lookup=vectors(SkyCoord(l=x[inside]*u.deg,b=y[inside]*u.deg,frame="galactic"))
            kdt=cKDTree(lookup)
            keep=np.ones(len(lookup),bool)
            for source,r in zip(signs,radius):
                keep[kdt.query_ball_point(source,r)]=False
            fraction[inside]+=keep/samples**2
    return fraction


def profile(counts, hadron, other):
    design=np.column_stack((hadron,other))
    optimum=supported_fit(counts,design)
    best=float(optimum.scale[0])
    def cost(k):
        obj=supported_fit(counts,other,fixed=k*hadron)
        return obj.deviance-optimum.deviance
    upper=max(1.,best*2)
    while cost(upper)<3.84:
        upper*=2
    lower=brentq(lambda x:cost(x)-3.84,0,best) if best>0 and cost(0)>3.84 else 0.
    return {"normalization":best,"conditional_3p84_range":[lower,brentq(lambda x:cost(x)-3.84,best,upper)],
            "deviance":optimum.deviance,"nuisance_scales":dict(zip(NUISANCE,optimum.scale[1:].tolist()))}


def gev_spectrum(new, level, family, lon, lat):
    """Average physical intensity on the exact selected LAT cells."""
    products=[]
    for tag in ("hi","h2"):
        if level==64:
            recipe=new.parent/"cycle3/foreground_models"/f"calibrated_{family}_{tag}.xml"
            path=Path(ET.parse(recipe).find(".//spatialModel").get("file"))
        else:
            model=f"calibrated_{family}_{level}"
            path=new/"bank"/model/f"{tag}_{model}.fits"
        with fits.open(path) as h:
            e=h["ENERGIES"].data.field(0)/1e6
            image=h[0].data
            wcs=WCS(h[0].header,naxis=2)
            offset=(np.arange(4)+.5)/4-.5
            dx,dy=np.meshgrid(offset,offset)
            x,y=wcs.world_to_pixel_values(lon[:,None]+dx.ravel(),lat[:,None]+dy.ravel())
            iy=np.rint(y).astype(int)
            ix=np.rint(x).astype(int)%image.shape[-1]
            weight=np.cos(np.deg2rad(lat[:,None]+dy.ravel()))
            intensity=np.sum(image[:,iy,ix]*weight,axis=(1,2))*1e6/weight.sum()
        products.append((e,intensity))
    (energy,hi),(other,h2)=products
    np.testing.assert_allclose(energy,other,rtol=1e-9)
    return energy,hi+h2


def compare(a):
    table={}
    new=a.cache/"cycle4"
    measurements=json.loads(a.physical.read_text())["models"]
    surveys={"WCDA":(a.wcda,"anc/Mask.txt"),"KM2A":(a.km2a,"anc/mask.txt")}
    for region,bounds in (("inner",(15,125)),("outer",(125,235))):
        folder=new/"lhaaso_lat"/region
        response=new/f"fold_{region}"
        with fits.open(folder/"counts.fits") as h:
            counts=h[0].data.astype(int)
            sky=grid(h[0]).galactic
        lon,lat=sky.l.deg,sky.b.deg
        shape=counts.shape
        nuisance=np.stack([counts_template(response,k,shape) for k in NUISANCE],axis=-1)
        table[region]={}
        for instrument,(path,subfile) in surveys.items():
            with tarfile.open(path) as archive:
                circles=np.loadtxt(archive.extractfile(subfile))
            geometric=fractional_geometry(lon,lat,bounds,circles)
            unmasked=fractional_geometry(lon,lat,bounds,np.zeros((0,3)))
            table[region][instrument]={}
            for minimum in (.50,.80):
                retained=geometric>=minimum
                mask=np.broadcast_to(retained,shape)
                record={"retained_spatial_cells":int(retained.sum()),"geometric_solid_angle_fraction":
                       float(np.sum(geometric*np.cos(np.deg2rad(lat)))/
                             np.sum(unmasked*np.cos(np.deg2rad(lat)))),
                       "retained_photons":int(counts[mask].sum()),"models":{}}
                table[region][instrument][str(minimum)]=record
                for family in ("base","radial"):
                    case=f"calibrated_{family}"
                    hi=counts_template(response,f"hi_{case}_{a.level}",shape)
                    h2=counts_template(response,f"h2_{case}_{a.level}",shape)
                    had=hi+h2
                    fit=profile(counts[mask],had[mask],nuisance[mask])
                    blocks={}
                    for i in range(4):
                        band=np.zeros_like(mask)
                        band[4*i:4*(i+1)]=mask[4*i:4*(i+1)]
                        # All counts and response contributions remain in their fitted reconstructed voxels.
                        blocks[str(i+1)]=profile(counts[band],had[band],nuisance[band])
                    tevs=measurements[case]["photon_surveys"][instrument]["regions"][region]
                    energy,spectrum=gev_spectrum(new,a.level,family,lon[retained],lat[retained])
                    record["models"][case]={"LAT":fit,"LAT_reconstructed_band_profiles":blocks,
                                          "GeV_intensity_at_unit_scale":{
                                              "energy_TeV":energy.tolist(),
                                              "total_hadronic_per_TeV_cm2_s_sr":spectrum.tolist()},
                                          "TeV":tevs}
    a.out.mkdir(exist_ok=True,parents=True)
    result={"geometric_coverage_and_profiles":table,"LAT_foreground_level":a.level,
            "scope":"Apply the published source exclusions using quadrature, then select LAT pixels by retained area. "
                    "The LAT fit uses its own PSF, exposure, and catalog response. LHAASO flux projections are "
                    "effective-energy and equal-angle scenarios with covariance sensitivities. Geometrically "
                    "matched masks do not remove PSF leakage or identify the same unresolved population."}
    (a.out/"matched_photons.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(8.6,3.75),layout="constrained",sharey=True)
    for ax,(region,panels) in zip(axes,table.items()):
        for index,(case,color) in enumerate(zip(("calibrated_base","calibrated_radial"),("#276578","#a75e3c"))):
            for j,(instrument,subset) in enumerate(panels.items()):
                row=subset["0.8"]["models"][case]
                lat=row["LAT"]
                tev=row["TeV"]["hadronic_scale"]["0.0"]["0.5"]
                ax.errorbar(np.array([2*j,2*j+1])+(index-.5)*.13,
                    [lat["normalization"],tev["normalization"]],fmt="o",color=color,capsize=2,
                    yerr=[[lat["normalization"]-lat["conditional_3p84_range"][0],tev["conditional_normalization_sd"]],
                          [lat["conditional_3p84_range"][1]-lat["normalization"],tev["conditional_normalization_sd"]]],
                    label=case.replace("calibrated_","").capitalize() if j==0 else None)
        ax.set(title=region.capitalize()+" plane",xticks=range(4),
               xticklabels=["LAT\nWCDA mask","WCDA","LAT\nKM2A mask","KM2A"])
        ax.axhline(1.,color="#5a5c60",linewidth=.7)
    axes[0].set_ylabel("Hadronic intensity multiplier")
    axes[0].legend(frameon=False)
    fig.savefig(a.out/"matched_photons.pdf")
    if a.spectrum:
        draw_spectra(table,json.loads(a.spectrum.read_text()),a.out/"matched_spectra.pdf")


def draw_spectra(profiles, tev, path):
    fig, axes=plt.subplots(2,2,figsize=(8.8,5.6),layout="constrained",sharex=True)
    for j,region in enumerate(("inner","outer")):
        for i,inst in enumerate(("WCDA","KM2A")):
            ax=axes[i,j]
            points=tev["observed"][inst][region]
            x=np.array(points["mean_energy_TeV"])
            stat=np.array([points["stat_error_lower"],points["stat_error_upper"]])
            ax.errorbar(x,x**2*np.array(points["flux"]),fmt="o",ms=3.2,linewidth=.8,
                        yerr=x**2*np.hypot(stat,points["systematic_error"]),color="#272c30",label=inst)
            for family,key,color in (("conventional","calibrated_base","#246b78"),
                                      ("radial","calibrated_radial","#a75737")):
                item=profiles[region][inst]["0.8"]["models"][key]
                gev=item["GeV_intensity_at_unit_scale"]
                e=np.array(gev["energy_TeV"])
                y=np.array(gev["total_hadronic_per_TeV_cm2_s_sr"])
                scale=item["LAT"]["normalization"]
                if scale>0:
                    ax.plot(e,scale*y*e**2,color=color,linewidth=1.,label=family.title()+" LAT")
                shapes=tev["models"][family]["survey"][inst]["regions"][region]
                e=np.array(shapes["energy_TeV"])
                y=np.array(shapes["hadronic_intensity_per_TeV_cm2_s_sr"])
                possibilities=[np.asarray(v["survey"][inst]["regions"][region]["hadronic_intensity_per_TeV_cm2_s_sr"])
                               for k,v in tev["models"].items() if k.startswith(family+"_")]
                if possibilities and scale>0:
                    ax.fill_between(e,scale*np.min(possibilities,axis=0)*e**2,scale*np.max(possibilities,axis=0)*e**2,
                                    color=color,alpha=.2,linewidth=0)
                if scale>0:
                    ax.plot(e,scale*y*e**2,color=color,linewidth=1.,linestyle="--")
            ax.set(xscale="log",yscale="log",title=f"{region.capitalize()} plane, {inst}")
    axes[0,0].set_ylabel(r"$E^2\,{\rm d}\Phi/{\rm d}E$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    axes[1,0].set_ylabel(r"$E^2\,{\rm d}\Phi/{\rm d}E$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    axes[0,0].legend(frameon=False,fontsize=7)
    for ax in axes[1]:
        ax.set_xlabel("Photon energy [TeV]")
    fig.savefig(path)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    q=sub.add_parser("catalog")
    for it in ("xml","templates","shared","out"):
        q.add_argument("--"+it,type=Path,required=True)
    q.add_argument("--centre",type=float,required=True)
    q=sub.add_parser("compare")
    for it in ("cache","wcda","km2a","physical","out"):
        q.add_argument("--"+it,type=Path,required=True)
    q.add_argument("--level",type=int,choices=(64,512,1024),default=1024)
    q.add_argument("--spectrum",type=Path,help="TeV nuclear projection record for the matched-sky figure")
    a=p.parse_args()
    if a.command=="catalog":
        catalog(a.xml,a.templates,a.shared,a.out,a.centre)
    else:
        compare(a)
