"""Generate physically normalized HERMES maps from a specified DRAGON2 grid."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import time

from astropy.io import fits
from astropy import units as u
import numpy as np
import pyhermes as h


CHANNELS=("hadronic_hi","hadronic_h2","neutrino_hi","neutrino_h2",
          "inverse_compton_cmb","inverse_compton_isrf","brems_hi","brems_h2")
# De la Torre Luque et al. 2023 values on the native HERMES molecular rings.
# The two most distant bins both fall in the published 15--30 kpc interval.
PUBLISHED_XCO=(1.8,1.8,1.8,3.5,3.5,4.0,4.5,7.5,7.5,7.5,8.0,8.0)


def sig(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data,"sha256").hexdigest()


def integrators(density,channels,attenuate,cross_section,cache,los,obs_r,co_profile,projectiles):
    species={"proton":h.Proton,"helium":h.Helium}
    nuclei=[h.cosmicrays.Dragon2D(str(density),[species[name]]) for name in projectiles]
    lepton_names=any(name.startswith(("brems","inverse")) for name in channels)
    leptons=h.cosmicrays.Dragon2D(str(density),[h.Electron,h.Positron]) if lepton_names else None
    i=h.interactions
    gamma=i.AAfragGamma() if cross_section=="aafrag" else i.Kamae06Gamma()
    neutrino=i.AAfragNeutrino() if cross_section=="aafrag" else i.Kamae06Neutrino()
    gamma_type=h.PiZeroAbsorptionIntegrator if attenuate else h.PiZeroIntegrator
    ring=h.neutralgas.RingModel
    gas_type=h.neutralgas.GasType
    args=(gas_type.H2,PUBLISHED_XCO) if co_profile=="published_2023" else (gas_type.H2,)
    gas={"hi":ring(gas_type.HI),"h2":ring(*args)}
    observer=h.Vector3QLength(obs_r*h.units.kpc,0*h.units.kpc,0*h.units.kpc)
    for name in channels:
        process,target=name.rsplit("_",1)
        if process=="hadronic":
            model=gamma_type(nuclei,gas[target],gamma)
        elif process=="neutrino":
            model=h.PiZeroIntegrator(nuclei,gas[target],neutrino)
        elif process=="brems":
            model=h.BremsstrahlungIntegrator(leptons,gas[target],i.BremsstrahlungTsai74())
        elif process=="inverse_compton":
            field=h.photonfields.CMB() if target=="cmb" else h.photonfields.ISRF()
            model=h.InverseComptonIntegrator(leptons,field,i.KleinNishina())
        else:
            raise ValueError(process)
        model.setObsPosition(observer)
        if hasattr(model,"setLOSIntegrationSteps"):
            model.setLOSIntegrationSteps(los)
        model.setupCacheTable(*cache)
        yield name,model


def run(a):
    start=time.monotonic()
    a.out.mkdir(parents=True,exist_ok=True)
    cache=a.out/"emission_summary.json"
    expected={"input_density_sha256":sig(a.density),"nside":a.nside,
              "energy_GeV":a.energy,"cross_section":a.cross_section,"observer_radius_kpc":a.observer_kpc,
              "attenuate_hadronic_gamma":a.attenuate,"cache_grid":a.cache,
              "hadronic_brems_los_steps":a.los_steps,"requested_channels":a.channels}
    if a.co_profile!="runtime_default":
        expected["co_profile"]=a.co_profile
        expected["xco_by_native_ring_1e20_per_K_km_s"]=list(PUBLISHED_XCO)
    if a.projectiles!=["proton","helium"]:
        expected["projectiles"]=a.projectiles
    if cache.exists():
        previous=json.loads(cache.read_text())
        if all(previous.get(k)==v for k,v in expected.items()):
            return
        raise ValueError(f"Stale emission directory: {a.out}")
    energies=a.energy
    n=a.nside
    measurements={}
    for channel,integrator in integrators(a.density,a.channels,a.attenuate,a.cross_section,a.cache,
                                          a.los_steps,a.observer_kpc,a.co_profile,a.projectiles):
        hdus=[fits.PrimaryHDU()]
        rows=[]
        for idx,energy in enumerate(energies):
            record=a.out/f"{channel}_{idx:02d}.fits"
            if not record.exists():
                sky=h.GammaSkymap(n,energy*h.units.GeV)
                sky.setIntegrator(integrator)
                sky.compute()
                with TemporaryDirectory(dir=a.out) as tmp:
                    temp=Path(tmp)/"one.fits"
                    sky.save(h.outputs.HEALPixFormat(str(temp)))
                    temp.replace(record)
            with fits.open(record) as file:
                tab=file[1].copy()
            pixels=np.asarray(tab.data.field(0),dtype=float).ravel()
            if len(pixels)!=12*n*n or np.any(~np.isfinite(pixels)) or np.any(pixels<0):
                raise ValueError(f"Invalid HEALPix intensity in {record}")
            assert tab.header["ORDERING"]=="RING" and tab.header["COORDSYS"]=="G"
            assert np.isclose((tab.header["ENERGY"]*u.J).to_value(u.GeV),energy,rtol=2e-6)
            hdus.append(tab)
            rows.append({"energy_GeV":energy,"mean":float(pixels.mean()),"maximum":float(pixels.max()),
                         "units":tab.columns[0].unit})
            print(channel,energy,rows[-1]["mean"],flush=True)
        for k,v in {"CREATOR":"HERMES","OBSRKPC":a.observer_kpc,"XSECTION":a.cross_section,
                    "ABSORB":a.attenuate,"NSIDE":a.nside,"CHANNEL":channel}.items():
            hdus[0].header[k]=v
        combined=a.out/f"{channel}_energy_cube.fits"
        fits.HDUList(hdus).writeto(combined,overwrite=True,checksum=True)
        measurements[channel]={"file":combined.name,"sha256":sig(combined),
                               "spectral_layers":rows}
    result={**expected,"runtime_seconds":time.monotonic()-start,
            "channels":measurements,"hermes_version":h.__version__,
            "neutrino_convention":"Production summed according to selected interaction table; flavor-specific Earth flux is not inferred here."}
    cache.write_text(json.dumps(result,indent=2)+"\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for label in ("density","out"):
        p.add_argument(f"--{label}",type=lambda x:Path(x).resolve(),required=True)
    p.add_argument("--energy",type=float,nargs="+",required=True)
    p.add_argument("--channels",nargs="+",choices=CHANNELS,default=list(CHANNELS))
    p.add_argument("--nside",type=int,default=16)
    p.add_argument("--cache",nargs=3,type=int,default=[24,24,12])
    p.add_argument("--los-steps",type=int,default=120)
    p.add_argument("--observer-kpc",type=float,default=8.3)
    p.add_argument("--cross-section",choices=("aafrag","kamae"),default="aafrag")
    p.add_argument("--co-profile",choices=("runtime_default","published_2023"),default="runtime_default")
    p.add_argument("--projectiles",choices=("proton","helium"),nargs="+",default=["proton","helium"])
    p.add_argument("--attenuate",action="store_true")
    run(p.parse_args())


if __name__=="__main__":
    main()
