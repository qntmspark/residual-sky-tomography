"""Compare HERMES molecular intensities before detector folding."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fermi_cycle2_models import geometry,project
from hermes_emission_audit import metrics


def power(a,spacing):
    win=np.hanning(a.shape[0])[:,None]*np.hanning(a.shape[1])[None,:]
    scaled=(a/a.mean()-1)*win
    yy=np.fft.fftfreq(a.shape[0],spacing)[:,None]
    xx=np.fft.rfftfreq(a.shape[1],spacing)[None,:]
    wave=np.hypot(yy,xx)
    pivots=np.geomspace(.022,2.1,15)
    ps=np.abs(np.fft.rfft2(scaled))**2
    values=[float(np.mean(ps[(wave>=lo)&(wave<hi)]))
            if np.any((wave>=lo)&(wave<hi)) else None for lo,hi in zip(pivots[:-1],pivots[1:])]
    return np.sqrt(pivots[:-1]*pivots[1:]),values


def run(a):
    cell=.25
    ll,bb,area,_=geometry(cell)
    selected=(abs(ll)<90)&(abs(bb)<12)
    lat=abs(bb[:,0])<12
    lon=abs(ll[0])<90
    targets=(10.,100.)
    maps={}
    for n in (64,128,256):
        model=f"molecular_nside{n}"+("_full" if n==256 else "")
        with fits.open(a.emission/model/"hadronic_h2_energy_cube.fits") as h:
            energy,new,_=project(h,n,ll,bb,area)
        maps[n]=new[[np.argmin(abs(energy/1000-t)) for t in targets]]
    products={}
    figure,axes=plt.subplots(2,2,figsize=(8.5,5.4),layout="constrained")
    obs=(abs(ll[0])<60)
    for n,group in maps.items():
        items={}
        for i,(energy,predicted,ref) in enumerate(zip(targets,group,maps[256])):
            f=metrics(predicted,ref,area,selected)
            f["pixel_correlation"]=float(np.corrcoef(predicted[selected],ref[selected])[0,1])
            k,v=power(predicted[np.ix_(lat,lon)],cell)
            f["windowed_angular_frequency_per_deg"]=k.tolist()
            f["windowed_power"]=v
            f["latitude_profile_GeV_inverse_m2_inverse_s_inverse_sr_inverse"]=(1e7*predicted[lat][:,obs].mean(axis=1)).tolist()
            ax=axes[0,i]
            ax.plot(bb[:,0][lat],energy**2*1e7*predicted[lat][:,obs].mean(axis=1),label=str(n))
            ax.set(yscale="log",title=f"{energy:g} GeV",xlabel="Galactic latitude [deg]")
            ax=axes[1,i]
            plot=np.array([np.nan if x is None else x for x in v])
            ax.plot(k,plot,label=str(n))
            ax.set(xscale="log",yscale="log",xlabel="Angular frequency [cycles/deg]")
            items[str(energy)]=f
        products[str(n)]=items
    axes[0,0].set_ylabel(r"$E^2 I$ [GeV m$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    axes[1,0].set_ylabel("Windowed angular power")
    axes[0,0].legend(title="HEALPix NSIDE",frameon=False)
    a.out.mkdir(parents=True,exist_ok=True)
    record={"true_sky_tolerance_not_the_detector_gate":True,"energies_GeV":targets,"comparison":products,
            "latitude_deg":bb[:,0][lat].tolist(),"scope":"Common 0.25 degree CAR cells; cosine area weights for intensity. "
                    "The windowed planar Fourier spectrum is a comparative diagnostic in the Galactic plane."}
    (a.out/"molecular_convergence.json").write_text(json.dumps(record,indent=2)+"\n")
    figure.savefig(a.out/"molecular_convergence.pdf")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("emission","out"):
        parser.add_argument(f"--{name}",type=Path,required=True)
    run(parser.parse_args())
