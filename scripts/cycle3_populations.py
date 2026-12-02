"""Evaluate an unresolved Galactic population sensitivity scenario against WCDA."""
import argparse
import json
from pathlib import Path
import tarfile

from astropy import units as u
from astropy.coordinates import SkyCoord
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve

from hermes_lhaaso import sky_weights,vectors


KPC_CM=3.08567758149e21
ERG_PER_TEV=1.602176634
MODELS={
    # Birth rate [yr^-1], active phase [yr], scale height [kpc],
    # luminosity range [erg/s], luminosity-function index, spectral index,
    # median cutoff [TeV], median Gaussian extent [pc].
    "SNR":(.017,8000,.07,3e31,2e35,1.7,2.25,35.,9.),
    "PeVatron":(.004,1200,.065,1e32,8e35,1.7,2.12,160.,13.),
    "PWN":(.016,25000,.12,1e31,8e35,1.8,2.10,25.,8.),
    "TeV_halo":(.016,65000,.18,1e31,6e35,1.8,2.28,35.,33.),
}


def power_law(rng,n,low,high,alpha):
    exponent=1-alpha
    return (low**exponent+rng.random(n)*(high**exponent-low**exponent))**(1/exponent)


def draw(rng,recipe):
    rate,age,height,low,high,lf,slope,cut,extent=recipe
    n=int(rng.poisson(rate*age))
    # Axisymmetric pulsar-like disc; the extra power is cylindrical area.
    radius=rng.gamma(3.9,8.3/5.,n)
    angles=rng.uniform(0,2*np.pi,n)
    x=8.3-radius*np.cos(angles)
    y=radius*np.sin(angles)
    z=rng.choice([-1.,1.],n)*rng.exponential(height,n)
    distance=np.sqrt(x*x+y*y+z*z)
    return {"lon":np.rad2deg(np.arctan2(y,x))%360,
            "lat":np.rad2deg(np.arctan2(z,np.hypot(x,y))),"distance":distance,
            "lumin":power_law(rng,n,low,high,lf),"slope":rng.normal(slope,.14,n),
            "cutoff":rng.lognormal(np.log(cut),.5,n),
            "extent_deg":np.rad2deg(rng.lognormal(np.log(extent),.45,n)/(1000*distance))}


def flux(source,energy):
    e=np.geomspace(1.,100.,161)
    slope,cut=source["slope"],source["cutoff"]
    integral=np.trapezoid(e[None,:]**(1-slope[:,None])*np.exp(-e[None,:]/cut[:,None]),e,axis=1)
    pref=source["lumin"]/(ERG_PER_TEV*integral*4*np.pi*(KPC_CM*source["distance"])**2)
    return pref[:,None]*energy[None,:]**(-slope[:,None])*np.exp(-energy[None,:]/cut[:,None])


def angular_acceptance(source,mask,detector,rng):
    lon,lat=source["lon"],source["lat"]
    physical=source["extent_deg"]
    resolution,anchor,threshold=(.25,1.,2.5e-13) if detector=="wcda" else (.35,.01,1e-8)
    scaled=threshold*np.sqrt(1.+(physical/resolution)**2)
    unseen=flux(source,np.array([anchor]))[:,0]<=scaled
    # Draw normalized source and angular-response offsets and apply the
    # observation's published source exclusions to the resulting directions.
    n=len(lon)
    sigma=np.hypot(physical,resolution)
    beta=np.clip(lat[:,None]+rng.normal(size=(n,24))*sigma[:,None],-89.99,89.99)
    lam=(lon[:,None]+rng.normal(size=(n,24))*sigma[:,None]/np.maximum(np.cos(np.deg2rad(beta)),.05))%360
    if detector=="wcda":
        ls,bs=np.deg2rad(lam.ravel()),np.deg2rad(beta.ravel())
        xyz=np.column_stack((np.cos(ls)*np.cos(bs),np.sin(ls)*np.cos(bs),np.sin(bs)))
        pos,cut=mask
        unmasked=np.ones(len(xyz),bool)
        for centre,threshold_cosine in zip(pos,cut):
            unmasked &= xyz@centre < threshold_cosine
        quiet=unseen[:,None]&(abs(beta)<5)&unmasked.reshape(n,24)
        return {"inner":(quiet&(lam>=15)&(lam<125)).mean(axis=1),
                "outer":(quiet&(lam>=125)&(lam<235)).mean(axis=1)}
    return {"plane":(unseen[:,None]&(abs(beta)<12)&((lam<90)|(lam>=270))).mean(axis=1)}


def profile(data,hadronic,other):
    scale=1e-12
    y=data.flux.to_numpy()/scale
    sig=(data.stat_error_lower.to_numpy()+data.stat_error_upper.to_numpy())/(2*scale)
    syst=data.systematic_error.to_numpy()/scale
    covariance=np.diag(sig**2+.5*syst**2)+.5*np.outer(syst,syst)
    factor=cho_factor(covariance)
    basis=hadronic/scale
    fit=max(0.,float((y-other/scale)@cho_solve(factor,basis)/(basis@cho_solve(factor,basis))))
    err=y-other/scale-fit*basis
    return fit,float(err@cho_solve(factor,err))


def run(a):
    with tarfile.open(a.mask) as source:
        masked=np.loadtxt(source.extractfile("anc/Mask.txt"))
    sky=SkyCoord(ra=masked[:,0]*u.deg,dec=masked[:,1]*u.deg).galactic
    mask=(vectors(sky),np.cos(np.deg2rad(masked[:,2])))
    _,coverage=sky_weights(masked,16,256)
    archive=pd.read_csv(a.wcda).query("region=='inner' and mean_energy_TeV>=1").copy()
    predicted=pd.read_csv(a.hadronic).query("region=='inner'")
    e=archive.mean_energy_TeV.to_numpy()
    lat_reference=np.array([.00562,.01778,.0562,.1778])
    rng=np.random.default_rng(305801)
    bands={family:[] for family in MODELS}
    lat={family:[] for family in MODELS}
    nu=[]
    for _ in range(a.draws):
        group={k:draw(rng,v) for k,v in MODELS.items()}
        # The aggregate pulsar-powered luminosity is anchored to the HGPS
        # population estimate; the separated phases represent one birth rate.
        pulsed=group["PWN"]["lumin"].sum()+group["TeV_halo"]["lumin"].sum()
        target=rng.lognormal(np.log(1.7e37),.35)
        for label in ("PWN","TeV_halo"):
            group[label]["lumin"]*=target/pulsed
        possible_signal=np.zeros(2)
        for family,record in group.items():
            w=angular_acceptance(record,mask,"wcda",rng)["inner"]
            bands[family].append(w@flux(record,e)/coverage["inner"]["retained_solid_angle_sr"])
            one=angular_acceptance(record,mask,"lat",rng)["plane"]
            lat[family].append(one@flux(record,lat_reference))
            if family in ("SNR","PeVatron"):
                # Optically thin pp energy correspondence, all-flavor
                # neutrinos plus antineutrinos, scoped as a source scenario.
                possible_signal+=6*np.sum(flux(record,np.array([20.,200.])),axis=0)
        nu.append(possible_signal)
    cases={}
    total=np.stack([bands[name] for name in MODELS],axis=1).sum(axis=1)
    joint_quantiles=np.quantile(total,[.1,.5,.9],axis=0)
    for name,case in predicted.groupby("case",sort=False):
        mu=case.predicted_hadronic_flux.to_numpy()
        np.testing.assert_allclose(case.energy_TeV.to_numpy(),e)
        fixed=profile(archive,mu,np.zeros_like(e))
        fitted=np.array([profile(archive,mu,extra) for extra in total])
        cases[name]={"no_population_hadronic_scale":fixed[0],"no_population_chi2":fixed[1],
                     "population_hadronic_scale_quantiles":np.quantile(fitted[:,0],[.1,.5,.9]).tolist(),
                     "population_chi2_quantiles":np.quantile(fitted[:,1],[.1,.5,.9]).tolist()}
    intervals={name:np.quantile(values,[.1,.5,.9],axis=0).tolist() for name,values in bands.items()}
    payload={"realizations":a.draws,"seed":305801,"population_priors":MODELS,"wcda_energy_TeV":e.tolist(),
             "wcda_inner_differential_intensity_quantiles":intervals,
             "wcda_inner_joint_differential_intensity_quantiles":joint_quantiles.tolist(),
             "wcda_inner_joint_definition":"Sum over all four populations in each realization before taking quantiles. "
                                           "PWN and TeV halo luminosities share a per-realization normalization.",
             "lat_unresolved_integrated_flux_quantiles":{k:np.quantile(v,[.1,.5,.9],axis=0).tolist()
                                                         for k,v in lat.items()},
             "lat_reference_energy_TeV":lat_reference.tolist(),
             "all_sky_optically_thin_secondary_neutrino_flux_quantiles":np.quantile(nu,[.1,.5,.9],axis=0).tolist(),
             "neutrino_test_energy_TeV":[10.,100.],"conditional_WCDA_profiles":cases,
             "scope":"Population sensitivity scenario with an HGPS-inspired total luminosity and fixed approximate "
                     "survey thresholds. WCDA uses the published geometric mask and effective energies. "
                     "Population distributions are forward scenarios rather than data-inferred parameters. "
                     "The leptonic classes contribute no neutrinos."}
    a.out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(a.out/"wcda_inner_joint_realizations.npz", energy_TeV=e,
                        class_names=np.array(tuple(MODELS)), class_intensity=np.stack(list(bands.values()),axis=1),
                        joint_intensity=total)
    (a.out/"population_consistency.json").write_text(json.dumps(payload,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(7.5,4.25),layout="constrained")
    for key,b in intervals.items():
        lo,mid,hi=np.array(b)*e[None,:]**2
        ax.plot(e,mid,label=key)
        ax.fill_between(e,lo,hi,alpha=.15)
    ax.plot(e,e**2*archive.flux,"k.",label="WCDA observed")
    ax.set(xscale="log",yscale="log",xlabel="Energy [TeV]",
           ylabel=r"$E^2 I$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    ax.legend(frameon=False,ncols=2)
    fig.savefig(a.out/"population_consistency.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("mask","wcda","hadronic","out"):
        p.add_argument(f"--{name}",type=Path,required=True)
    p.add_argument("--draws",type=int,default=100)
    run(p.parse_args())
