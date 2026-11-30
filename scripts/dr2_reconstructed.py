"""Fold joint IceTracks response cells and test conditional RA-anisotropy scores."""
import argparse
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy_healpix import HEALPix
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from residual_sky.halo import decay_column
from residual_sky.instruments.icecube_cascade import load_kra


DETECTORS=("IC40","IC59","IC79","IC86")
MODELS=("pi0","kra5","kra50","nfw","isotropic","ngc1068_point","ngc1068_narrow","ngc1068_extended")
N_ENERGY,N_SIGMA,N_DEC,N_RA=3,3,24,72
SHAPE=(N_DEC,N_ENERGY,N_SIGMA,N_RA)
RANGE=(4.,5.)


def propose(area,group):
    s=np.maximum(area[:,None,[0,2]],group[None,:,[0,2]])
    t=np.minimum(area[:,None,[1,3]],group[None,:,[1,3]])
    i,j=np.nonzero(np.all(t>s,axis=2)&(area[:,4:5]>0))
    low,high=s[i,j],t[i,j]
    exponent=-1.6
    energy=(10**(high[:,0]*exponent)-10**(low[:,0]*exponent))/exponent
    angle=np.sin(np.deg2rad(high[:,1]))-np.sin(np.deg2rad(low[:,1]))
    weights=area[i,4]*energy*angle
    return low,high,j,weights


def sample_joint(rows,rng,size):
    cdf=np.cumsum(rows[:,10])
    column=rows[np.searchsorted(cdf,rng.random(size)*cdf[-1])]
    assert np.all(column[:,[5,7,9]]>column[:,[4,6,8]])
    lo,hi=column[:,[4,6,8]],column[:,[5,7,9]]
    values=lo+rng.random(lo.shape)*(hi-lo)
    # Uniform in solid angle within the selected opening-angle cell.
    values[:,1]=np.rad2deg(np.arccos(np.cos(np.deg2rad(lo[:,1]))+
                     rng.random(size)*(np.cos(np.deg2rad(hi[:,1]))-np.cos(np.deg2rad(lo[:,1])))))
    return values


def rotate(ra,dec,angle,azimuth):
    sin_dec=np.sin(dec)*np.cos(angle)+np.cos(dec)*np.sin(angle)*np.cos(azimuth)
    final_dec=np.arcsin(np.clip(sin_dec,-1,1))
    dx=np.sin(azimuth)*np.sin(angle)*np.cos(dec)
    dy=np.cos(angle)-np.sin(dec)*np.sin(final_dec)
    return (ra+np.arctan2(dx,dy))%(2*np.pi),final_dec


def bins(ra,dec,energy,sigma):
    ind_dec=np.clip(np.floor((np.sin(dec)+1)*N_DEC/2).astype(int),0,N_DEC-1)
    ind_ra=np.clip(np.floor((ra%(2*np.pi))*N_RA/(2*np.pi)).astype(int),0,N_RA-1)
    return np.ravel_multi_index((ind_dec,np.digitize(energy,[3.3,4.3]),
                                 np.digitize(sigma,[.55,1.15]),ind_ra),SHAPE)


def read_hermes(paths):
    maps=[]
    for path in paths:
        with fits.open(path, checksum=True) as hdus:
            headers=[h.header for h in hdus[1:]]
            if any(h["ORDERING"]!="RING" or h["COORDSYS"]!="G" for h in headers):
                raise ValueError(f"Unexpected sky convention in {path}")
            nside=headers[0]["NSIDE"]
            energies=(np.array([h["ENERGY"] for h in headers])*u.J).to_value(u.GeV)
            maps.append((nside,energies,np.stack([h.data.field(0) for h in hdus[1:]]).astype(float)))
    nside,energies,hi=maps[0]
    if maps[1][0]!=nside or not np.array_equal(energies,maps[1][1]):
        raise ValueError("Atomic and molecular neutrino map coordinates differ")
    if energies[0]>1e4 or energies[-1]<1e5:
        raise ValueError("Neutrino maps need to bracket the true-energy response range")
    return HEALPix(nside=nside,order="ring"),energies,hi+maps[1][2]


def hermes_importance(ra,dec,energy,models):
    gal=SkyCoord(ra=ra*u.rad,dec=dec*u.rad).galactic
    result={}
    for name,(grid,axis,values) in models.items():
        pix=grid.lonlat_to_healpix(gal.l,gal.b)
        high=np.clip(np.searchsorted(axis,energy),1,len(axis)-1)
        low=high-1
        a=np.log(energy/axis[low])/np.log(axis[high]/axis[low])
        lo,hi=values[low,pix],values[high,pix]
        rate=(1-a)*lo+a*hi
        positive=(lo>0)&(hi>0)
        rate[positive]=np.exp((1-a[positive])*np.log(lo[positive])+a[positive]*np.log(hi[positive]))
        result[name]=rate*(energy/1e4)**2.6
    return result


def forward(root,detector,maps,number,seed):
    rng=np.random.default_rng(seed)
    area=np.loadtxt(root/"irfs"/f"{detector}_effectiveArea.csv")
    rows=np.loadtxt(root/"irfs"/f"{detector}_smearing.csv")
    region=np.unique(rows[:,:4],axis=0)
    sums=np.zeros(len(region))
    eligible=region[(region[:,1]>RANGE[0])&(region[:,0]<RANGE[1])]
    area[:,0]=np.maximum(area[:,0],RANGE[0])
    area[:,1]=np.minimum(area[:,1],RANGE[1])
    lower,upper,j,weights=propose(area,eligible)
    selected=rng.choice(len(weights),number,p=weights/weights.sum())
    L,H=lower[selected],upper[selected]
    cand=j[selected]
    energy=(10**(-1.6*L[:,0])+rng.random(number)*(10**(-1.6*H[:,0])-10**(-1.6*L[:,0])))**(-1/1.6)
    dec=np.arcsin(rng.uniform(np.sin(np.deg2rad(L[:,1])),np.sin(np.deg2rad(H[:,1]))))
    ra=rng.uniform(0,2*np.pi,number)
    reco=np.full((number,3),np.nan)
    for k,bounds in enumerate(eligible):
        idx=np.flatnonzero(cand==k)
        if not len(idx):
            continue
        samples=rows[np.all(rows[:,:4]==bounds,axis=1)&(rows[:,10]>0)]
        if len(samples):
            assert abs(samples[:,10].sum()-1)<1e-6
            reco[idx]=sample_joint(samples,rng,len(idx))
    keep=np.all(np.isfinite(reco),axis=1)
    if keep.mean()<.98:
        raise ValueError(f"{detector} lacks response for {1-keep.mean():.1%} of accepted proposal")
    ra,dec,energy,reco=ra[keep],dec[keep],energy[keep],reco[keep]
    azimuth=rng.uniform(0,2*np.pi,len(ra))
    rec_ra,rec_dec=rotate(ra,dec,np.deg2rad(reco[:,1]),azimuth)
    indices=bins(rec_ra,rec_dec,reco[:,0],reco[:,2])
    indices_true=bins(ra,dec,reco[:,0],reco[:,2])
    g,pi,halo,kra,physical=maps
    pix=g.lonlat_to_healpix(ra*u.rad,dec*u.rad)
    e_ratio=(energy/1e4)**-.1
    imp={"pi0":pi[pix]*e_ratio,"nfw":halo[pix]*e_ratio,"isotropic":e_ratio}
    for name,(values,energies) in kra.items():
        e=np.clip(np.searchsorted(energies,energy,side="right")-1,0,len(energies)-1)
        imp[name]=values[pix,e]*(energy/1e4)**2.6
    if physical:
        imp.update(hermes_importance(ra,dec,energy,physical))
    all_reco={name:np.bincount(indices,value,minlength=int(np.prod(SHAPE))).reshape(SHAPE)
              for name,value in imp.items()}
    all_true={name:np.bincount(indices_true,value,minlength=int(np.prod(SHAPE))).reshape(SHAPE)
              for name,value in imp.items()}
    ess={name:float(value.sum()**2/(value@value)) for name,value in imp.items()}
    # RA-averaged isotropic truth remains RA-averaged through symmetric exposure
    # and response by construction. Remove finite proposal RA shot noise.
    for val in (all_reco,all_true):
        val["isotropic"]=np.broadcast_to(val["isotropic"].mean(axis=-1,keepdims=True),SHAPE).copy()
    rank=np.argsort(np.abs(np.rad2deg(dec)+.01))[:min(15000,len(dec)//20)]
    point=np.deg2rad(40.67)
    for name,width in (("ngc1068_point",0),("ngc1068_narrow",.08),("ngc1068_extended",3.0)):
        radius=np.deg2rad(width)*np.sqrt(-2*np.log(np.maximum(rng.random(len(rank)),1e-12)))
        if width==0:
            source_ra=np.full(len(rank),point)
            source_dec=np.full(len(rank),np.deg2rad(-.01))
        else:
            source_ra,source_dec=rotate(np.full(len(rank),point),np.full(len(rank),np.deg2rad(-.01)),
                                        radius,rng.uniform(0,2*np.pi,len(rank)))
        rr,dd=rotate(source_ra,source_dec,np.deg2rad(reco[rank,1]),azimuth[rank])
        ib=bins(rr,dd,reco[rank,0],reco[rank,2])
        ia=bins(source_ra,source_dec,reco[rank,0],reco[rank,2])
        for m,h in ((all_reco,ib),(all_true,ia)):
            m[name]=np.bincount(h,minlength=np.prod(SHAPE)).reshape(SHAPE)*len(ra)/len(rank)
        ess[name]=len(rank)
    info={"proposal_draws":number,"unsupported_draws":int((~keep).sum()),"importance_ess":ess,
          "actual_joint_cell_sample_correlation":np.corrcoef(reco.T).tolist()}
    factor=weights.sum()/number
    return ({k:v*factor for k,v in all_true.items()},
            {k:v*factor for k,v in all_reco.items()},info)


def sample_events(root):
    output=[]
    for file in sorted((root/"events").glob("*.csv")):
        data=np.loadtxt(file,usecols=(0,1,2,4,5,6,7))
        _,ids=np.unique(data[:,:3],axis=0,return_index=True)
        ee,ss,ra,dec=data[ids,3:].T
        ind=bins(np.deg2rad(ra),np.deg2rad(dec),ee,ss)
        uptime=np.loadtxt(root/"uptime"/file.name)
        seconds=float(np.diff(uptime,axis=1).sum()*86400)
        output.append((file.stem,file.stem.split("_")[0],seconds,np.bincount(ind,minlength=np.prod(SHAPE)).reshape(SHAPE)))
    return output


def background_scores(model, background):
    """Efficient score after projecting all RA-constant nuisance rates."""
    expectation=np.broadcast_to(background.mean(axis=-1,keepdims=True),background.shape)
    kept=expectation>0
    projected=model-model.mean(axis=-1,keepdims=True)
    projected=np.where(np.ptp(model,axis=-1,keepdims=True)==0,0,projected)
    weights=np.divide(projected,expectation,out=np.zeros_like(projected),where=kept)
    eff=np.sum(projected*weights)
    full=np.sum(np.divide(model*model,expectation,out=np.zeros_like(model),where=kept))
    return weights,float(eff),float(full)


def calibration(background, signal, weights, rng, steps=350):
    groups=np.flatnonzero(background.sum(axis=-1).ravel()>0)
    n=background.sum(axis=-1).ravel()[groups]
    coeff=weights.reshape(-1,N_RA)[groups]
    sn_group=signal.reshape(-1,N_RA)[groups]
    null=np.zeros(steps)
    injected=np.zeros(steps)
    for total,w,s in zip(n,coeff,sn_group):
        p=np.full(N_RA,1/N_RA)
        null+=rng.multinomial(int(total),p,size=steps)@w
        # Replace an isotropic component in each group. This is a
        # linear conditional injection at the preserved observed group size.
        anis=250*(s-s.mean())
        mix=p+anis/max(total,1)
        if mix.min()<0:
            mix=p+anis/max(total,-N_RA*min(anis)*1.01,1)
        injected+=rng.multinomial(int(total),mix,size=steps)@w
    return null,injected


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("cache","out"):p.add_argument(f"--{key}",required=True,type=Path)
    p.add_argument("--draws",type=int,default=500000)
    p.add_argument("--hermes",nargs=3,action="append",default=[],metavar=("NAME","HI_FITS","H2_FITS"))
    args=p.parse_args()
    physical={name:read_hermes((hi,h2)) for name,hi,h2 in args.hermes}
    if len(physical)!=len(args.hermes) or set(physical)&set(MODELS):
        raise ValueError("Choose unique names for the additional physical templates")
    root=args.cache/"dr2"
    pi=np.load(args.cache/"icecube2023/Public_Release/MainResult/Fermi-LAT_pi0_map.npy")
    grid=HEALPix(nside=int(np.sqrt(pi.size/12)),order="ring",frame="icrs")
    icrs=grid.healpix_to_skycoord(np.arange(grid.npix))
    gal=icrs.galactic
    halo=decay_column(np.cos(gal.l.rad)*np.cos(gal.b.rad),"nfw")
    kra={}
    for name in ("kra5","kra50"):
        a,e=load_kra(args.cache/"kra"/f"KRA-gamma_{name[3:]}PeV_maps_energies.tuple.npy",name)
        use=(e>=8000)&(e<=130000)
        kra[name]=(a[:,use].copy(),e[use])
        del a
    seasons=sample_events(root)
    details={}
    true,reco={},{}
    for i,d in enumerate(DETECTORS):
        true[d],reco[d],details[d]=forward(root,d,(grid,pi,halo,kra,physical),args.draws,7109+i)
        print(d,details[d]["unsupported_draws"],flush=True)
    bkg=np.stack([row[3] for row in seasons])
    result={"evidence_type":"public DR2 detector-response and conditional RA score calibration",
        "true_neutrino_energy_GeV":[1e4,1e5],"binned_grid":list(SHAPE),"seasons":len(seasons),
        "included_events":int(bkg.sum()),"response":details,"template_metrics":{}}
    mode={}
    rng=np.random.default_rng(27158)
    out=args.out
    out.mkdir(parents=True,exist_ok=True)
    template_signals={}
    for model in (*MODELS,*physical):
        def season_maps(bank):
            raw=np.stack([bank[d][model]*dt for _,d,dt,_ in seasons])
            return raw/raw.sum()
        actual=season_maps(reco)
        ideal=season_maps(true)
        # Fold configuration weights using matched area-prior normalization.
        # The actual norm here is conditional on the proposed acceptance counts.
        signal=actual
        w,f,full=background_scores(signal,bkg)
        _, f_true,full_true=background_scores(ideal,bkg)
        observed=float(np.sum(bkg*w))
        mode[model]=w*np.sqrt(np.broadcast_to(bkg.mean(axis=-1,keepdims=True),bkg.shape))
        result["template_metrics"][model]={"effective_information_per_added_event_squared":f,
            "ra_identifiable_fraction_reco":f/full if full else 0.0,
            "ra_identifiable_fraction_true_direction":f_true/full_true if full_true else 0.0,
            "expected_events_for_local_unit_signal_to_noise":float(1/np.sqrt(f)) if f else None,
            "observed_unadjusted_score_as_local_z":observed/np.sqrt(f) if f else None}
        template_signals[model]=actual
    for model in ("pi0","kra5","nfw"):
        w,*_=background_scores(template_signals[model],bkg)
        null,inj=calibration(bkg,template_signals[model],w,rng)
        cut=np.quantile(null,.95,method="higher")
        # Separate null sample for the calibrated false-positive diagnostic.
        check,_=calibration(bkg,template_signals[model],w,rng)
        result["template_metrics"][model]["holdout_null_rejection_fraction"]=float(np.mean(check>cut))
        result["template_metrics"][model]["conditional_250_event_injection_rejection_fraction"]=float(np.mean(inj>cut))
    keys=["pi0","kra5","kra50","nfw",*physical]
    vals=np.stack([mode[k].ravel() for k in keys])
    length=np.linalg.norm(vals,axis=1)
    result["projected_cosines"]={"labels":keys,"matrix":((vals@vals.T)/np.outer(length,length)).tolist()}
    point,narrow,extended=[template_signals[f"ngc1068_{k}"] for k in ("point","narrow","extended")]
    result["gaussian_extended_validation"]={"l1_point_vs_0p08deg":float(np.abs(point-narrow).sum()),
        "l1_point_vs_3deg":float(np.abs(point-extended).sum()),
        "qualification":"Common local declination-selected response draws, uniform position angle, 5-degree RA bins. This is a shape check; the public NGC 1068 unbinned likelihood is validated separately."}
    result["limitations"]="Binned conditional signal-score benchmark. Empirical group totals fix the RA-invariant background. Azimuth symmetry and piecewise response interpolation are assumptions. Finite response Monte Carlo, resolution and conditional-injection clipping limit diffuse flux inference."
    if physical:
        result["physical_template_convention"]=(
            "Shape-only use of the summed HERMES hadronic neutrino templates. "
            "A spatially and spectrally constant conversion to muon flavor cancels in the normalized score. "
            "Energy-dependent flavor mixing is outside this comparison."
        )
    (out/"dr2_reconstructed_response.json").write_text(json.dumps(result,indent=2)+"\n")
    plot_response(result, out)


def plot_response(result, out):
    keys=result["projected_cosines"]["labels"]
    fig,axes=plt.subplots(1,2,figsize=(8.8,3.7),layout="constrained")
    order=("pi0","kra5","kra50","nfw","isotropic")
    x=np.arange(len(order))
    for offset,name,key,col in ((-.16,"True direction","ra_identifiable_fraction_true_direction","#437b9b"),
                                 (.16,"Reconstructed","ra_identifiable_fraction_reco","#95704d")):
        axes[0].bar(x+offset,[result["template_metrics"][k][key] for k in order],width=.29,label=name,color=col)
    axes[0].set(xticks=x,xticklabels=order,ylabel="Retained local Fisher fraction",ylim=(0,1))
    axes[0].legend(frameon=False,fontsize=8)
    img=axes[1].imshow(result["projected_cosines"]["matrix"],vmin=-1,vmax=1,cmap="PuOr_r")
    labels=[k.replace("dragon_","DRAGON ") for k in keys]
    axes[1].set(xticks=np.arange(len(keys)),xticklabels=labels,
                yticks=np.arange(len(keys)),yticklabels=labels,
                title="Reconstructed projected cosine")
    axes[1].tick_params(axis="x",labelrotation=35,labelsize=8)
    axes[1].tick_params(axis="y",labelsize=8)
    fig.colorbar(img,ax=axes[1],shrink=.8)
    fig.savefig(out/"dr2_reconstructed_response.pdf")


if __name__=="__main__":
    main()
