"""Paired graph and conventional comparisons across unseen physical skies."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter
from scipy.stats import norm

from residual_sky.graph_methods import bilinear, graph_ridge, spectral_filters
from residual_sky.identifiability import nuisance_basis, perpendicular, poisson_kl
from residual_sky.tomography import laplacian, spherical_edges
from tracer_graph_cycle2 import sky_xy

LABELS=("baseline","source","transport","leptonic","halo","foreground","mixed")
METHODS=("v1_roughness","v2_multiscale","v3_graph_bank","v4_local_projected",
         "v5_cross_split","angular_power","ordinary_smoothing_bank","template_bank","oracle")
METHOD_LABELS=("V1 roughness","V2 spectral","V3 graph bank","V4 localized",
               "V5 split","Angular power","Smooth bank","Template bank","Oracle")
COMPONENTS=("HADRONIC_HI","HADRONIC_H2","INVERSE_COMPTON","BREMSSTRAHLUNG",
            "ISOTROPIC","BIPOLAR_BASIS","CATALOG_POINT","CATALOG_EXTENDED")
COLORS=("#365976","#498785","#11644f","#a05a49","#886f9c","#575957","#a37823","#202d3c","#b33c25")


def coarsen(array,stride):
    shape=array.shape
    return array.reshape(*shape[:-2],shape[-2]//stride,stride,shape[-1]//stride,stride).sum(axis=(-3,-1))


def setup(atlas,graph,stride):
    with fits.open(atlas) as h:
        model=np.stack([h[name].data for name in COMPONENTS]).astype(float)
    model=model.reshape(8,4,4,24,180).sum(axis=2)
    model=coarsen(model,stride)
    geometry=np.load(graph/"graph_covariates.npz")
    real={key:coarsen(geometry[key].reshape(24,180),stride)/(stride**2)
          for key in ("lon","lat","hi","co","dust","catalog_density","nfw","einasto","burkert")}
    lon,lat=real["lon"],real["lat"]
    i,j,separation=spherical_edges(sky_xy(lon.ravel(),lat.ravel()),np.deg2rad(2.14*stride))
    angle=np.rad2deg(separation)
    gas=np.stack((np.log(real["hi"]/1e20),np.arcsinh(real["co"]/2))).reshape(2,-1)
    w=np.exp(-.5*(angle/(1.15*stride))**2)
    angular=laplacian(lon.size,i,j,w)
    physical=laplacian(lon.size,i,j,w*(.015+.985*np.exp(-.5*((gas[0,i]-gas[0,j])/.35)**2))
                      *(.015+.985*np.exp(-.5*((gas[1,i]-gas[1,j])/.7)**2)))
    return model,real,angular,physical


def unit(scales):
    values=np.asarray(scales,dtype=float)
    return values / values.sum()


def source_field(rng,sky,phase):
    density=sky["catalog_density"]+.035*np.exp(-np.abs(sky["lat"])/3)
    if phase=="held_out":
        density=.68*density+.16*np.exp(-np.abs(sky["lat"])/1.7)*np.exp(-((sky["lon"]+30)/42)**2)
    n=rng.integers(32,125)
    positions=rng.choice(density.size,n,p=unit(density.ravel()))
    return np.bincount(positions,weights=rng.lognormal(0,1.15 if phase=="held_out" else .95,n),
                       minlength=density.size).reshape(density.shape)


def novelty(rng,label,model,sky,phase):
    e=np.array([5.62,17.78,56.2,177.8])
    responsed=np.array([.42,.25,.16,.10])*rng.uniform(.8,1.25)
    hi_h2=model[0]+model[1]
    longitude,latitude=sky["lon"],sky["lat"]
    if label in ("source","leptonic"):
        field=source_field(rng,sky,phase)
        index=rng.uniform(2.1,2.7)
        if label=="leptonic":
            index=rng.uniform(1.8,2.45)
        scale=1.8 if label=="leptonic" else .62
        spatial=np.stack([gaussian_filter(field,np.hypot(r,scale*(t/10)**-.18),mode="constant")
                          for t,r in zip(e,responsed)])
        if label=="leptonic":
            spatial+=.35*np.stack([gaussian_filter(field,1.8,mode="constant")]*4)
        signal=spatial*(e[:,None,None]/10)**(1-index)
    elif label in ("transport","foreground"):
        center=rng.uniform(-62,62)
        width=rng.uniform(11,31)
        phase_shift=rng.uniform(-.25,.25)
        w=np.exp(-.5*((longitude-center)/width)**2)*np.exp(-np.abs(latitude)/6)
        if label=="foreground":
            field=gaussian_filter(rng.normal(size=longitude.shape),(1.1,3.4),mode="reflect")
            field=.7+.24*field/max(field.std(),1e-6)
            w=np.maximum(field,0.1)*w
            phase_shift+=rng.uniform(-.12,.12)
        signal=hi_h2*w*(e[:,None,None]/10)**phase_shift
        signal=np.stack([gaussian_filter(t,s,mode="nearest") for t,s in zip(signal,responsed)])
    elif label=="halo":
        field=sky[rng.choice(["nfw","einasto","burkert"])]
        tilt=rng.uniform(1.9,2.55)
        signal=np.stack([gaussian_filter(field,r+.25,mode="nearest") for r in responsed])
        signal*=np.exp(-e[:,None,None]/rng.uniform(70,290))*(e[:,None,None]/10)**(1-tilt)
    elif label=="mixed":
        weight=rng.uniform(.28,.72)
        signal=weight*novelty(rng,"source",model,sky,phase)+(1-weight)*novelty(rng,"transport",model,sky,phase)
    else:
        return np.zeros_like(model[0])
    return unit(signal)


def nuisance(rng,model,phase):
    e=np.array([5.62,17.78,56.2,177.8])
    amplitude=rng.lognormal(0,[.08,.10,.10,.10,.06,.17,.1,.19])
    slope=rng.normal(0,[.035,.035,.035,.05,.03,.06,.025,.06])
    stochastic=model*amplitude[:,None,None,None]*(e[None,:,None,None]/10)**slope[:,None,None,None]
    scale=(1.25,3.5) if phase=="held_out" else (1.5,2.9)
    field=gaussian_filter(rng.normal(size=model.shape[-2:]),scale,mode="reflect")
    field/=max(field.std(),1e-6)
    return stochastic.sum(axis=0)+(stochastic[0]+stochastic[1])*np.clip(.07*field,-.3,.3)


def bank_samples(model,sky):
    rng=np.random.default_rng(12803)
    bank=[]
    for label in LABELS[1:]:
        # All templates are frozen independent morphological draws from development physics.
        bank.extend(novelty(rng,label,model,sky,"development") for _ in range(9))
    return np.stack(bank)


def standardize_bank(bank,weight,basis):
    values=perpendicular((bank/weight.reshape(bank.shape[1:])).reshape(len(bank),-1),basis)
    return values/np.maximum(np.linalg.norm(values,axis=1)[:,None],1e-10)


def plan(model,sky,ang,graph,config):
    dims=model.shape[1:]
    mu=model.sum(axis=0)
    weight=np.sqrt(mu.ravel())
    energy=np.repeat(np.log(np.array([5.62,17.78,56.2,177.8])/10),dims[1]*dims[2])
    deriv=model.reshape(len(model),-1).T/weight[:,None]
    basis=nuisance_basis(np.column_stack((deriv,deriv*energy[:,None])))
    bank=bank_samples(model,sky)
    physical=graph_ridge(graph,bank.reshape(len(bank),4,-1),config["ridge_strength"]).reshape(bank.shape)
    ordinary=graph_ridge(ang,bank.reshape(len(bank),4,-1),config["ridge_strength"]).reshape(bank.shape)
    banks=[standardize_bank(b,weight,basis) for b in (bank,ordinary,physical)]
    tiles=np.stack([((sky["lon"]>=low)&(sky["lon"]<low+45)).ravel() for low in (-90,-45,0,45)])
    return mu,weight,basis,banks,tiles


def create_group(rng,label,count,model,sky,phase,fraction):
    shape=(count,*model.shape[1:])
    a,b,signals=(np.empty(shape) for _ in range(3))
    for index in range(count):
        alt=novelty(rng,label,model,sky,phase)
        amplitude=fraction*rng.uniform(.65,1.35)
        mean=nuisance(rng,model,phase)+model.sum()*amplitude*alt
        a[index]=rng.poisson(mean/2)
        b[index]=rng.poisson(mean/2)
        signals[index]=alt
    return a,b,signals


def characterize(a,b,truth,planner,graph,angular,steps):
    mu,w,basis,banks,tiles=planner
    n,nband,ny,nx=a.shape
    diff=(a+b-mu).reshape(n,-1)/w
    projected=perpendicular(diff,basis)
    spatial=projected.reshape(n*nband,-1)
    u=perpendicular((2*a-mu).reshape(n,-1)/w,basis).reshape(n*nband,-1)
    v=perpendicular((2*b-mu).reshape(n,-1)/w,basis).reshape(n*nband,-1)
    rough=bilinear(spatial,graph,spatial).reshape(n,nband)
    xs=bilinear(u,graph,v).reshape(n,nband)
    low,band=spectral_filters(graph,spatial,steps)
    low_e=np.sum(low**2,axis=1).reshape(n,nband)
    bp_e=np.sum(band**2,axis=1).reshape(n,nband)
    # Square-window low angular frequencies are a conventional descriptive comparison.
    ft=np.fft.rfft2(spatial.reshape(n,nband,ny,nx),axes=(-2,-1),norm="ortho")
    angular_energy=(np.abs(ft[:,:,:3,:7])**2).sum(axis=(2,3))
    localized=np.square(low)@tiles.T
    local=localized.reshape(n,nband,-1).sum(axis=1)
    def scores(x):
        similarity=projected@x.T
        return similarity.reshape(n,len(LABELS)-1,-1).max(axis=2)
    raw,smoothed,regularized=[scores(bank) for bank in banks]
    if np.any(truth):
        exact=perpendicular(truth.reshape(n,-1)/w,basis)
        exact=np.sum(projected*exact,axis=1)/np.maximum(np.linalg.norm(exact,axis=1),1e-12)
    else:
        # Same number of null oracle tests. A fixed arbitrary template avoids
        # using an exact alternative morphology to tune the ordinary bank.
        exact=projected@banks[0][0]
    stats=np.column_stack((rough.sum(axis=1),(low_e+bp_e).sum(axis=1),regularized.max(axis=1),
                           local.max(axis=1),xs.sum(axis=1),angular_energy.sum(axis=1),
                           smoothed.max(axis=1),raw.max(axis=1),exact))
    graph_features=np.column_stack((rough,xs,low_e,bp_e,local))
    return {"stat":stats,"graph":graph_features,"bank":np.column_stack((raw,smoothed)),
            "combined":np.column_stack((raw,smoothed,regularized,graph_features))}


def campaign(config,phase,model,sky,angular,graph,planner):
    spec=config[phase]
    rng=np.random.default_rng(spec["seed"])
    outputs={}
    for label in LABELS:
        a,b,truth=create_group(rng,label,spec["n_per_class"],model,sky,phase,config["nominal_signal_fraction"])
        outputs[label]=characterize(a,b,truth,planner,graph,angular,config["spectral_steps"])
        print(f"{phase} {label} {spec['n_per_class']}",flush=True)
    return outputs


def lda(development,key):
    samples=np.concatenate([development[k][key] for k in LABELS])
    center,spread=samples.mean(axis=0),samples.std(axis=0)
    spread=np.maximum(spread,1e-8)
    x=[(development[k][key]-center)/spread for k in LABELS]
    vector=np.stack([a.mean(axis=0) for a in x])
    leftovers=np.concatenate([a-m for a,m in zip(x,vector)])
    cov=np.cov(leftovers,rowvar=False)
    inv=np.linalg.inv(.8*cov+.2*np.eye(len(center)))
    weights=vector@inv
    bias=.5*np.sum(weights*vector,axis=1)
    return lambda sample: ((sample-center)/spread)@weights.T-bias


def assignments(scores,limit):
    sorted_=np.sort(scores,axis=1)
    certainty=sorted_[:,-1]-sorted_[:,-2]
    labels=np.argmax(scores,axis=1)
    return np.where(certainty<limit,len(LABELS),labels),certainty


def classify(dev,val,final,detect):
    result={}
    for feature in ("bank","graph","combined"):
        apply=lda(dev,feature)
        margins=[]
        for index,label in enumerate(LABELS):
            guessed,margin=assignments(apply(val[label][feature]),0)
            margins.extend(margin[guessed==index])
        threshold=np.quantile(margins,.15)
        unconditional=[]
        conditional=[]
        for label in LABELS:
            predictions,_=assignments(apply(final[label][feature]),threshold)
            unconditional.append(np.bincount(predictions,minlength=len(LABELS)+1))
            conditional.append(np.bincount(predictions[detect[label]],minlength=len(LABELS)+1))
        u,c=np.stack(unconditional),np.stack(conditional)
        result[feature]={"confidence_margin_validation_p15":float(threshold),
                         "unconditional":u.tolist(),"detected_only":c.tolist(),
                         "unconditional_balanced_accuracy":float(np.mean(np.diag(u)/u.sum(axis=1))),
                         "detected_only_balanced_accuracy_over_nonempty":float(np.mean(
                               (np.diag(c)/np.maximum(c.sum(axis=1),1))[c.sum(axis=1)>0]))}
    return result


def detection(val,test,alpha):
    cutoff=np.quantile(val["baseline"]["stat"],1-alpha,axis=0,method="higher")
    decisions={label:test[label]["stat"]>cutoff for label in LABELS}
    measures={}
    for label,wins in decisions.items():
        delta=wins.astype(float)-wins[:,[METHODS.index("template_bank")]]
        errors=delta.std(axis=0,ddof=1)/np.sqrt(len(wins))
        p=wins.mean(axis=0)
        n=len(wins)
        z=norm.ppf(.975)
        goal=1+z*z/n
        mid=(p+z*z/(2*n))/goal
        half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/goal
        measures[label]={"fractions":p.tolist(),"wilson_interval":np.column_stack((mid-half,mid+half)).tolist(),
                         "paired_difference_vs_template_bank":delta.mean(axis=0).tolist(),
                         "paired_normal_ci95":np.column_stack((delta.mean(axis=0)-z*errors,
                                                              delta.mean(axis=0)+z*errors)).tolist()}
    return measures,{l:d[:,METHODS.index("template_bank")] for l,d in decisions.items()},cutoff.tolist()


def figure(path,result):
    which=("source","transport","leptonic","halo","foreground","mixed")
    fig,ax=plt.subplots(figsize=(10,4.5),layout="constrained")
    x=np.arange(len(which))
    for j,(name,color) in enumerate(zip(METHOD_LABELS,COLORS)):
        y=np.array([result["detection"][key]["fractions"][j] for key in which])
        bounds=np.array([result["detection"][key]["wilson_interval"][j] for key in which])
        ax.errorbar(x+(j-4)*.085,y,yerr=[y-bounds[:,0],bounds[:,1]-y],
                    fmt="o",ms=3,label=name,capsize=2,color=color)
    ax.axhline(.05,color="#777777",linestyle="--")
    ax.set(xticks=x,xticklabels=[s.capitalize() for s in which],ylabel="Held-out rejection fraction",
           ylim=(0,1.025))
    ax.legend(frameon=False,ncol=3,loc="upper center",bbox_to_anchor=(.5,-.12))
    fig.savefig(path/"held_out_detection.pdf")
    plt.close(fig)
    labels=[l.capitalize() for l in LABELS]
    fig,axes=plt.subplots(1,3,figsize=(11.6,4.5),layout="constrained")
    for axis,(key,row) in zip(axes,result["classifications"].items()):
        mat=np.asarray(row["unconditional"])
        accuracy=mat/mat.sum(axis=1)[:,None]
        image=axis.imshow(accuracy,origin="upper",vmin=0,vmax=1,cmap="Blues")
        axis.set(xticks=np.arange(len(labels)+1),xticklabels=[*labels,"Inconclusive"],
                 yticks=np.arange(len(labels)),yticklabels=labels,title=key.capitalize())
        axis.tick_params(axis="x",labelrotation=48)
        for i,j in np.ndindex(accuracy.shape):
            if accuracy[i,j]>=.05:
                axis.text(j,i,f"{accuracy[i,j]:.2f}",ha="center",va="center",fontsize=6,
                          c="white" if accuracy[i,j]>.57 else "#1a242d")
    axes[0].set_ylabel("Injected class")
    fig.colorbar(image,ax=axes,shrink=.7,label="Fraction of injected class")
    fig.savefig(path/"held_out_classification.pdf")
    plt.close(fig)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("config","atlas","graphs","out"):
        ap.add_argument(f"--{name}",type=Path,required=True)
    args=ap.parse_args()
    c=json.loads(args.config.read_text())
    args.out.mkdir(parents=True,exist_ok=True)
    m,s,a,g=setup(args.atlas,args.graphs,c["simulation_roi_stride"])
    p=plan(m,s,a,g,c)
    # Development and validation distributions never use held-out draws.
    runs=[campaign(c,phase,m,s,a,g,p) for phase in ("development","validation","held_out")]
    power,passed,cutoff=detection(runs[1],runs[2],c["max_background_false_positive"])
    result={"evidence_type":"simulations anchored to archival LAT folded component counts",
            "config":c,"class_order":list(LABELS),"method_order":list(METHODS),
            "baseline_reference_expected_counts":float(m.sum()),"nuisance_rank":p[2].shape[1],
            "null_validation_cutoffs":cutoff,"detection":power,
            "classifications":classify(*runs,passed),
            "exact_twin_kl":poisson_kl(m.sum(axis=0),m.sum(axis=0)),
            "qualification":"Independent physical skies and Poisson time splits; local nuisance projection about a fitted reference; approximate signal PSFs. Oracle has the injected shape; other methods use fixed independent training banks."}
    (args.out/"graph_cycle2.json").write_text(json.dumps(result,indent=2)+"\n")
    figure(args.out,result)


if __name__=="__main__":
    main()
