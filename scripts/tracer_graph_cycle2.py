"""Build real Galactic gas graphs and longitude-shift controls on the LAT grid."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
from scipy import sparse
from scipy.ndimage import gaussian_filter
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh

from residual_sky.halo import decay_column
from residual_sky.tomography import laplacian, spherical_edges
from tracer_graph import aggregate


SHIFTS=(-133,-87,-51,-29,33,55,91,137)


def tracers(cache):
    nside=64

    def read(file,ext,field,explicit=None):
        with fits.open(file,memmap=True) as h:
            tab=h[ext]
            return aggregate(tab.data[field].ravel(),tab.header["NSIDE"],tab.header["ORDERING"],
                             nside,tab.data[explicit] if explicit else None)
    hi=read(cache/"gas"/"NHI_HPX.fits",1,"NHI","HPXINDEX")
    co=read(cache/"planck"/"COM_CompMap_CO-commander_0256_R2.00.fits","COMP-MAP-co10","I_ML")
    with fits.open(cache/"planck"/"COM_CompMap_dust-commander_0256_R2.00.fits") as h:
        available={table.name:table.columns.names for table in h[1:]}
        dust_name=next(k for k,v in available.items() if "I_ML" in v)
    dust=read(cache/"planck"/"COM_CompMap_dust-commander_0256_R2.00.fits",dust_name,"I_ML")
    return HEALPix(nside=nside,order="nested"), (hi,co,dust)


def control_match(w, goal, i, j, bins, n, iterations=240):
    """Rake degree and distance-bin totals, retaining all candidate edges."""
    degree=lambda v: np.bincount(np.r_[i,j],np.r_[v,v],minlength=n)
    target_degree=degree(goal)
    target_radius=np.bincount(bins,goal)
    weights=w*(goal.sum()/w.sum())
    for _ in range(iterations):
        balance=np.sqrt(target_degree/degree(weights))
        weights*=balance[i]*balance[j]
        radius=np.bincount(bins,weights)
        weights*=np.divide(target_radius,radius,out=np.ones_like(radius),where=radius>0)[bins]
    return weights


def sky_xy(l,b):
    lr,br=np.deg2rad(l),np.deg2rad(b)
    return np.column_stack((np.cos(lr)*np.cos(br),np.sin(lr)*np.cos(br),np.sin(br)))


def run(cache,out,catalog):
    hp,maps=tracers(cache)
    x,y=np.meshgrid(89.5-np.arange(180),np.arange(24)-11.5)
    longitude,latitude=x.ravel(),y.ravel()
    n=longitude.size
    i,j,separation=spherical_edges(sky_xy(longitude,latitude),np.deg2rad(2.14))
    degrees=np.rad2deg(separation)
    radius_band=np.digitize(degrees,[1.05,1.6,2.05])
    base=np.exp(-0.5*(degrees/1.15)**2)

    def sampled(shift):
        sampled=[]
        for image in maps:
            values=hp.interpolate_bilinear_lonlat(((longitude+shift)%360)*u.deg,latitude*u.deg,image)
            if not np.all(np.isfinite(values)):
                raise ValueError("Missing tracer in observed grid")
            sampled.append(values)
        return sampled

    hi,co,dust=sampled(0)
    if np.any(hi<=0):
        raise ValueError("HI column must be positive")
    dust_scale=np.nanmedian(np.abs(dust))+1e-25

    def affinity(values,width):
        return .015+.985*np.exp(-.5*((values[i]-values[j])/width)**2)

    def gas_weights(atom,mol):
        return base*affinity(np.log(atom/1e20),.35)*affinity(np.arcsinh(mol/2),.7)

    catalog_grid=np.zeros_like(x)
    if catalog:
        records=json.loads(catalog.read_text())
        for source in records:
            a,b=source["longitude_deg"],source["latitude_deg"]
            if -90<=a<90 and -12<=b<12:
                catalog_grid[int(b+12),int(90-a)]+=1
    density=gaussian_filter(catalog_grid,2).ravel()
    halos={p:decay_column(sky_xy(longitude,latitude)[:,0],p) for p in ("nfw","einasto","burkert")}
    joint=gas_weights(hi,co)
    weights={"angular":base,"atomic":base*affinity(np.log(hi/1e20),.35),
             "molecular":base*affinity(np.arcsinh(co/2),.7),
             "dust":base*affinity(np.arcsinh(dust/dust_scale),.45),
             "joint_gas":joint,
             "effective_total":base*affinity(np.log((hi+2*1.5e20*np.maximum(co,0))/1e20),.45),
             "high_xco":base*affinity(np.log((hi+2*3e20*np.maximum(co,0))/1e20),.45),
             "catalog_density":base*affinity(np.log1p(density*12),.18)}
    for family,values in halos.items():
        weights[family]=base*affinity(np.log(values),.22)
    for shift in SHIFTS:
        sh_hi,sh_co,_=sampled(shift)
        weights[f"shift_{shift:+d}"]=control_match(gas_weights(sh_hi,sh_co),joint,i,j,radius_band,n)
    arrays={"hi":hi,"co":co,"dust":dust,"catalog_density":density,
            "lon":longitude,"lat":latitude,"first":i,"second":j,"angle_deg":degrees,**halos}
    out.mkdir(parents=True,exist_ok=True)
    report={"nodes":n,"edges":len(i),"grid":"Galactic CAR, one degree, 180 x 24",
            "longitude_controls_deg":list(SHIFTS),"graphs":{}}
    goal=np.bincount(np.r_[i,j],np.r_[joint,joint],minlength=n)
    for name,w in weights.items():
        l=laplacian(n,i,j,w)
        sparse.save_npz(out/f"graph_{name}.npz",l)
        degree=np.bincount(np.r_[i,j],np.r_[w,w],minlength=n)*joint.sum()/w.sum()
        report["graphs"][name]={"components":int(connected_components(l,directed=False)[0]),
          "weight_sum_before_trace_normalization":float(w.sum()),"effective_edge_count":float(w.sum()**2/(w@w)),
          "mean_angular_distance_deg":float(w@degrees/w.sum()),
          "relative_matched_degree_rms":float(np.sqrt(np.mean(((degree-goal)/goal)**2))),
          "distance_bin_weight_fractions":(np.bincount(radius_band,w)/w.sum()).tolist()}
    l=sparse.load_npz(out/"graph_joint_gas.npz")
    ev,phi=eigsh(l/l.diagonal().mean(),k=5,which="SM",tol=1e-7,v0=np.random.default_rng(702).normal(size=n))
    order=np.argsort(ev)
    report["joint_low_modes_eigenvalues"] = ev[order].tolist()
    arrays["joint_low_modes"]=phi[:,order]
    np.savez_compressed(out/"graph_covariates.npz",**arrays)
    (out/"graph_geometry.json").write_text(json.dumps(report,indent=2)+"\n")

    fig,axes=plt.subplots(3,2,figsize=(9.5,5.8),layout="constrained")
    fields=(np.log10(hi),np.arcsinh(co/2),np.arcsinh(dust/dust_scale),l.diagonal()/l.diagonal().mean(),
            phi[:,order[1]],phi[:,order[2]])
    labels=("log₁₀ H I column [cm⁻²]","asinh(CO / 2 K km s⁻¹)","asinh(dust / median scale)",
            "Gas graph degree / mean","First nonconstant mode","Second nonconstant mode")
    for k,(ax,values,label) in enumerate(zip(axes.flat,fields,labels)):
        vmax=np.max(np.abs(values)) if k>=4 else np.quantile(values,.995)
        vmin=-vmax if k>=4 else np.quantile(values,.005)
        im=ax.imshow(values.reshape(x.shape),extent=(90,-90,-12,12),origin="lower",aspect="auto",
                     cmap="PuOr" if k>=4 else "viridis",vmin=vmin,vmax=vmax)
        fig.colorbar(im,ax=ax,shrink=.9)
        ax.set_title(label)
        ax.set(xticks=[60,0,-60],yticks=[-10,0,10])
        if k%2==0:
            ax.set_ylabel("Galactic latitude [deg]")
        if k>=4:
            ax.set_xlabel("Galactic longitude [deg]")
    fig.savefig(out/"gas_graph_topology.pdf")
    plt.close(fig)
    print(f"{n} nodes, {len(i)} edges, {len(weights)} graphs",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--catalog",type=Path)
    a=p.parse_args()
    run(a.cache,a.out,a.catalog)


if __name__=="__main__":
    main()
