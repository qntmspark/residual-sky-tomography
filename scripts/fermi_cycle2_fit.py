"""Fit detector-count templates and export Galactic residual maps and covariance."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm, TwoSlopeNorm
import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import binary_dilation

from fermi_cycle2_fold import COMMON
from fermi_cycle2_models import GROUPS, FAMILIES
from residual_sky.identifiability import fit_components, nuisance_basis, perpendicular, poisson_kl
from residual_sky.residuals import poisson_residuals

DISPLAY_BANDS = ((0,4),(4,8),(8,12),(12,16))


def coord(hdu):
    return WCS(hdu.header,naxis=2)


def grid(hdu):
    height,width=hdu.data.shape[-2:]
    yy,xx=np.mgrid[:height,:width]
    return coord(hdu).pixel_to_world(xx,yy)


def open_inputs(observation, results, family):
    with fits.open(observation/"counts.fits") as h:
        counts=h[0].data.astype(np.int32)
        native=h[0].header.copy()
        bounds=h["EBOUNDS"].copy()
        gtis=h["GTI"].copy()
        centers=grid(h[0])
    exposure_file=observation/"exposure.fits"
    with fits.open(exposure_file) as e:
        x,y=coord(e[0]).world_to_pixel(centers)
        np.testing.assert_allclose(x,np.rint(x),atol=1e-6,rtol=0)
        np.testing.assert_allclose(y,np.rint(y),atol=1e-6,rtol=0)
        energies=e["ENERGIES"]
        ev=(energies.data.field(0)*u.Unit(energies.columns[0].unit or "MeV")).to_value(u.MeV)
        lohi=np.column_stack((bounds.data["E_MIN"],bounds.data["E_MAX"]))*u.Unit(bounds.columns["E_MIN"].unit)
        middle=np.sqrt(lohi.to_value(u.MeV).prod(axis=1))
        hi=np.searchsorted(ev,middle)
        assert min(hi)>0 and max(hi)<len(ev)
        eta=((np.log(middle)-np.log(ev[hi-1]))/(np.log(ev[hi])-np.log(ev[hi-1])))[:,None,None]
        values=e[0].data[:,np.rint(y).astype(int),np.rint(x).astype(int)]
        exposure=((1-eta)*values[hi-1]+eta*values[hi]).astype(np.float32)
    tags=[*GROUPS,*COMMON]
    templates=[]
    for name in tags:
        group=f"{family}_{name}" if name in GROUPS else name
        file=results/group/"prediction.fits"
        with fits.open(file) as h:
            assert h[0].data.shape==counts.shape, file
            assert np.max(centers.separation(grid(h[0])).arcsec)<1e-5, file
            if "EBOUNDS" in h:
                np.testing.assert_allclose(h["EBOUNDS"].data["E_MIN"],bounds.data["E_MIN"],rtol=2e-6)
                np.testing.assert_allclose(h["EBOUNDS"].data["E_MAX"],bounds.data["E_MAX"],rtol=2e-6)
            templates.append(h[0].data.astype(float))
    return counts,np.stack(templates,axis=-1),tags,native,bounds,gtis,exposure


def fit_view(counts, templates, mask):
    fit=fit_components(counts[mask],templates[mask])
    model=templates@fit.scale
    return fit,model


def common_mask(templates,labels):
    points=templates[...,labels.index("catalog_point")]+templates[...,labels.index("catalog_extended")]
    fraction=points[:12].sum(axis=0)/templates[:12].sum(axis=(0,3))
    veto=binary_dilation(fraction>0.60)
    return np.broadcast_to(~veto,templates.shape[:-1]).copy()


def summarize(fit,tags,counts,model,mask):
    r=poisson_residuals(counts,model,mask)
    return {"components": list(tags), "scales": fit.scale.tolist(),
            "active": fit.active.tolist(), "active_fisher_rank":fit.rank,
            "conditional_active_fisher_covariance":fit.conditional_covariance.tolist(),
            "negative_log_likelihood_up_to_data_constant":fit.negative_log_likelihood,
            "pearson_rms_in_selected_voxels":float(np.sqrt(np.mean(r["pearson"][mask]**2))),
            "poisson_deviance_in_selected_voxels":float(np.sum(r["deviance"][mask]**2)),
            "observed_counts_in_mask":int(counts[mask].sum()),
            "predicted_counts_in_mask":float(model[mask].sum()),
            "nominal_component_counts_in_mask":{},
            "predicted_counts_by_band":[float(model[l:h].sum()) for l,h in DISPLAY_BANDS],
            "observed_counts_by_band":[int(counts[l:h].sum()) for l,h in DISPLAY_BANDS],
            "max_projected_gradient":fit.kkt_error}


def write_atlas(outfile,counts,templates,model,tags,native,bounds,gti,exposure,mask,fit,family):
    header=coord(fits.PrimaryHDU(counts,native)).to_header()
    header["BUNIT"]="count"
    header["IRF"]="P8R3_SOURCE_V3"
    header["FAMILY"]=family
    header["EVDISP"]=2
    header["COMMENT"]="Counts and predictions share the EBOUNDS energy grid (reconstructed energy)."
    residual=poisson_residuals(counts,model)
    output=[fits.PrimaryHDU(counts.astype(np.int32),header=header)]
    output[0].header["DATE-OBS"]=native["DATE-OBS"]
    output[0].header["DATE-END"]=native["DATE-END"]

    def append(name,data,unit="count",dtype=np.float32):
        tab=header.copy()
        tab["BUNIT"]=unit
        output.append(fits.ImageHDU(data.astype(dtype),header=tab,name=name))

    append("PREDICTION",model)
    append("SIGNED_COUNT",residual["difference"])
    append("PEARSON",residual["pearson"],"1")
    append("DEVIANCE",residual["deviance"],"1")
    append("SOURCE_KEEP",mask[0],"1",np.uint8)
    append("EXPOSURE_AT_REC_CENTRES",exposure,"cm2 s")
    for index,name in enumerate(tags):
        append(name,templates[...,index]*fit.scale[index])
    table=fits.BinTableHDU.from_columns([fits.Column(name="COMPONENT",format="32A",array=tags),
                    fits.Column(name="SCALE",format="D",array=fit.scale),
                    fits.Column(name="ACTIVE",format="L",array=fit.active)],name="PARAMETERS")
    output.extend([bounds,gti,table,fits.ImageHDU(fit.conditional_covariance,name="COND_COVARIANCE")])
    fits.HDUList(output).writeto(outfile,overwrite=True,checksum=True)


def figures(out,counts,total,exposure,templates,scales,tags,bounds):
    energy=(bounds.data["E_MIN"]*u.Unit(bounds.columns["E_MIN"].unit)).to_value(u.GeV)
    hi=(bounds.data["E_MAX"]*u.Unit(bounds.columns["E_MAX"].unit)).to_value(u.GeV)
    fig,axes=plt.subplots(4,4,figsize=(13.3,7.2),layout="constrained")
    extent=(90,-90,-12,12)
    for row,(a,b) in enumerate(DISPLAY_BANDS):
        n,mu=counts[a:b].sum(axis=0),total[a:b].sum(axis=0)
        rd=poisson_residuals(n,mu)["deviance"]
        maxcounts=max(1,np.quantile(np.r_[n.ravel(),mu.ravel()],0.995))
        for col,(values,cmap,norm) in enumerate((
            (n,"viridis",PowerNorm(.5,0,maxcounts)),(mu,"viridis",PowerNorm(.5,0,maxcounts)),
            (exposure[a:b].mean(axis=0)/1e10,"cividis",None),
            (rd,"RdBu_r",TwoSlopeNorm(vmin=-4,vcenter=0,vmax=4)),
        )):
            axis=axes[row,col]
            image=axis.imshow(values,origin="lower",extent=extent,aspect="auto",cmap=cmap,norm=norm,
                              interpolation="nearest")
            fig.colorbar(image,ax=axis,shrink=.8,pad=.01)
            axis.set(xticks=[60,0,-60],yticks=[-10,0,10])
            axis.tick_params(labelbottom=row==3,labelleft=col==0)
            if row==0:
                axis.set_title(("Observed counts","Fitted counts","Exposure [$10^{10}$ cm² s]","Signed deviance")[col])
            if col==0:
                axis.set_ylabel(f"{energy[a]:.1f}–{hi[b-1]:.1f} GeV\nLatitude [deg]")
            if row==3:
                axis.set_xlabel("Galactic longitude [deg]")
    fig.savefig(out/"lat_residual_atlas.pdf")
    plt.close(fig)

    fig,axes=plt.subplots(4,2,figsize=(9,6.9),layout="constrained")
    for index,axis in enumerate(axes.flat):
        values=templates[:12,:,:,index].sum(axis=0)*scales[index]
        q=max(1e-10,np.quantile(values,.995))
        image=axis.imshow(values,origin="lower",extent=extent,aspect="auto",cmap="magma",
                          norm=PowerNorm(.55,0,q),interpolation="nearest")
        fig.colorbar(image,ax=axis,label="Predicted counts",shrink=.9)
        axis.set_title(tags[index].replace("_"," ").capitalize())
        axis.set(xticks=[60,0,-60],yticks=[-10,0,10])
        axis.tick_params(labelbottom=index>=6)
        if index>=6:
            axis.set_xlabel("Galactic longitude [deg]")
    fig.savefig(out/"lat_foreground_components.pdf")
    plt.close(fig)


def run(observation,folded,out,families):
    out.mkdir(parents=True,exist_ok=True)
    report={"evidence_type":"Poisson fit to archival Galactic LAT observations",
            "observation":json.loads((observation/"observation.json").read_text()),
            "models":{}}
    predictions={}
    reference=None
    mask=None
    for family in families:
        n,a,names,h,bounds,gti,exposure=open_inputs(observation,folded,family)
        if mask is None:
            mask=common_mask(a,names)
        all_sky=np.ones(n.shape,dtype=bool)
        fit,model=fit_view(n,a,all_sky)
        conservative,masked_model=fit_view(n,a,mask)
        evidence=summarize(fit,names,n,model,all_sky)
        evidence["nominal_component_counts_in_mask"]=dict(zip(names,a.sum(axis=(0,1,2)).tolist()))
        evidence["source_selected_fit"]=summarize(conservative,names,n,masked_model,mask)
        evidence["source_selected_fit"].pop("nominal_component_counts_in_mask")
        evidence["source_mask_spatial_keep_fraction"]=float(mask[0].mean())
        report["models"][family]=evidence
        write_atlas(out/f"{family}_residual.fits",n,a,model,names,h,bounds,gti,exposure,mask,fit,family)
        predictions[family]=model
        if reference is None:
            reference=(n,a,fit,model)
            figures(out,n,model,exposure,a,fit.scale,names,bounds)
    if len(predictions)>1:
        n,a,fit,mu=reference
        alt=predictions[families[1]]
        w=(alt-mu).ravel()/np.sqrt(mu.ravel())
        x=a.reshape(-1,a.shape[-1])/np.sqrt(mu.ravel()[:,None])
        orth=perpendicular(w,nuisance_basis(x))
        report["conditional_model_distance"]={
            "poisson_kl_first_to_second_at_observed_optima":poisson_kl(mu,alt),
            "delta_deviance_alt_minus_first":2*(report["models"][families[1]]["negative_log_likelihood_up_to_data_constant"]
                                               -report["models"][families[0]]["negative_log_likelihood_up_to_data_constant"]),
            "fixed_mean_squared_whitened_distance":float(w@w),
            "projected_squared_whitened_distance":float(orth@orth),
            "qualification":"Computed at data-fitted optima; no nonnested significance calibration."}
    (out/"lat_fit.json").write_text(json.dumps(report,indent=2)+"\n")
    for family,v in report["models"].items():
        print(family,v["scales"],v["poisson_deviance_in_selected_voxels"],flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for label in ("observation","folded","out"):
        parser.add_argument(f"--{label}",type=Path,required=True)
    parser.add_argument("--families",nargs="+",default=list(FAMILIES))
    args=parser.parse_args()
    run(args.observation,args.folded,args.out,args.families)


if __name__=="__main__":
    main()
