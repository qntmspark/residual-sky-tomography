"""Native HERMES emission at 1 TeV on matched Galactic Mollweide projections."""

import json

from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
from matplotlib.colors import LogNorm
from matplotlib.projections.geo import MollweideAxes
import matplotlib.pyplot as plt
import numpy as np

from verify_final_profiles import digest


CHANNELS = ("hadronic_hi", "hadronic_h2", "inverse_compton_cmb", "inverse_compton_isrf")
UNIT = u.TeV / (u.cm**2 * u.s * u.sr)
GRID = 7680
FLUX_TOLERANCE = .001


def fits_intensity(path, expected_nside):
    with fits.open(path, checksum=True) as file:
        layer = file[1]
        assert (layer.header["NSIDE"],layer.header["ORDERING"],layer.header["COORDSYS"]) == (
            expected_nside,"RING","G")
        energy=(layer.header["ENERGY"]*u.J).to_value(u.TeV)
        assert np.isclose(energy,1,rtol=2e-7)
        unit=u.Unit(layer.columns[0].unit)
        data=(np.asarray(layer.data.field(0),dtype=float)*unit*(energy*u.TeV)**2).to_value(UNIT)
    if data.shape!=(12*expected_nside**2,) or np.any(~np.isfinite(data)) or np.any(data<0):
        raise ValueError("Invalid native HERMES intensity")
    return energy,data


def capture(root, cache, computed, prelim, output, receipt, nside=128):
    import pyhermes as h
    from hermes_cycle4_bank import native_case, PATCHED_SOURCE

    output.parent.mkdir(parents=True,exist_ok=True)
    density = native_case(cache,"calibrated_base")
    density_sha = digest(density)
    base = json.loads((root/"results/cycle4/emission/calibrated_base_1024/hadronic_h2_emission.json")
                      .read_text(encoding="utf-8"))
    assert density_sha == base["density_sha256"]
    files, intensities, verification={},{},{}
    energies=[]
    for key in CHANNELS:
        folder=computed/key
        audit=json.loads((folder/"emission_summary.json").read_text(encoding="utf-8"))
        assert audit["input_density_sha256"]==density_sha and audit["energy_GeV"]==[1000.0]
        assert (audit["nside"],audit["cross_section"],audit["cache_grid"],audit["observer_radius_kpc"],
                audit["co_profile"],audit["attenuate_hadronic_gamma"],audit["hermes_version"],
                audit["hadronic_brems_los_steps"],audit.get("projectiles",["proton","helium"])) == (
                    nside,"aafrag",[48,48,24],8.3,"published_2023",False,h.__version__,360,["proton","helium"])
        path=folder/audit["channels"][key]["file"]
        files[key]=digest(path)
        assert files[key]==audit["channels"][key]["sha256"]
        energy, intensities[key]=fits_intensity(path,nside)
        energies.append(energy)
        if key.startswith("hadronic"):
            low=cache/"cycle4/bank/calibrated_base_coarse"/f"{key}_12.fits"
            component=json.loads((root/f"results/cycle4/emission/calibrated_base_1024/{key}_emission.json")
                                 .read_text(encoding="utf-8"))
            assert digest(low)==component["output"]["native"][12]["outside_sha256"]
        else:
            mode=key.rsplit("_",1)[1]
            low=prelim/mode/f"{key}_energy_cube.fits"
            other=json.loads((low.parent/"emission_summary.json").read_text())
            assert other["input_density_sha256"]==density_sha and other["channels"][key]["sha256"]==digest(low)
        _, coarse=fits_intensity(low,64)
        total_coarse=4*np.pi*coarse.mean()
        total=4*np.pi*intensities[key].mean()
        verification[key]={"nside64_sha256":digest(low),"nside64_total":float(total_coarse),
                           "selected_total":float(total),"ratio_selected_to_nside64":float(total/total_coarse)}
    np.testing.assert_array_equal(energies,[energies[0]]*4)
    np.savez_compressed(output, energy_TeV=energies[0], nside=nside, **intensities)
    patch={p.name:digest(p) for p in sorted((root/"configs/propagation").glob("*.patch"))}
    isrf=cache/"cycle2/software/hermes_runtime/data/RadiationField/Vernetto16/isrf.fits.gz"
    gamma=h.InverseComptonIntegrator
    desc= {"calibrated_density_sha256":density_sha,
           "propagation":"Matched calibrated conventional DRAGON2 grid. Conventional electron and positron densities supply the common diagnostic lepton prescription.",
           "use_in_likelihood":"The existing shared and alternate archived LAT lepton templates and fits are unchanged.",
           "hermes_base_commit":PATCHED_SOURCE,"hermes_version":h.__version__,
           "configured_reader_patch_sha256":patch, "observer_galactocentric_radius_kpc":8.3,
           "emission_cache_shape":[48,48,24],"attenuated":False,"pion_cross_section":"AAfrag",
           "nuclear_projectiles":["proton","helium"],"gas_ring_model":["H I","H2"],
           "co_profile":base["co_ring_profile"],
           "lepton_kernel":"Klein-Nishina using native CMB and HERMES Vernetto16 ISRF",
           "isrf_input_sha256":digest(isrf),
           "pion_los_integration_steps":360,
           "ic_los_integration_steps_setter":hasattr(gamma,"setLOSIntegrationSteps"),
           "units":"E^2 I_gamma [TeV cm^-2 s^-1 sr^-1]",
           "native_energy_TeV":energies[0],"native_angle":{"ordering":"RING","frame":"Galactic","nside":nside},
           "original_fits_sha256":files,"second_resolution":verification,
           "portable_components_sha256":digest(output)}
    receipt.write_text(json.dumps(desc,indent=2)+"\n",encoding="utf-8")


def projection_grid(nside, width=GRID):
    """Invert a midpoint equal-area Mollweide raster, assigning each ray to a native pixel."""
    half_y=np.sqrt(2.)
    half_x=2*half_y
    height=width//2
    x=np.linspace(-half_x,half_x,width+1)
    y=np.linspace(-half_y,half_y,height+1)
    xx=(x[:-1]+x[1:])/2
    yy=(y[:-1]+y[1:])/2
    theta=np.arcsin(yy/half_y)
    longitude=np.pi*xx[None,:]/(half_x*np.cos(theta)[:,None])
    mask=np.abs(longitude)<=np.pi
    latitude=np.arcsin(np.clip((2*theta+np.sin(2*theta))/np.pi,-1,1))
    hp=HEALPix(nside=nside,order="ring")
    rr,cc=np.nonzero(mask)
    native=hp.lonlat_to_healpix((-longitude[rr,cc] % (2*np.pi))*u.rad,latitude[rr]*u.rad)
    pixel_area=(x[1]-x[0])*(y[1]-y[0])
    weights=np.bincount(native,minlength=hp.npix)*pixel_area
    assert abs(weights.sum()/(4*np.pi)-1)<2e-4
    return (-half_x,half_x,-half_y,half_y),mask,native,weights


def draw_grid(ax):
    transform=MollweideAxes.MollweideTransform(75)
    angles=np.linspace(-89.98,89.98,300)
    for lon in (-180,-120,-60,0,60,120,180):
        xy=transform.transform(np.deg2rad(np.column_stack((np.full_like(angles,lon),angles))))
        ax.plot(*xy.T,color="#6c8a9d",lw=.45,ls=(0,(1,3)),alpha=.7)
    for lat in (-60,-30,0,30,60):
        angles=np.linspace(-180,180,340)
        xy=transform.transform(np.deg2rad(np.column_stack((angles,np.full_like(angles,lat)))))
        ax.plot(*xy.T,color="#6c8a9d",lw=.45,ls=(0,(1,3)),alpha=.68)
    t=np.linspace(0,2*np.pi,751)
    ax.plot(2*np.sqrt(2)*np.cos(t),np.sqrt(2)*np.sin(t),color="#223043",lw=.65)
    for l in (-120,0,120):
        ax.text(.5-l/377.,-.026,rf"$ {l:g}^\circ$" if l else r"$l=0^\circ$",
                ha="center",va="top",transform=ax.transAxes,fontsize=7.)
    for b in (-60,0,60):
        y=transform.transform(np.deg2rad([[0,b]]))[0,1]
        ax.text(-2.95,y,rf"$ {b:+g}^\circ$" if b else r"$b=0^\circ$",
                ha="right",va="center",fontsize=6.7)


def figure(component_path, plot_receipt=None, shared_scale=False):
    with np.load(component_path) as data:
        nside=int(data["nside"]); energy=float(data["energy_TeV"])
        pion=data["hadronic_hi"]+data["hadronic_h2"]
        ic=data["inverse_compton_cmb"]+data["inverse_compton_isrf"]
    frame,mask,pixels,area=projection_grid(nside)
    joined=np.r_[pion,ic]
    fig=plt.figure(figsize=(7.05,2.82))
    metrics,limits={},[]
    hp=HEALPix(nside=nside,order="ring")
    _, native_lat=hp.healpix_to_lonlat(np.arange(hp.npix))
    titles=("(a) Neutral-pion decay", "(b) Inverse-Compton scattering")
    for i,(title,field) in enumerate(zip(titles,(pion,ic))):
        ax=fig.add_axes((.085+i*.47,.27,.405,.67))
        scale=joined if shared_scale else field
        lower=10.**np.floor(np.log10(scale[scale>0].min()))
        upper=10.**np.ceil(np.log10(scale.max()))
        limits.append([lower,upper])
        image=np.full(mask.shape,np.nan,dtype="f4")
        image[mask]=field[pixels]
        obj=ax.imshow(image,extent=frame,origin="lower",norm=LogNorm(lower,upper),cmap="magma",
                      interpolation="nearest",rasterized=True)
        draw_grid(ax)
        ax.set(xlim=frame[:2],ylim=frame[2:],aspect="equal")
        ax.set_axis_off()
        ax.set_title(title,loc="left",pad=7,fontsize=10.4)
        if not shared_scale or i == 1:
            bar = (.18,.216,.65,.029) if shared_scale else (.108+i*.47,.216,.358,.029)
            cb=fig.colorbar(obj,cax=fig.add_axes(bar),orientation="horizontal")
            cb.ax.tick_params(labelsize=7.1,pad=2.3)
        projected=float(area@field)
        native=float(4*np.pi*field.mean())
        error=projected/native-1
        assert abs(error)<=FLUX_TOLERANCE, (title,error)
        metrics[("pion","ic")[i]]={"native_solid_angle_integral":native,
            "projected_solid_angle_integral":projected,"fractional_projection_error":error,
            "sky_intensity_maximum":float(field.max()),
            "fraction_in_latitude_band_5_deg_native_centre_selection":float(
                field[np.abs(native_lat.deg)<5].sum()/field.sum())}
    fig.text(.52,.073,r"Intrinsic $E^2 I_\gamma$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]",
             ha="center",va="bottom",fontsize=8.7)
    fig.text(.52,.027,rf"$E_\gamma={energy:.3g}$ TeV",ha="center",va="bottom",fontsize=8.4)
    if plot_receipt:
        proof={"native_energy_TeV":energy,"nside":nside,  "absolute_log_limits":dict(zip(("pion","ic"),limits)), "shared_log_scale":shared_scale,
             "clipped_positive_cells":sum(int(np.sum((v>0)&(v<lo))+np.sum(v>hi))
                                           for v,(lo,hi) in zip((pion,ic),limits)),
            "raster_width":GRID,"raster_height":GRID//2,"projection_tolerance_fraction":FLUX_TOLERANCE,
            "projection":"Inverse equal-area Mollweide midpoint quadrature. Native bitmaps are constant per HEALPix cell.",
            "component_maps":metrics}
        plot_receipt.write_text(json.dumps(proof,indent=2)+"\n",encoding="utf-8")
    return fig
