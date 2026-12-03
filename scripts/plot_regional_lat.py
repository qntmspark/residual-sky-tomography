"""Reconstruct and render regional LAT diagnostics on native count cells."""

from pathlib import Path
import json

from astropy.wcs import WCS
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
from scipy.special import xlogy

from lat_final_profile import design, local_contrast
from plot_mnras_figures import longitude_decomposition
from verify_release_profiles import PATHS, PROFILES
from verify_final_profiles import digest


# The same inner-disc Galactocentric tangent radius, R0 sin(30 degrees),
# fixes the two symmetric sightlines. The centre is the third field.
CENTRES = (30, 0, -30)
HALF_LONGITUDE, HALF_LATITUDE = 11, 8
RESIDUAL_LIMIT, SHIFT_LIMIT = 7., 5.
TITLES = (r"Inner disc, $l=+30^\circ$", "Galactic centre", r"Inner disc, $l=-30^\circ$")
AXIS_LONGITUDE = 89.5 - np.arange(180)
AXIS_LATITUDE = np.arange(24) - 11.5
LAT_PALETTE = LinearSegmentedColormap.from_list(
    "lat_regional", ["#25385d", "#53799a", "#b7c9d0", "#f6f4f1",
                     "#efd0a5", "#d36a36", "#7d282e"])
MASK_FACE = "#dcd9d3"
CO_LEVEL = 20.
GRID = "#425464"


def signed_residual(counts, mean):
    """Poisson deviance residual, including the exact contribution at zero."""
    counts, mean = np.asarray(counts), np.asarray(mean)
    if np.any(counts < 0) or np.any(mean <= 0):
        raise ValueError("Poisson residual requires nonnegative counts and positive means")
    return np.sign(counts - mean)*np.sqrt(np.maximum(2*(mean - counts + xlogy(counts, counts/mean)), 0))


def region_slice(centre):
    ix = np.flatnonzero(abs(AXIS_LONGITUDE - centre) < HALF_LONGITUDE)
    iy = np.flatnonzero(abs(AXIS_LATITUDE) < HALF_LATITUDE)
    return slice(iy[0], iy[-1]+1), slice(ix[0], ix[-1]+1)


def read_epoch(folder):
    """Evaluate the recorded two transport optima on the identical photon grid."""
    profile = json.loads((folder/"profile.json").read_text(encoding="utf-8"))
    row = profile["results"]["calibrated"]["retained"]
    fits = row["levels"]["1024"]["profiles"]
    with np.load(folder/"response_bank.npz") as f:
        bank = dict(f)
    counts, keep = bank["counts"], bank["retained"].astype(bool)
    assert counts.shape == (16, 24, 180) and keep.shape == counts.shape[1:]
    np.testing.assert_array_equal(keep, bank["region_retained"])
    assert counts[:, keep].sum() == row["counts"]
    fine, residuals, model_predictions = [], [], []
    with np.load(folder/"local_deviance.npz") as f:
        for profile_name in PROFILES:
            prediction = []
            for tag, name in (("base", "conventional"), ("radial", "radial")):
                matrix, names = design(bank, f"calibrated_{tag}_1024", profile_name)
                amplitudes = fits[profile_name]["models"][name]["amplitudes"]
                expected = (matrix @ np.array([amplitudes[k] for k in names])).reshape(counts.shape)
                prediction.append(expected)
            local, _ = local_contrast(counts, *prediction)
            archived = f[f"calibrated_retained_{profile_name}"]
            np.testing.assert_array_equal(np.isfinite(archived), np.broadcast_to(keep, counts.shape))
            np.testing.assert_allclose(local[:, keep], archived[:, keep], atol=1e-9, rtol=0)
            np.testing.assert_allclose(local[:, keep].sum(), fits[profile_name]["delta_deviance"],
                                       atol=1e-7, rtol=0)
            fine.append(np.where(keep, local, np.nan))
            residuals.append(np.where(keep, signed_residual(counts.sum(axis=0), prediction[0].sum(axis=0)), np.nan))
            model_predictions.append([x[:, keep].sum() for x in prediction])
    shift = fine[1] - fine[0]
    return {"counts": counts, "keep": keep, "residuals": np.array(residuals),
            "shift": np.where(keep, np.nansum(shift, axis=0), np.nan),
            "fine": shift, "local_before_after": np.array(fine),
            "expected_totals": np.array(model_predictions)}


def plane_wcs(centre):
    # Coordinates are tangent-plane degrees, with west to the right.
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["GLON-TAN", "GLAT-TAN"]
    wcs.wcs.cunit = ["deg", "deg"]
    wcs.wcs.crval = [centre % 360, 0]
    wcs.wcs.crpix = [1, 1]
    wcs.wcs.cdelt = [-1, 1]
    return wcs


def geometry(centre):
    """Project native CAR boundaries with quarter-degree edge tessellation."""
    y, x = region_slice(centre)
    lon, lat = np.meshgrid(AXIS_LONGITUDE[x], AXIS_LATITUDE[y])
    side = np.linspace(-.5, .5, 5)[:-1]
    a = np.r_[side, np.full(4, .5), -side, np.full(4, -.5)]
    b = np.r_[np.full(4, -.5), side, np.full(4, .5), -side]
    corners_lon, corners_lat = lon[..., None]+a, lat[..., None]+b
    wcs = plane_wcs(centre)
    px, py = wcs.world_to_pixel_values(corners_lon % 360, corners_lat)
    backlon, backlat = wcs.pixel_to_world_values(px, py)
    error = max(np.max(abs((backlon-corners_lon+180) % 360-180)), np.max(abs(backlat-corners_lat)))
    assert error < 1e-9
    return wcs, np.stack((px,py),axis=-1), float(error)


def mask_edges(corners, keep):
    """Native retained/excluded interface, without fictitious source labels."""
    vertical = keep[:,:-1] != keep[:,1:]
    horizontal = keep[:-1,:] != keep[1:,:]
    return np.concatenate((np.take(corners[:,:-1][vertical], [12,13,14,15,0], axis=1),
                           np.take(corners[:-1,:][horizontal], [8,9,10,11,12], axis=1)))


def astronomical_axes(ax, centre, wcs, corners, bottom, left):
    coords = np.arange(centre-8, centre+9, 4)
    parallels = np.arange(-4, 5, 4)
    for longitude in coords:
        b = np.linspace(-HALF_LATITUDE, HALF_LATITUDE, 60)
        px, py = wcs.world_to_pixel_values(np.full_like(b, longitude) % 360, b)
        ax.plot(px,py, ls=(0,(1,3)), lw=.48, color=GRID, alpha=.57, zorder=4)
    for latitude in parallels:
        l = np.linspace(centre-HALF_LONGITUDE, centre+HALF_LONGITUDE, 64)
        px, py = wcs.world_to_pixel_values(l % 360, np.full_like(l, latitude))
        ax.plot(px,py, ls=(0,(1,3)), lw=.48, color=GRID, alpha=.57, zorder=4)
    cx, _ = wcs.world_to_pixel_values(coords % 360, np.zeros_like(coords))
    _, cy = wcs.world_to_pixel_values(np.full_like(parallels, centre % 360), parallels)
    ax.set(xlim=(corners[...,0].min(), corners[...,0].max()),
           ylim=(corners[...,1].min(), corners[...,1].max()),
           xticks=cx, yticks=cy, aspect="equal")
    ax.set_xticks(cx, [f"{x:g}°" for x in coords], fontsize=6.6)
    ax.set_yticks(cy, [f"{y:g}°" for y in parallels], fontsize=6.6)
    ax.minorticks_off()
    ax.tick_params(labelbottom=bottom,labelleft=left,pad=2,length=2.3)


def panel_map(ax, centre, data, limit, bottom, left, co=None):
    field = data[region_slice(centre)]
    wcs, corners, _ = geometry(centre)
    keep = np.isfinite(field)
    col = PolyCollection(corners.reshape(-1, corners.shape[-2], 2),
                         array=np.ma.masked_invalid(field.ravel()),
                         cmap=LAT_PALETTE.with_extremes(bad=MASK_FACE),
                         norm=Normalize(-limit,limit), edgecolors="face", linewidths=.11,
                         antialiased=False, rasterized=True, zorder=1)
    ax.set_facecolor("white")
    ax.add_collection(col)
    ax.add_collection(LineCollection(mask_edges(corners,keep), colors="#827365",
                                     linewidths=.55, alpha=.9, zorder=3))
    if co is not None:
        ys, xs = region_slice(centre)
        lon, lat = np.meshgrid(AXIS_LONGITUDE[xs], AXIS_LATITUDE[ys])
        px, py = wcs.world_to_pixel_values(lon % 360,lat)
        ax.contour(px,py,co[ys,xs],levels=[CO_LEVEL],colors=["#324843"],
                   linewidths=.49,alpha=.8,zorder=4)
    astronomical_axes(ax, centre, wcs, corners, bottom, left)
    return col


def figure(early, late, layout="A", co=None):
    # The alternatives exchange explanatory objectives, not the underlying region selection.
    if layout == "A":
        rows = ((early["residuals"][0], RESIDUAL_LIMIT, "Tied residual"),
                (early["residuals"][1], RESIDUAL_LIMIT, "Four-band residual"),
                (early["shift"], SHIFT_LIMIT, "Preference shift"))
    elif layout == "B":
        rows = ((abs(early["residuals"][0])-abs(early["residuals"][1]), RESIDUAL_LIMIT, "Residual reduction"),
                (early["shift"], SHIFT_LIMIT, "Preference shift"))
    else:
        rows = ((early["shift"], SHIFT_LIMIT, "Early preference shift"),
                (late["shift"], SHIFT_LIMIT, "Late preference shift"))
    fig = plt.figure(figsize=(7.05, 5.35 if len(rows)==3 else 3.94), layout="constrained")
    g = fig.add_gridspec(len(rows)+1, 6, height_ratios=([1]*len(rows)+[.075]))
    artists = []
    for i,(data,limit,label) in enumerate(rows):
        for j,(centre,title) in enumerate(zip(CENTRES,TITLES)):
            ax=fig.add_subplot(g[i,2*j:2*j+2])
            artist=panel_map(ax,centre,data,limit,i==len(rows)-1,j==0,
                             co=co if i==len(rows)-1 and layout=="A" else None)
            if i==0:
                ax.set_title(title,loc="center",fontsize=9.1,pad=5)
            if j==0:
                ax.set_ylabel(label,labelpad=4,fontsize=8.2)
        artists.append(artist)
    if layout!="C":
        ax=fig.add_subplot(g[-1,:3])
        bar=fig.colorbar(artists[0], cax=ax, orientation="horizontal", extend="both",ticks=[-7,-3,0,3,7])
        bar.set_label("Signed Poisson-deviance residual" if layout=="A" else r"Decrease in $|r_D|$",
                      labelpad=1.2)
    ax=fig.add_subplot(g[-1,3:] if layout!="C" else g[-1,1:5])
    bar=fig.colorbar(artists[-1], cax=ax, orientation="horizontal", extend="both",ticks=[-5,-2,0,2,5])
    bar.set_label(r"Four-band minus tied $\Delta d$ [deviance per sky cell]",labelpad=1.2)
    for ax in (fig.axes[-2:] if layout!="C" else fig.axes[-1:]):
        ax.tick_params(labelsize=7., pad=1.5)
        ax.minorticks_off()
    fig.get_layout_engine().set(w_pad=.029,h_pad=.018,wspace=.038,hspace=.065)
    return fig


def inputs_and_audit(root):
    tracer=root/"results/cycle2/graphs/graph_covariates.npz"
    with np.load(tracer) as f:
        lon,lat=np.meshgrid(AXIS_LONGITUDE,AXIS_LATITUDE)
        np.testing.assert_allclose(f["lon"].reshape(lon.shape),lon,atol=1e-9,rtol=0)
        np.testing.assert_allclose(f["lat"].reshape(lat.shape),lat,atol=1e-9,rtol=0)
        co=f["co"].reshape(lon.shape)
    proof = {"molecular_context_contour_K_km_s":CO_LEVEL,"tracer_sha256":digest(tracer),
             "native_grid": "1-degree Galactic CAR, longitude decreasing, latitude increasing",
             "selection_rule": "Centred on l=0 and symmetric disc tangents l=+/-30 degrees "
                               "for R=8.3 sin(30 degrees) kpc. Each field spans +/-11 degrees "
                               "in native longitude and +/-8 degrees in latitude. No fit-dependent selection.",
             "coordinates": "Galactic TAN, quarter-degree CAR boundary tessellation, values unsmoothed and unregridded",
             "maximum_roundtrip_error_deg": max(geometry(centre)[2] for centre in CENTRES),
             "residual_limit": RESIDUAL_LIMIT,"preference_limit": SHIFT_LIMIT,"epochs":{}}
    data={}
    for name,relative in PATHS.items():
        folder=root/relative
        field=read_epoch(folder)
        data[name]=field
        edge, band, total=longitude_decomposition(field["fine"])
        selected=np.zeros(field["keep"].shape,bool)
        regions=[]
        for centre in CENTRES:
            idx=region_slice(centre)
            selected[idx]=True
            keep=field["keep"][idx]
            regions.append({"centre_longitude_deg":centre,"retained_cells":int(keep.sum()),
                            "observed":int(field["counts"][:,idx[0],idx[1]][:,keep].sum()),
                            "preference_shift":float(np.nansum(field["shift"][idx]))})
        by_sky=field["shift"]
        mask=field["keep"] & selected
        proof["epochs"][name]={"response_sha256":digest(folder/"response_bank.npz"),
            "local_archive_sha256":digest(folder/"local_deviance.npz"),
            "retained_photons":int(field["counts"][:,field["keep"]].sum()),
            "retained_zero_count_channels":int(np.count_nonzero(field["counts"][:,field["keep"]]==0)),
            "expected_counts_tied_and_four_band_conventional_radial":field["expected_totals"].tolist(),
            "tied_and_four_band_contrast":np.nansum(field["local_before_after"],axis=(1,2,3)).tolist(),
            "regions":regions,"outside_region_preference_shift":float(np.nansum(by_sky[~selected])),
            "global_shift":float(total.sum()),"band_total":band.sum(axis=-1).tolist(),
            "longitude_edges_deg":edge.tolist(),"band_by_longitude":band.tolist(),
            "residual_clipped_cell_counts":np.sum(np.abs(field["residuals"][:,mask])>RESIDUAL_LIMIT,axis=1).tolist(),
            "shift_clipped_cells":int(np.sum(np.abs(by_sky[mask])>SHIFT_LIMIT))}
        np.testing.assert_allclose(float(np.nansum(by_sky)),total.sum(),atol=1e-9,rtol=0)
    np.testing.assert_array_equal(data["early"]["keep"], data["late"]["keep"])
    return data, proof, co
