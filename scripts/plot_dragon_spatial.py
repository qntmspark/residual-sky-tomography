"""Plot proton disk and halo structure directly from executed DRAGON2 grids."""
import argparse
import json
from pathlib import Path

from astropy.constants import c
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from cr_observation_check import measure_grid, local, rebin


def plot(runs, out):
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6), layout="constrained")
    paths = {"Conventional": "base_public_input", "Radial diffusion": "radial_published_parameters"}
    targets = np.array([100., 1e3, 1e4, 1e5])
    density_factor = 4*np.pi/c.value
    grids={name:measure_grid(runs/name/"output/model.fits.gz") for name in paths.values()}
    panels={name:np.ma.masked_less_equal(grid[3][(1,1)][:,:,np.argmin(abs(np.log(grid[0]/1e4)))]
                                         *density_factor,0) for name,grid in grids.items()}
    low,high=np.quantile(np.concatenate([x.compressed() for x in panels.values()]),[.05,.995])
    results = {}
    for row, (label, name) in enumerate(paths.items()):
        e, r, z, flux = grid = grids[name]
        idx = int(np.argmin(abs(np.log(e/1e4))))
        f = flux[(1, 1)]
        obj = axes[row, 0].pcolormesh(r, z, panels[name], norm=LogNorm(low,high),
                                      cmap="magma", shading="auto")
        axes[row, 0].axvline(8.3, linewidth=.65, color="white", alpha=.8)
        axes[row, 0].set(title=f"{label}, {e[idx]/1000:.1f} TeV protons",
                         ylabel="Galactic height [kpc]", xlabel="Galactocentric radius [kpc]")
        fig.colorbar(obj, ax=axes[row,0],label=r"$n_p$ [m$^{-3}$ GeV$^{-1}$]",shrink=.9)
        radii = [2., 4., 8.3, 10., float(round(.95*r[-1],1))]
        local_indices = []
        for radius in radii:
            spectrum = local(grid, 1, 1, radius)
            use = (e>=20)&(e<=5e5)&(spectrum>0)
            axes[row, 1].plot(e[use], spectrum[use]*e[use]**2.65,
                             label=f"{radius:g} kpc", linewidth=1.1)
            vals = rebin(e,spectrum,targets)
            local_indices.append((-np.diff(np.log(vals))/np.diff(np.log(targets))).tolist())
        axes[row, 1].set(xscale="log", yscale="log",
                         xlabel="Kinetic energy [GeV]", ylabel=r"$T^{2.65} J_p(T)$")
        at_sun = RegularGridInterpolator((z,r), f[:,:,idx])
        profile_z = [float(x) for x in np.arange(0,np.floor(z[-1])+1)]
        vals = at_sun([(h,8.3) for h in profile_z])
        results[name]={"r_kpc":radii,"spectral_index_energy_GeV":targets.tolist(),
                       "proton_spectral_indices_by_radius":local_indices,
                       "vertical_profile_height_kpc":profile_z,
                       "vertical_profile_relative_to_plane":(vals/vals[0]).tolist(),
                       "vertical_profile_energy_GeV":float(e[idx])}
    axes[0,1].legend(ncols=2,frameon=False,fontsize=8)
    out.mkdir(parents=True,exist_ok=True)
    (out/"cosmic_ray_spatial.json").write_text(json.dumps(results,indent=2)+"\n")
    fig.savefig(out/"cosmic_ray_spatial.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a=p.parse_args()
    plot(a.runs,a.out)
