"""Prompt Galactic halo decay columns. Densities are evaluated in GeV/cm^3."""

import numpy as np
from scipy.integrate import quad_vec


KPC_CM = 3.0856775814913673e21


def decay_column(cos_psi, profile, *, r_s=20.0, r_sun=8.2, density_local=0.4,
                 radius=250.0, core_radius=0.01, einasto_alpha=0.17, rtol=1e-7):
    """Return a Galactic line-of-sight column in GeV/cm^2.

    The spherical halo has a finite outer radius and a finite central core.
    Radius arguments are in kpc. Use subpixel integration for an actual sky map.
    """
    cos_psi = np.asarray(cos_psi, dtype=float)
    if (np.any(~np.isfinite(cos_psi)) or np.any(np.abs(cos_psi)>1)
            or not 0 < core_radius < r_sun < radius or min(r_s, density_local, einasto_alpha) <= 0):
        raise ValueError("Invalid halo geometry or normalization")
    if profile == "nfw":
        def shape(x):
            return 1/(x*(1+x)**2)
    elif profile == "einasto":
        def shape(x):
            return np.exp(-2/einasto_alpha*(x**einasto_alpha-1))
    elif profile == "burkert":
        def shape(x):
            return 1/((1+x)*(1+x*x))
    else:
        raise ValueError(f"Unknown halo profile {profile!r}")
    normalization = density_local / shape(r_sun/r_s)
    impact = r_sun * np.sqrt(np.maximum(0, 1-cos_psi**2))
    toward = r_sun*cos_psi
    extent = np.sqrt(radius**2-impact**2)

    # Break each line of sight at its closest approach for controlled cusp integration.
    interior = np.maximum(toward, 0)
    outward_start = np.maximum(-toward, 0)

    def approach(t):
        distance = np.hypot(impact, t*interior)
        return interior*shape(np.maximum(core_radius, distance)/r_s)

    def recede(t):
        distance = np.hypot(impact, outward_start + t*(extent-outward_start))
        return (extent-outward_start)*shape(np.maximum(core_radius, distance)/r_s)

    inward = quad_vec(approach, 0, 1, epsrel=rtol)[0]
    outward = quad_vec(recede, 0, 1, epsrel=rtol)[0]
    return normalization*KPC_CM*(inward+outward)
