# Draft issue for HERMES maintainers

**Dragon2D grid nodes are displaced in cylindrical FITS interpolation**

## Reproduction

Pinned HERMES commit `6ef9144308d189bf76c44ea5bf98e4f62be06c16` uses
`(-rmax, zmin)` as the `Grid2D` origin after reading DRAGON2 FITS
limits. The grid interpolator places its first sample at the supplied
origin plus half of the cell spacing. The first FITS sample is at
`(rmin,zmin)`, so the grid origin needs one half-step subtraction on
both axes. The same displaced initializer is present in tag
`v1.1.0` (`941df073fc7185c8f853107702e18d4164019a29`). Version
identification for published sky products requires their individual
generation provenance. [Pinned reader and interpolation](https://github.com/HERMES-SkyMaps/hermes/blob/6ef9144308d189bf76c44ea5bf98e4f62be06c16/src/cosmicrays/Dragon2D.cpp#L79-L101).

`scripts/hermes_grid_reproducer.py` builds the entire input locally.
Run it once per Python binding build with the same command and
different directory and build label. It makes four FITS grids with
constant, linear and nonlinear analytic values. The diagnostic
calculates the expected interpolation directly from the FITS nodes
with SciPy and converts the returned number density back to
differential flux in SI units. Each FITS cube is ordered
`(z,r,energy)` in NumPy, with species described by its `Z_` and
`A` image headers.

```sh
python scripts/hermes_grid_reproducer.py --fixtures fixtures \
  --out measurements.json --build-label BUILD
```

Across 24,360 in-domain queries for protons, helium, electrons and
positrons, the uncorrected maximum relative difference is 6.479
and the origin-corrected maximum is `9.17502e-8`. The latter is the
size of the legacy GeV-to-joule conversion difference relative to
the current SI value. Off-node energy queries raise in this binding
because the energy lookup uses an exact key. The fixture includes
this behavior, with spatial interpolation tested at each energy.

An independent domain issue is visible in the nonlinear fixture
with a minimum radius of 1.25 kpc. A query at 1.20 kpc returns
nonzero flux with the origin-only correction. The lower-radius
guard gives that side of the domain the same zero extension
already used above the maximum radius and beyond either vertical
boundary.

At radius 1.875 kpc, height −0.25 kpc and kinetic energy 4.335 GeV,
the standalone nonlinear proton fixture expects a flux of
5.92641377449 GeV⁻¹ m⁻² s⁻¹ sr⁻¹. The uncorrected release reports
6.32476292466 in the same units. The corrected reader returns
5.92641431824. The machine-readable fixture reports the input
radial, vertical and energy coordinates for the neighboring samples.
[Original output](../results/cycle3/hermes/hermes_installed.json) ·
[Patched output](../results/cycle3/hermes/manufactured_grid.json).

## Runtime data regression anchor

The default proton test evaluates the first energy at (r=8.3) kpc
and (z=0). The independently read flux values at the adjacent
radial grid nodes, 8.2 and 8.4 kpc, are 8347.226165771484 and
7827.173675537109 per GeV per square metre per second per
steradian. Their halfway value is 8087.199920654297. Multiplying by
(4\pi/(c\,{\rm GeV[J]})) with the runtime unit gives
2115811.564176493 in m(^{-3}) J(^{-1}), compared with
2115811.564176492 from the corrected reader. The old anchor was
2152272.6.

The full patched upstream CTest suite passes all 32 tests. The proposed changes and numerical tests are in
[`configs/propagation`](../configs/propagation/) and
[`tests/test_cycle3.py`](../tests/test_cycle3.py).
This draft is stored in the private research repository for review.
