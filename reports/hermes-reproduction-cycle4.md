# Standalone HERMES cylindrical reader reproduction

The issue draft remains in the private project. This package concerns
the behavior of the reader. Individual published sky maps require
separate generation provenance.

The displaced origin is present at HERMES v1.1.0
(941df073fc7185c8f853107702e18d4164019a29) and at
6ef9144308d189bf76c44ea5bf98e4f62be06c16, the upstream master tip
observed in the Cycle 4 check. A public issue and pull-request search for
Dragon2D returned historical discussions #41 and #42. The tip's reader
still constructs the displaced origin.
[Upstream reader](https://github.com/HERMES-SkyMaps/hermes/blob/6ef9144308d189bf76c44ea5bf98e4f62be06c16/src/cosmicrays/Dragon2D.cpp) ·
[Private issue draft](hermes-upstream-draft.md).

The original manufactured
[nonlinear FITS fixture](../results/cycle4/hermes/nonlinear_offset.fits)
uses a 1.25 kpc inner radial boundary, six radial nodes, five vertical
nodes and five geometric kinetic-energy nodes. It has independent proton,
helium, electron and positron image extensions. At radius 1.875 kpc,
height −0.25 kpc and kinetic energy 4.335 GeV, bilinear interpolation
gives 5.92641377449 per GeV per square metre per second per steradian.
The original binding gives 6.32476292466. The corrected binding gives
5.92641431824, including the runtime unit conversion.

Build the pinned release in a temporary native worktree and run
scripts/hermes_grid_reproducer.py against its Python binding. Repeat
with the patches in configs/propagation and use
--require-spatial-tolerance and --require-domain for the patched
build. The anchor patch changes a legacy regression value to the
result derived independently from its two adjacent FITS nodes.
Run the entire upstream suite with CTest. The archived patched
build passes 32 of 32 tests. The first Cycle 4 concurrent rerun
passed 31 of 32, with one dispersion-measure pixel timing benchmark
above its wall-time threshold. Repeating that target separately
passed. The complete closure run passed all 32.
[Cycle 4 CTest log](../results/cycle4/hermes/ctest-closure.log).

The fixture generator is part of this project's source. HERMES is
GPL-3.0 and should be acquired and built under its upstream license.
The package supplies a synthesized fixture, the patches and numerical
outputs. Obtain the original runtime data through the HERMES archive.
[Regression records and build logs](../results/cycle3/hermes/) ·
[Patch directory](../configs/propagation/) ·
[HERMES license](https://github.com/HERMES-SkyMaps/hermes/blob/6ef9144308d189bf76c44ea5bf98e4f62be06c16/LICENSE).
