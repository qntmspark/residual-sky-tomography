#!/usr/bin/env bash
set -euo pipefail

source_dir=$(realpath "$1")
out=$(realpath -m "$2")
mkdir -p "$out"
cd "$out"
export PFILES="$out/pfiles;${FERMI_DIR:?}/syspfiles"
mkdir -p "$out/pfiles"

gtbin evfile="$source_dir/3C279_binned_gti.fits" scfile=NONE \
    outfile=3C279_counts_reproduced.fits algorithm=CCUBE ebinalg=LOG \
    emin=100 emax=500000 enumbins=37 nxpix=100 nypix=100 binsz=0.2 \
    coordsys=CEL xref=193.98 yref=-5.82 axisrot=0 proj=AIT mode=h clobber=yes
