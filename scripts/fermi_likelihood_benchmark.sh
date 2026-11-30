#!/usr/bin/env bash
set -euo pipefail

source_dir=$(realpath "$1")
out=$(realpath -m "$2")
mkdir -p "$out/pfiles"
cd "$out"
export PFILES="$out/pfiles;${FERMI_DIR:?}/syspfiles"
models="$FERMI_DIR/refdata/fermi/galdiffuse"
ln -sf "$models/gll_iem_v07.fits" gll_iem_v07.fits
ln -sf "$models/iso_P8R3_SOURCE_V2_v1.txt" iso_P8R3_SOURCE_V2_v1.txt
exp="$source_dir/3C279_binned_allsky_expcube.fits"
lt="$source_dir/3C279_binned_ltcube.fits"
model="$source_dir/3C279_binned_output.xml"

# This XML is the archive's fitted model with the same parameter freedom.
# The linked public source-map product has zero source extensions.
gtsrcmaps scfile=NONE expcube="$lt" cmap="$source_dir/3C279_binned_ccube.fits" \
    srcmdl="$model" bexpmap="$exp" outfile=benchmark_source_maps.fits irfs=CALDB \
    ptsrc=yes mode=h clobber=yes
gtlike statistic=BINNED srcmaps=benchmark_source_maps.fits bexpmap="$exp" \
    expcube="$lt" srcmdl="$model" irfs=CALDB optimizer=NEWMINUIT \
    plot=no refit=no sfile=benchmark_refitted.xml mode=h > gtlike.log 2>&1
gtmodel srcmaps=benchmark_source_maps.fits srcmdl=benchmark_refitted.xml \
    outfile=benchmark_prediction.fits expcube="$lt" bexpmap="$exp" irfs=CALDB \
    mode=h clobber=yes
