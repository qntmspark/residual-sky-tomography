#!/usr/bin/env bash
set -euo pipefail

source_dir=$(realpath "$1")
out=$(realpath -m "$2")
mkdir -p "$out"
cd "$out"
export PFILES="$out/pfiles;${FERMI_DIR:?}/syspfiles"
mkdir -p "$out/pfiles"

for week in 010 011 012 013; do
    sc="$source_dir/lat_spacecraft_weekly_w${week}_p310_v001.fits"
    events="$source_dir/lat_photon_weekly_w${week}_p305_v001.fits"
    gtselect infile="$events" outfile="selected_${week}.fits" \
        ra=266.404988 dec=-28.936178 rad=95 tmin=0 tmax=0 \
        emin=10000 emax=100000 zmax=90 evclass=128 evtype=3 mode=h clobber=yes
    gtmktime scfile="$sc" evfile="selected_${week}.fits" outfile="gti_${week}.fits" \
        filter='(DATA_QUAL>0)&&(LAT_CONFIG==1)' roicut=no mode=h clobber=yes
    gtbin evfile="gti_${week}.fits" scfile=NONE outfile="counts_${week}.fits" \
        algorithm=CCUBE ebinalg=LOG emin=10000 emax=100000 enumbins=2 \
        nxpix=180 nypix=24 binsz=1 coordsys=GAL xref=0 yref=0 axisrot=0 proj=CAR mode=h clobber=yes
    gtltcube evfile="gti_${week}.fits" scfile="$sc" outfile="livetime_${week}.fits" \
        dcostheta=0.05 binsz=1 zmax=90 mode=h clobber=yes
    gtexpcube2 infile="livetime_${week}.fits" cmap=none outfile="exposure_${week}.fits" \
        irfs=P8R3_SOURCE_V3 evtype=3 ebinalg=LOG emin=10000 emax=100000 enumbins=2 \
        nxpix=180 nypix=24 binsz=1 coordsys=GAL xref=0 yref=0 axisrot=0 proj=CAR mode=h clobber=yes
done
