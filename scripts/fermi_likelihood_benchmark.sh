#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 || ($# -eq 3 && $3 != --reuse-source-maps) ]]; then
    echo "Usage: $0 ARCHIVE_DIRECTORY OUTPUT_DIRECTORY [--reuse-source-maps]" >&2
    exit 2
fi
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
if [[ ${3:-} != --reuse-source-maps ]]; then
    gtsrcmaps scfile=NONE expcube="$lt" cmap="$source_dir/3C279_binned_ccube.fits" \
        srcmdl="$model" bexpmap="$exp" outfile=benchmark_source_maps.fits irfs=CALDB \
        ptsrc=yes mode=h clobber=yes
fi
gtlike statistic=BINNED cmap=benchmark_source_maps.fits bexpmap="$exp" \
    expcube="$lt" srcmdl="$model" irfs=CALDB optimizer=NEWMINUIT \
    plot=no refit=no sfile=benchmark_refitted.xml mode=h > gtlike.log 2>&1
gtmodel srcmaps=benchmark_source_maps.fits srcmdl=benchmark_refitted.xml \
    outfile=benchmark_prediction.fits expcube="$lt" bexpmap="$exp" irfs=CALDB outtype=CCUBE \
    mode=h clobber=yes

python - "$model" <<'PY'
import sys
import xml.etree.ElementTree as ET

model = ET.parse(sys.argv[1])
parameters = model.findall('.//spectrum/parameter[@free="1"]')
for index, parameter in enumerate(parameters):
    value, lower, upper = (float(parameter.get(key)) for key in ("value", "min", "max"))
    factor = 1.15 if index % 2 == 0 else 0.85
    parameter.set("value", str(min(max(value * factor, lower), upper)))
model.write("benchmark_perturbed.xml", encoding="utf-8", xml_declaration=True)
PY
gtlike statistic=BINNED cmap=benchmark_source_maps.fits bexpmap="$exp" \
    expcube="$lt" srcmdl=benchmark_perturbed.xml irfs=CALDB optimizer=NEWMINUIT \
    plot=no refit=no sfile=benchmark_perturbed_result.xml specfile=perturbed_counts_spectra.fits \
    results=perturbed_results.dat mode=h > perturbed_gtlike.log 2>&1
