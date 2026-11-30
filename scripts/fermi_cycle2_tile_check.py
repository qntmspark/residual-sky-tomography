"""Compare the response of one disjoint test tile against the wide LAT atlas."""
import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from fermi_cycle2_data import LOW,HIGH,BINS,tool,valid_fits
from fermi_cycle2_fold import fold


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("observation","wide","models","out"):
        p.add_argument(f"--{key}",type=lambda q:Path(q).resolve(),required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    tile=a.out/"tile"
    tile.mkdir(exist_ok=True)
    for name in ("exposure.fits","livetime.fits"):
        target=tile/name
        if not target.exists():
            target.symlink_to(a.observation/name)
    if not valid_fits(tile/"counts.fits","EBOUNDS"):
        tool("gtbin",tile,evfile=a.observation/"combined.fits",scfile="NONE",outfile="counts.fits",
             algorithm="CCUBE",ebinalg="LOG",emin=LOW,emax=HIGH,enumbins=BINS,
             nxpix=24,nypix=24,binsz=1,coordsys="GAL",xref=60,yref=0,axisrot=0,proj="CAR")
    x,y=np.meshgrid(np.arange(24),np.arange(24))
    with fits.open(tile/"counts.fits") as small,fits.open(a.observation/"counts.fits") as big:
        sky=WCS(small[0].header,naxis=2).pixel_to_world(x,y)
        u,v=WCS(big[0].header,naxis=2).world_to_pixel(sky)
        np.testing.assert_allclose(u,np.rint(u),atol=1e-6)
        np.testing.assert_allclose(v,np.rint(v),atol=1e-6)
        u,v=np.rint(u).astype(int),np.rint(v).astype(int)
        np.testing.assert_array_equal(small[0].data,big[0].data[:,v,u])
    case={}
    for name,xml in (("base_min_hadronic_hi","base_min_hadronic_hi"),
                     ("catalog_extended","catalog_extended_aggregate")):
        fold(tile,a.out,a.models/f"{xml}.xml",name,2)
        with fits.open(a.out/name/"prediction.fits") as s,fits.open(a.wide/name/"prediction.fits") as w:
            small=s[0].data.astype(float)[:,4:-4,4:-4]
            wide=w[0].data[:,v,u].astype(float)[:,4:-4,4:-4]
            relative=(small.sum(axis=(1,2))/wide.sum(axis=(1,2)))-1
            case[name]={"relative_count_difference":float(small.sum()/wide.sum()-1),
                        "max_absolute_relative_difference_in_any_energy_bin":float(np.max(np.abs(relative))),
                        "sum_absolute_count_difference_fraction":float(np.abs(small-wide).sum()/wide.sum()),
                        "counts_in_small_interior":float(small.sum())}
    record={"tile_center_galactic_deg":[60,0],"tile_size_deg":[24,24],"trim_each_side_pixels":4,
            "observed_counts_match_exactly":True,"components":case,
            "qualification":"Comparison at one sky position only; tests projection and finite model boundaries."}
    (a.out/"lat_wide_tile_check.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record,indent=2))


if __name__=="__main__":
    main()
