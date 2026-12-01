"""Verify observed coordinates and LAT diffuse response across sky tiles."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from fermi_cycle2_data import BINS,HIGH,LOW,tool,valid_fits
from fermi_cycle2_fold import fold


GROUPS=("base_min_hadronic_hi","base_min_hadronic_h2","base_min_inverse_compton")


def run(a):
    output={}
    y,x=np.mgrid[:24,:24]
    for center in (-60,0,60):
        root=a.out/f"longitude_{center:+d}"
        tile=root/"tile"
        tile.mkdir(parents=True,exist_ok=True)
        for fname in ("exposure.fits","livetime.fits"):
            local=tile/fname
            if not local.exists():
                local.symlink_to(a.observation.resolve()/fname)
        if not valid_fits(tile/"counts.fits","EBOUNDS"):
            tool("gtbin",tile,evfile=a.observation.resolve()/"combined.fits",scfile="NONE",outfile="counts.fits",
                 algorithm="CCUBE",ebinalg="LOG",emin=LOW,emax=HIGH,enumbins=BINS,nxpix=24,nypix=24,
                 binsz=1,coordsys="GAL",xref=center,yref=0,axisrot=0,proj="CAR")
        with fits.open(tile/"counts.fits") as small, fits.open(a.observation/"counts.fits") as wide:
            sky=WCS(small[0].header,naxis=2).pixel_to_world(x,y)
            u,v=WCS(wide[0].header,naxis=2).world_to_pixel(sky)
            np.testing.assert_allclose(u,np.rint(u),atol=1e-6)
            np.testing.assert_allclose(v,np.rint(v),atol=1e-6)
            u,v=np.rint(u).astype(int),np.rint(v).astype(int)
            np.testing.assert_array_equal(small[0].data,wide[0].data[:,v,u])
        result={}
        for family in GROUPS:
            fold(tile,root,a.models.resolve()/f"{family}.xml",family,2)
            m=fits.getdata(root/family/"prediction.fits").astype(float)[:,4:-4,4:-4]
            n=fits.getdata(a.wide/family/"prediction.fits").astype(float)[:,v,u][:,4:-4,4:-4]
            bands=(m-n).reshape(4,4,-1).sum(axis=(1,2))/n.reshape(4,4,-1).sum(axis=(1,2))
            result[family]={"count_l1":float(abs(m-n).sum()/n.sum()),
                            "band_relative_total_difference":bands.tolist()}
        output[str(center)]=result
    record={"coordinates_match":True,"observed_counts_match_exactly":True,
            "centers_Galactic_deg":[[-60,0],[0,0],[60,0]],"tiles":output,
            "interior_trim_each_side_degrees":4,"count_l1_tolerance":.015,
            "scope":"Unit response checks on the same observing window. No sum of overlapping likelihoods."}
    (a.out/"tile_validation.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("observation","models","wide","out"):
        p.add_argument(f"--{name}",type=Path,required=True)
    run(p.parse_args())
