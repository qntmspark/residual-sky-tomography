"""Project locally calculated HERMES maps into LAT sky-model cubes."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from fermi_cycle2_models import geometry, project, diffuse, library, write_cube


GROUPS={
    "hadronic_hi":("hadronic_hi",),
    "hadronic_h2":("hadronic_h2",),
    "inverse_compton":("inverse_compton_cmb","inverse_compton_isrf"),
    "bremsstrahlung":("brems_hi","brems_h2"),
}


def make_model(name, original, target, nside, groups):
    ll,bb,area,header=geometry(.5)
    result={}
    for key in groups:
        model=None
        for source in GROUPS[key]:
            path=original/f"{source}_energy_cube.fits"
            with fits.open(path) as hdus:
                energy,channel,error=project(hdus,nside,ll,bb,area)
            if model is None:
                expected=energy
                model=channel
            else:
                np.testing.assert_allclose(expected,energy,rtol=1e-8)
                model+=channel
            result[source]={"largest_all_sky_projection_difference":float(np.max(np.abs(error)))}
        output=target/f"{name}_{key}.fits"
        write_cube(output,model,expected,header)
        library([diffuse(key,output)],target/f"{name}_{key}.xml")
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--emission",type=Path,required=True)
    p.add_argument("--out",type=lambda q:Path(q).resolve(),required=True)
    p.add_argument("--models",type=Path,required=True)
    p.add_argument("--cases",nargs="+",required=True)
    p.add_argument("--groups",nargs="+",choices=tuple(GROUPS),default=tuple(GROUPS))
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    for fname in ("isotropic.xml","bipolar_basis.xml","catalog_point.xml","catalog_extended.xml"):
        existing=a.models.resolve()/fname
        target=a.out/fname
        if not target.exists():
            target.symlink_to(existing)
    projection={}
    for name in a.cases:
        case=a.emission/name
        first=GROUPS[a.groups[0]][0]
        with fits.open(case/f"{first}_energy_cube.fits") as h:
            nside=h[1].header["NSIDE"]
        projection[name]=make_model(name,case,a.out,nside,a.groups)
    suffix="" if tuple(a.groups)==tuple(GROUPS) else "_partial"
    (a.out/f"original_lat_model_projection{suffix}.json").write_text(json.dumps(projection,indent=2)+"\n")


if __name__=="__main__":
    main()
