"""Build the new v0.5.0 figures from the portable likelihood and emission banks."""

import argparse
from pathlib import Path
import shutil

import matplotlib.pyplot as plt
import numpy as np

from plot_galactic_gamma import capture, figure as gamma_figure
from plot_mnras_figures import ROOT, STYLE, response, write_record
from plot_regional_lat import figure as lat_figure, inputs_and_audit
from plot_release_figures import read, save
from verify_final_profiles import digest


PREVIOUS = ROOT/"submission/revision"
ARCHIVE = ROOT/"results/publication"
FROZEN = ("fig01_atlas","fig02_transport","fig05_graphs","fig07_tracks","fig08_worlds",
          "fig10_nuclei","fig11_refinement","s01_holdout","s02_lat_atlas")


def copy_frozen(out):
    """Carry forward the approved figures and move the accepted spectral evidence to S3."""
    proof=read(PREVIOUS/"review/Figure_Provenance.json")
    out.mkdir(parents=True,exist_ok=True)
    matched={}
    for stem in (*FROZEN,"fig06_photons"):
        archive_name=stem if stem!="fig06_photons" else "s03_spectra"
        for fmt in ("pdf","png"):
            source=PREVIOUS/"figures"/f"{stem}.{fmt}"
            assert digest(source)==proof[stem]["sha256"][fmt]
            target=out/f"{archive_name}.{fmt}"
            shutil.copyfile(source,target)
            assert digest(target)==proof[stem]["sha256"][fmt]
            matched[target.name]=proof[stem]["sha256"][fmt]
    return matched


def minor_response():
    with np.load(ROOT/"results/revision/fig04_components.npz") as f:
        fig=response(f["components"])
    replacements = {"(a)  True hadronic intensity": "(a)  True-sky intensity contrast",
                    "(b)  PSF0 expected counts": "(b)  PSF0 folded-count contrast",
                    "(c)  PSF3 expected counts": "(c)  PSF3 folded-count contrast"}
    touched=0
    for ax in fig.axes:
        title=ax.get_title(loc="left")
        if title in replacements:
            ax.set_title(replacements[title],loc="left",pad=5)
            touched+=1
        if ax.get_ylabel()==r"True $C$":
            ax.set_ylabel(r"$C_{\rm true}$")
    assert touched==3
    return fig


def verify_projection(filename, receipt):
    assert filename.is_file()
    proof=read(receipt)
    assert proof["portable_components_sha256"] == digest(filename)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--only",type=int,nargs="+",choices=(3,4,6),default=(3,4,6))
    p.add_argument("--alternatives",type=Path)
    p.add_argument("--verify-frozen",action="store_true")
    p.add_argument("--cache",type=Path)
    p.add_argument("--native",type=Path)
    p.add_argument("--native-coarse",type=Path)
    a=p.parse_args()
    ARCHIVE.mkdir(parents=True,exist_ok=True)
    component=ARCHIVE/"gamma_components.npz"
    receipt=ARCHIVE/"gamma_native.json"
    if a.native:
        if a.cache is None or a.native_coarse is None:
            p.error("Use --cache and --native-coarse with --native")
        capture(ROOT,a.cache,a.native,a.native_coarse,component,receipt)
    if a.verify_frozen:
        write_record(ARCHIVE/"frozen_figures.json",copy_frozen(a.out))
    with plt.rc_context(STYLE):
        if 3 in a.only:
            data,proof,co=inputs_and_audit(ROOT)
            write_record(ARCHIVE/"regional_lat.json",proof)
            if a.alternatives:
                for layout in ("A","B","C"):
                    save(lat_figure(data["early"],data["late"],layout,co), a.alternatives,f"fig03_layout_{layout}")
            save(lat_figure(data["early"],data["late"],co=co),a.out,"fig03_regions")
        if 4 in a.only:
            save(minor_response(),a.out,"fig04_response")
        if 6 in a.only:
            verify_projection(component,receipt)
            if a.alternatives:
                save(gamma_figure(component,shared_scale=True),a.alternatives,"fig06_shared_scale")
            save(gamma_figure(component,ARCHIVE/"gamma_projection.json"),a.out,"fig06_emission")


if __name__=="__main__":
    main()
