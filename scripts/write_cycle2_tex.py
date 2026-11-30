"""Populate the MNRAS working draft from the exact Cycle 2 numerical results."""
import argparse
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(source, target, period):
    observed=read(source/period/"lat_fit.json")
    sims=read(source/"simulations/graph_cycle2.json")
    nu=read(source/"neutrinos/dr2_reconstructed_response.json")
    counts=sum(observed["observation"]["counts_by_energy"])
    days=observed["observation"]["selected_good_time_seconds"]/86400
    delta=-observed["conditional_model_distance"]["delta_deviance_alt_minus_first"]
    test=sims["detection"]["transport"]["fractions"]
    base=sims["classifications"]["bank"]["unconditional_balanced_accuracy"]
    graph=sims["classifications"]["graph"]["unconditional_balanced_accuracy"]
    combined=sims["classifications"]["combined"]["unconditional_balanced_accuracy"]
    i=[sims["method_order"].index(x) for x in ("v3_graph_bank","template_bank")]
    nfw=nu["template_metrics"]["nfw"]["ra_identifiable_fraction_reco"]*100
    template=nu["projected_cosines"]["matrix"][1][2]
    abstract=(f"The fitted LAT sample includes {counts:,} selected photons. "
              f"Held-out transport detection was {test[i[0]]:.1%} for graph-regularized scores "
              f"and {test[i[1]]:.1%} for an independent conventional template bank. "
              f"Combined graph and template classification reached {combined:.1%} balanced accuracy. ")
    summary=(f"The fitted LAT sample has {counts:,} photons across {days:.1f} days of selected good time. "
             f"The Gamma-Optimized design lowers the fitted deviance by {delta:.1f} relative to Base Min "
             "when both use the same likelihood and source grouping. "
             "The families are nonnested, and this count-space difference is conditional on both template sets. "
             "Fig.~\\ref{fig:lat} shows the signed Galactic atlas.\n\n"
             f"In the independently generated held-out skies, balanced accuracy was {base:.1%} for "
             f"conventional template-bank features, {graph:.1%} for graph features, and "
             f"{combined:.1%} for the combined classifier. "
             "The alternate foreground and transport classes overlap substantially. "
             "The selection-conditioned operating characteristics are tabulated separately.\n\n"
             f"The reconstructed IceTracks response retains {nfw:.1f} percent of local information "
             f"for the NFW morphology after the conditional right-ascension projection. The "
             f"two reconstructed KRA templates have projected cosine {template:.5f}. "
             "These results use aggregate reconstructed bins and the public response tables.\n")
    track_figure="neutrinos/physical_template_response.pdf"
    if not (source/track_figure).exists():
        track_figure="neutrinos/dr2_reconstructed_response.pdf"
    figures=[
        (period+"/lat_residual_atlas.pdf","lat",
         "LAT residual atlas. Each row combines four reconstructed-energy bins. "
         "The response-folded Base Min family is shown. Exposure is evaluated at channel centres."),
        ("simulations/held_out_classification.pdf","classification",
         "Confusion matrices for separate held-out emission families, including inconclusive assignments."),
        (track_figure,"tracks",
         "Binned IceTracks response information and projected shape correlations. "
         "The point-source tutorial remains a separate benchmark."),
    ]
    p=source/"physical"/"hermes_corrected_density.json"
    if p.exists():
        coord=read(p)
        cr=read(source/"physical"/"cosmic_ray_spectra.json")
        p_error=cr["published_density_comparison"]["base_public_input"]["protons"]["median_fractional_error"]
        he_error=cr["published_density_comparison"]["base_public_input"]["helium"]["median_fractional_error"]
        abstract+="Twenty-six DRAGON2 runs and physically normalized gamma-ray and neutrino maps test sensitivity to the propagation inputs. "
        summary+=("\nThe DRAGON2 and HERMES interface was checked against independent "
                  "bilinear interpolation of the released grid convention. "
                  f"The corrected reader gave a maximum fractional difference of "
                  f"{coord['max_relative_error']:.2g} across the check coordinates. "
                  f"Median deviations from the conventional release were {p_error:.2%} for "
                  f"protons and {he_error:.2%} for helium over the checked local energy range. "
                  "The original radial prescription kept the conventional source input, "
                  "and the corresponding local spectra differ from the radial release. "
                  "Fig.~\\ref{fig:emission} shows the original photon and neutrino predictions.\n")
        figures.append(("physical/emission_maps.pdf","emission",
            "Original Galactic emission predictions from the conventional and radial-diffusion calculations. "
            "The plotted intensity is $E^2 I$ in GeV m$^{-2}$ s$^{-1}$ sr$^{-1}$. "
            "The 30 TeV photons include pair-production absorption. The neutrino maps use the interaction-table production convention."))
    p=source/"lat104_original"/"lat_fit.json"
    if p.exists():
        original=read(p)
        dev=original["models"]["trial_base"]["poisson_deviance_in_selected_voxels"]
        alternative=original["models"]["trial_radial"]["poisson_deviance_in_selected_voxels"]
        summary+=(f"\nOriginal conventional and radial maps yield fitted deviances of {dev:,.1f} and "
                  f"{alternative:,.1f} on the same two-year observations. This comparison uses "
                  "the same exposure, energy bins, fitted sky, and grouped source components. "
                  "The ordering reverses relative to the released baselines. ")
        xco=source/"lat104_xco"/"lat_fit.json"
        if xco.exists():
            x=read(xco)["models"]
            conv=x["trial_base_xco"]["poisson_deviance_in_selected_voxels"]
            rad=x["trial_radial_xco"]["poisson_deviance_in_selected_voxels"]
            summary+=(f"Using the published radial CO conversion gives {conv:,.1f} and {rad:,.1f}. ")
        summary+=("The diffuse resolution test shows substantial molecular-emission morphology sensitivity. "
                  "These comparisons depend on the gas, lepton and resolution assumptions.\n")
    p=source/"neutrinos"/"physical_template_response.json"
    if p.exists():
        nu=read(p)["projected_cosines"]
        i,j=[nu["labels"].index(n) for n in ("dragon_conventional","dragon_radial")]
        summary+=(f"\nThe two original HERMES neutrino morphologies have a reconstructed projected cosine "
                  f"of {nu['matrix'][i][j]:.5f} over 10--100~TeV. Their normalization and the flavor "
                  "conversion are left outside this conditional shape test.\n")
    blocks=[]
    for filename,label,caption in figures:
        if not (source/filename).exists():
            raise ValueError(filename)
        blocks.append("\\begin{figure*}\n\\includegraphics[width=\\textwidth]{"+filename+"}\n"
                      "\\caption{"+caption+"}\\label{fig:"+label+"}\n\\end{figure*}")
    target.write_text("\\newcommand{\\CycleTwoAbstract}{"+abstract.replace("%",r"\%")+"}\n"
                      "\\newcommand{\\CycleTwoResults}{"+summary.replace("%",r"\%")+"}\n"
                      "\\newcommand{\\CycleTwoFigures}{\n"+"\n".join(blocks)+"\n}\n",encoding="utf-8")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,default=Path("results/cycle2"))
    p.add_argument("--target",type=Path,default=Path("manuscript/cycle2_results.tex"))
    p.add_argument("--period",default="lat52")
    a=p.parse_args()
    write(a.results,a.target,a.period)


if __name__=="__main__":
    main()
