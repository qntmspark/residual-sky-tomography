# Final-cycle reproduction

The native cache layout and public release checksums are documented in the [Cycle 4 reproduction guide](cycle4-reproduction.md), [Cycle 4 input manifest](../data/manifests/cycle4-inputs.json) and [Cycle 4 derived-product inventory](../data/manifests/cycle4-derived-products.json). The final cycle uses the pinned, corrected HERMES build and Fermitools 2.5.1 already specified there. Run expensive image and detector operations on a native Linux filesystem with adequate scratch storage. This cycle adds 12 molecular radiative products, plus 24 matched LAT folds and two alternate IC folds. It reuses the original event and livetime products.

## Verify and refit the portable archive

Unzip the reviewer reproduction package. Set the Python search path to the included src directory. Set OPENBLAS_NUM_THREADS=1 for reproducible summation and efficient memory use. The versions of the executed Python packages are in the bundled environment receipt. Run these commands from the extracted root.

    python scripts/verify_final_profiles.py --profiles results/final/profiles
    python scripts/lat_final_profile.py --archive results/final/profiles/early/response_bank.npz --out rerun/early
    python scripts/lat_final_profile.py --archive results/final/profiles/SOURCE/response_bank.npz --out rerun/SOURCE
    python scripts/write_final_tex.py --profiles rerun --out rerun/values.tex

The count bank carries the fitted grid, same-domain masks, gas templates, shared source and lepton predictions, independently folded alternate inverse-Compton template, and constant-CO templates at both angular levels. The listed products need no credentials or raw observations for the fit. Optimization, likelihood and profile calculations use double precision from the supplied single-precision templates. Input and output hashes are inventoried separately. The archived likelihoods include amplitudes, conditional active-face amplitude errors, KL distances and nuisance projections even when a quantity is not tabulated in the manuscript. Local fields are finely reconstructed and missing values correspond to excluded cells.

## Regenerate native and figure products

Use the baseline cache paths and products documented in the earlier guides. Set RST_RESEARCH_CACHE and RST_ARCHIVE_CACHE to their absolute native paths. Run the following scripts from the checkout.

    bash scripts/run_final_research.sh radiation
    bash scripts/run_final_research.sh folds
    bash scripts/run_final_research.sh profiles
    bash scripts/run_final_research.sh figures

The fold driver can run while radiation is active. It waits for emission receipts, then uses the actual SOURCE response for both selections on their respective observations. The profiles driver reruns all three transport origins on both levels and observing samples, independently per mask and nuisance profile. It verifies all finest local fields and compares the nominal response design to Cycle 4. The figures driver uses all eleven registered publication figures. Pass a subset through the underlying Python CLI when only one figure is needed. The figure provenance and native receipt ledger identify each additional plotting input.

## Build the publication files

Extract the LaTeX source archive to a fresh directory. Use a standard LaTeX distribution and run the following commands twice for references, or use latexmk. The supplied official MNRAS class is v3.2.

    pdflatex -interaction=nonstopmode -halt-on-error main.tex
    pdflatex -interaction=nonstopmode -halt-on-error supplement.tex
    pdflatex -interaction=nonstopmode -halt-on-error figure_review.tex
    pdflatex -interaction=nonstopmode -halt-on-error letter.tex

The original build used the Codex LaTeX wrapper's native Tectonic engine. The article, supplement, editorial letter and figure review have independent entry points. The source archive contains the figure PDFs and has no nested data paths or project dependencies.
