# Stirling–triangular uniqueness: external review package

19 December 2026 — Brian Eisold, AI-assisted research draft (provisional authorship)

This package accompanies the 12-page mathematical manuscript. It is a computer-assisted proof candidate for Conjecture 1 in Bazsó, Mező, Pintér and Tengely, arXiv:2311.06080 (2023), DOI 10.1142/S1793042125500137. Their triangular index is 364, while the manuscript uses m = 363. Neither publication, priority, nor independent peer review is claimed.

## Files

- Eisold_Stirling_Triangular_Uniqueness_Review_Draft.pdf — manuscript.
- Eisold_Stirling_Triangular_Uniqueness_Review_Draft.tex — complete editable LaTeX source.
- atlas_eisold_kobayashi_audit.zip — original audit archive with independent reconstruction scripts, logs, and nested original proof archive. Historical conclusions refer to earlier stages; the manuscript supplies the consolidated proof chain.
- reproduction_run.log — fresh execution of the complete audit wrapper for this review package; exit status 0, all assertions enabled.
- supplementary_run.log — fresh executions of the initial exact field/global-bound verifier, pair input/real-root verifier, and independent-character and local-descent checks.
- SHA256SUMS — checksums of the above files plus this README.

## Rebuild manuscript

The source depends on standard LaTeX packages: geometry, fontenc, lmodern, amsmath, amssymb, amsthm, booktabs, microtype, longtable, hyperref, fancyhdr. With a complete TeX Live installation, run pdflatex on the .tex file twice.

## Reproduce verifier

Tested on Python 3.12.16, PARI 2.17.2, cypari2 2.2.4, python-flint 0.9.0, NumPy 2.3.5, SymPy 1.14.0, g++ 14.2.0. Install compatible Python packages and PARI development headers/system dependencies as appropriate. The certificate does not need to regenerate its degree-30 class/unit groups. Do not use Python -O or compile with -DNDEBUG. Use a clean working directory.

    mkdir audit
    unzip -q atlas_eisold_kobayashi_audit.zip -d audit
    cd audit
    bash run_audit.sh

A fresh run of the above wrapper in the manuscript environment returned exit status 0 and regenerated the 320-branch log bound of x < 10^1564, the independent height form, the 13 reduction tables, the exact finite-box search with 22 survivors, and the rational divisor checks. See reproduction_run.log. The 130,466,162,401-vector search uses a meet-in-the-middle modular join, not brute-force enumeration of every vector.

The supplementary input verification scripts are inside audit/proof_candidate/prior_certificates after running the wrapper:

    mkdir -p supplemental/global supplemental/pair supplemental/local
    unzip -q proof_candidate/prior_certificates/atlas_eisold_global_bound.zip -d supplemental/global
    unzip -q proof_candidate/prior_certificates/atlas_eisold_relative_log_reduction.zip -d supplemental/pair
    unzip -q proof_candidate/prior_certificates/atlas_eisold_twelve_class_descent.zip -d supplemental/local
    python supplemental/global/verify_global_descent.py
    python supplemental/pair/verify_pair_inputs.py
    python supplemental/local/local_bad.py

Those commands were also executed and passed; see supplementary_run.log. Further historical scripts and optional data-discovery scripts are inside the nested archives.

## Remaining software verification dependency

In a separately installed Magma instance, execute audit/magma_basis_recheck.m. The included observed output from Magma V2.30-1 records a full rank-four group, both proof flags true, and exact ordered basis verification, using MinkowskiBound for the final class-group proof bound. That Magma computation was reproduced in the earlier audit but was not rerun in the current wrapper execution. Independent implementation of Magma's rank and saturation algorithms has not been done; this is the main remaining computational trust dependency. Do not mistake the audit wrapper's successful exit for independent verification of this dependency.

## Attribution and review

Brian initiated and directed the investigation, while ChatGPT (Atlas) generated the detailed arguments, code, computations, internal audit and manuscript. Authorship is provisional until a human author reviews the work and takes responsibility. The conjecture is due to the published authors cited in the manuscript. This package has not been submitted or sent to any external party. Please review every mathematical implication and computational certification before making a proof, originality, or priority claim.
