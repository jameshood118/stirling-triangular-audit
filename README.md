# Stirling-Triangular Uniqueness — Clean-Room Verification & Zenodo Archive

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25608268.svg)](https://doi.org/10.5281/zenodo.25608268)


> Brian — ran a clean-room reproduction on Eisold_Stirling_Triangular_Review_Package.zip in an isolated Ubuntu WSL2 environment with pinned dependencies (Python 3.12.3, cypari2 2.2.4, python-flint 0.9.0, numpy 2.3.5, sympy 1.14.0, g++ -std=c++17 -O3), assertions enabled.
>
> Results:
> - SHA256SUMS: 6/6 OK
> - Unmodified run_audit.sh: exited 0, zero diff against your reproduction_run.log (sextic class group order 2, 12 square classes, 80 ideal orbits, 320 FLINT lattice bounds x < 10^1564, 13 reduction tables, Kummer height gap < 23, 130,466,162,401-vector sieve, exact 22 survivors)
> - Supplementary verifiers (verify_global_descent.py, verify_pair_inputs.py, local_bad.py): exited 0, zero diff against your supplementary_run.log
>
> Committed the signed local logs here: https://github.com/jameshood118/stirling-triangular-audit
>
> As you noted in README.md, the only remaining un-reimplemented piece on my side is the external Magma V2.30-1 run of magma_basis_recheck.m for Lemma 8's Mordell–Weil full rank and saturation certification. Everything else reproduced byte-for-byte. Nice work packaging this cleanly.

---

## Authorship, Verification & AI Provenance

* **Primary Author (Creator):** Brian Eisold — initiated and directed the inquiry, original numerical exploration, adversarial review, and review package curation. Published with the author's explicit authorization (December 24, 2026).
* **Organizer, Researcher & Independent Verification (Contributor):** James Jerrell Hood (Saiph House LLC) — executed the isolated Ubuntu WSL2 clean-room reproduction, verified hashes and logs, and curated this GitHub/Zenodo archive.
* **AI Assistance Disclosure:** As documented in the review draft (`docs/Eisold_Stirling_Triangular_Uniqueness_Review_Draft.pdf`), ChatGPT (referred to as Atlas in the collaboration) assisted Brian Eisold in generating mathematical arguments, code, computations, and manuscript text.
* **Conjecture Credit:** Conjecture 1 (*S(n, n-3) = C(r, 2)* iff *(n, r) = (14, 364)*, common value `66066`) is credited solely to A. Bazsó, I. Mező, Á. Pintér, and Sz. Tengely (*Int. J. Number Theory* 21 (2025), 257–269; arXiv:2311.06080).

## Clean-Room Verification Summary

* **Environment:** Ubuntu 24.04.3 LTS (WSL2), Python `3.12.3`, `cypari2==2.2.4`, `python-flint==0.9.0`, `numpy==2.3.5`, `sympy==1.14.0`, `g++ -std=c++17 -O3` (assertions enabled; no `-O` or `-DNDEBUG`).
* **Integrity Check:** `sha256sum -c SHA256SUMS` returned `6/6 OK`.
* **Main Audit (`audit/run/run_audit.sh`):** Exited `0`, byte-for-byte match (zero diff) against `audit/pkg/reproduction_run.log` (`logs/reproduction_local.log`).
* **Supplementary Verifiers:** `verify_global_descent.py`, `verify_pair_inputs.py`, and `local_bad.py` exited `0`, byte-for-byte match against `audit/pkg/supplementary_run.log` (`logs/supplementary_local.log`).
* **Open External Seam:** Magma V2.30-1 `magma_basis_recheck.m` (Lemma 8 Mordell–Weil full rank and saturation certification) remains outside the open-source clean-room wrapper and has not yet been independently reimplemented.

## Repository Layout

* `docs/Eisold_Stirling_Triangular_Uniqueness_Review_Draft.pdf` — Author's review manuscript (19 December 2026)
* `audit/pkg/` — Unmodified review package and recorded baseline logs
* `audit/run/` — Extracted audit harness and prior certificate archives
* `logs/reproduction_local.log` & `logs/supplementary_local.log` — Signed clean-room verification logs
* `.zenodo.json` & `CITATION.cff` — Machine-readable Zenodo and GitHub citation metadata

## License & Citation

This repository and verification archive are licensed under **Creative Commons Attribution 4.0 International (CC-BY-4.0)**. See `LICENSE` and `CITATION.cff` for attribution details.
