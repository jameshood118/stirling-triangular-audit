# Stirling-Triangular Uniqueness — Clean-Room Audit Rig

> You've been hit by... you've been hit by... **The Original Generalist.**

I don't do "vibes-based" math reviews, and I don't take a PDF's word for it when someone hands me a computer-assisted proof candidate. **Match the box on the paper to the box on the screen.**

When Brian Eisold dropped `Eisold_Stirling_Triangular_Review_Package.zip` — his 19 December 2026 AI-assisted proof candidate for Conjecture 1 of Bazsó, Mező, Pintér, and Tengely ($S(n, n-3) = \binom{r}{2} \iff (n, r) = (14, 364)$, common value `66,066`) — we didn't just nod politely. We built a fresh ext4 box, locked the Python deps, verified the hashes, and pulled the trigger on every single script that doesn't require a proprietary Magma license[cite: 5, 18].

No magic. No hand-waving. Just bare-metal receipts.

## What Actually Passed (Zero Diff, Exit 0)

Everything inside this repo ran with **Python and C++ assertions turned ON** (no `python -O`, no `-DNDEBUG`) inside an isolated Ubuntu WSL2 `.venv` (`Python 3.12.3`, `cypari2==2.2.4`, `python-flint==0.9.0`, `numpy==2.3.5`, `sympy==1.14.0`, `g++ -std=c++17 -O3`)[cite: 18, 19]:

* **Package Integrity (`SHA256SUMS`):** 6/6 OK before a single line of code touched the CPU[cite: 20].
* **Main Audit Wrapper (`bash run_audit.sh`):** Exited `0`. `diff -u` against the package's recorded `reproduction_run.log` came back **empty** (byte-for-byte match)[cite: 19].
  * Sextic class group order `2`, 3-adic characters, and mod-8 square-residue count (`784` from `262,144` inputs) giving all 12 square classes[cite: 19].
  * All 80 norm ideal orbits verified across the 12 pair fields without leaning on full class groups or unit saturation in the degree-30 fields[cite: 19].
  * All 320 independent FLINT lattice reductions certifying $x < 10^{1564}$[cite: 19].
  * All 13 good-prime Jacobian group orders (`503` down to `13`) and full affine residue sets, confirming trivial rational torsion[cite: 19].
  * Exact Kummer bit lengths at `64x`, two-sided canonical height gap `< 23`, height form lower bound $\ge \frac{9}{50}\sum v_i^2$, and finite-box radius $|v_i| \le 280$[cite: 19].
  * Meet-in-the-middle C++17 box sieve over $[-300, 300]^4$ (`130,466,162,401` vectors; `258,307,830` first-prime hits) returning the exact **22 surviving vectors**, all verified by independent rational arithmetic[cite: 19].
* **Supplementary Verifiers (`verify_global_descent.py`, `verify_pair_inputs.py`, `local_bad.py`):** Exited `0`. `diff -u` against `supplementary_run.log` came back **empty** (byte-for-byte match)[cite: 21].
* **Committed Local Receipts:** See `logs/reproduction_local.log` and `logs/supplementary_local.log` (SSH-signed commit `d9a8a7a`).

## What Is Still Open (The Seam — Not Laundered)

We keep the Imaginary Axis visible. Passing `run_audit.sh` is **not** a claim of independent peer review or full formalization:

* **Magma `V2.30-1` Dependency (Lemma 8):** `MordellWeilGroupGenus2` (via `magma_basis_recheck.m`) remains the principal un-reimplemented software dependency for full Mordell–Weil rank and saturation certification[cite: 11, 18]. It was **not** rerun inside this WSL2 clean-room pass.
* **Specialist Mathematical Review:** The six external review priorities in Appendix A of Brian's draft still need eyes from a genus-2 / computational number theory specialist[cite: 15].

## Reproduce It Yourself

1. Clone this repo into a clean Linux/WSL2 ext4 directory.
2. Drop Brian Eisold's `Eisold_Stirling_Triangular_Review_Package.zip` into `audit/`.
3. Verify the environment with `uv` (`cypari2==2.2.4`, `python-flint==0.9.0`, `numpy==2.3.5`, `sympy==1.14.0`) and `g++` (C++17)[cite: 18].
4. Extract inside Linux (avoid Windows pre-extraction and `Zone.Identifier` sidecars), check `sha256sum -c SHA256SUMS`, and run `bash run_audit.sh` with assertions enabled[cite: 18].
5. Run `bash scripts/precheck.sh` to verify XML context integrity and zero sidecar contamination.

## Attribution & Custody

* **Conjecture:** A. Bazsó, I. Mező, Á. Pintér, and Sz. Tengely (`arXiv:2311.06080`, `doi:10.1142/S1793042125500137`)[cite: 16].
* **Review Package & Draft:** Brian Eisold (AI-assisted draft with ChatGPT/Atlas, 19 December 2026 — provisional authorship, no priority or peer-review claim)[cite: 16].
* **Clean-Room Verification Harness:** James Jerrell Hood / Saiph House LLC (`#InOmniaParatus` `#HumanOS` `#VerifiedGeneralist`).
