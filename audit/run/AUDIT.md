# Atlas–Eisold project: adversarial audit, round 1
19 December 2026

**Status:** The candidate uniqueness proof survived this internal adversarial
audit. Its major computational components were reproduced using alternative
algorithms, and its remaining Magma full-basis dependency was reproduced in
a fresh session with explicit unconditional class-group bounds. The result
is not yet independently reviewed by a human number theorist, nor a
publication or priority claim.

The claim is that for integers n>=6 and m>=1,
S(n,n-3)=m(m+1)/2 iff (n,m)=(14,363), with value 66066.
This is Conjecture 1 in Bazsó, Mező, Pintér and Tengely (2023), using
their index convention binomial(m,2) with m=364. The original proof
candidate is included intact in this bundle. This audit supplies a second
route for its final bound and sieve.

## Attack 1: the algebraic descent and ideal coverage

Rechecked the Stirling polynomial identity; the conic transformation
x=n-2,y=2m+1 and positivity; the Bérczes–Evertse–Győry bound
(log x<10^429912); the sextic field maximality and parity argument;
the Minkowski class group bound; the four square-class generators and
local restrictions; the pair-field norm and trace proof.

NEW: PARI bnfcertify certified the sextic number field's class group
is cyclic of order 2. The independent test uses direct 3-adic residue
characters rather than the earlier manual residue table. It enumerates
all 8^6=262144 elements of the full mod-8 algebra, rather than decomposing
it by cubic CRT. There are 784 distinct squares; all 12 previously
identified classes and their residues mod 24 reappear, with no extra
class. This is a direct reproduction of the local necessary tests,
not a claim that all classes contain integer points.

The earlier standalone exact verifier of the 12 degree-30 fields
was rerun. All 80 conjugation representative ideal patterns, full
coverage of their permitted local exponents, and the exact norm-one
unit and ratio-ideal witnesses pass. There is no reliance on a
hypothetical assertion that the original large class and unit groups
are complete. The finite-index argument from Voutier's certified
height gap applies to any full norm-one logarithmic lattice.

## Attack 2: independent 320-branch logarithmic reduction

verify_log_independent.py uses FLINT row-LLL, rather than PARI column-LLL.
It checks the unimodular change of basis and uses exact rational
inverse-column norms to certify the nonzero form lower bound.
The finite-index packing constant is deliberately increased from
60000^9 to 120000^9; the inverse norm, log ceilings, Matveev constant
and scaling are independently padded. The real algebraic log
evaluations still use Arb certified balls, with fresh root isolation.
The 320 branches all return positive lower bounds.

The worst new upper bound has 1564 decimal digits, instead of 1525.
Both imply the same theorem. The present chain uses only x<10^1564.

The analytic argument was examined separately: large roots of the norm
equation at two real places are nonzero, positive and distinct; the
two possible embeddings at each place give four branches; the relative
unit relation creates a homogeneous ten-term logarithmic form with a
nonzero coefficient from the index quotient. Matveev applies to
positive real algebraic numbers of degree at most 900. The explicit
coefficient-height bound, nonzero log-form inequality, integer
rounding, verified unimodularity, dual lattice inequality and final
contradiction have all been inspected. No additional hypothetical
unit-saturation assumption is introduced.

## Attack 3: independent Jacobian group calculations

All 13 group orders were recomputed from the direct counts of the
curve over F_p and F_(p^2). The group orders show trivial rational
torsion by prime-to-residue-characteristic injectivity.

Independently rebuilt all 13 original reduction tables. Over a prime
field containing a Weierstrass point, move that point to infinity to
obtain an odd-degree model. For the primes with no such rational
point, move to the finite field extension of degree 2 or 6 in which
a root exists. Use Cantor composition and reduction over the odd
model, and the injection of rational Jacobian points into the
extension-field group. For every original table, form a Bezout
combination of the four basis images, certify it has exact order N,
verify the images of the four rational basis divisors, and compare
the complete set of images of all affine curve points with the
recorded residue set, not just the cardinality. Every table passes.

Reconstructed all 22 surviving divisor identities over Q(theta)
using the same odd-model idea and exact rational number-field
arithmetic. Six are rational but nonintegral points; sixteen are
the known signed integral points with x=-3,-2,-1,0,1,2,3,12.
All 10 earlier Kummer bit lengths at 32 times the basis vectors
and their pairwise sums agree exactly.

## Attack 4: remove dependency on Magma's numerical height constants

Use Stoll, On the height constant for curves of genus two (1999),
Theorem 6.1 and formulas (7.1), (10.1), (10.2). For the binary
sextic F=6f, the finite-place product lower bound for duplication
is 1/(16*abs(disc(F))). Verify the ten quadratic y-polynomials
using certified Arb complex roots and the coefficient formulas.
Write y=Y*m (m the ten degree-2 monomials) and y_i^2=B_i*delta
on the Kummer surface, where delta denotes the quartic duplication
map. The invertible 10x10 Y matrix gives
 max|k_i|^4 <= 1341 max|delta_j(k)|
by the four diagonal monomial rows of its inverse and the B row
norms. A nonsingular four-row minor of B likewise gives
 max|delta_j(k)| <= 785085987 max|k_i|^4.
All matrix inversions, nonsingularity and absolute-value bounds
are certified by complex balls. The upper and lower bounds use
only norm inequalities, not numerical maximization.

A regression check initially failed because Stoll's quadratic
formulas use the opposite sign convention for the second Kummer
coordinate relative to our root-sum coordinate. Applying the sign
change to the input and output coordinates resolved the mismatch:
all seven independently calculated rational doubling tests pass.
The sign change preserves sup norms and primitive projective
heights, so it does not change the height bound. This is a useful
example of the audit finding and resolving a convention mismatch.

The telescoping series for canonical height, with multiplier 4,
now gives the conservative uniform **two-sided** bound
 |h_K(D)-hhat(D)| < 23.
This replaces (rather than assumes) the older Magma 6 bound.
There are known historical errata in tighter genus-two height
estimates; using the 1999 discriminant bound and direct archimedean
formulas avoids their dependence in this part of the proof.

Independently computed 64-fold multiples for the ten height inputs
using exact Cantor arithmetic over Q(theta). With the above
height constant, exact rational enclosures and Sylvester's
criterion verify the quadratic form bound
  (9/50) sum(v_i^2) <= hhat(D).
For x>=4, h_K([P-P0])<3 log x+4 by the explicit curve-to-Kummer
coordinate formula. Hence hhat<3 log x+27.

## Attack 5: independent finite box

The second logarithmic bound x<10^1564 yields log x<4692.
Combining this with the new height bound gives
  (9/50) sum(v_i^2) < 3*4692+27.
Since (9/50)*281^2 exceeds the right side, every integer coefficient
has magnitude <=280. The radius-300 box covers them all.

verify_finite_box.cpp implements a second meet-in-the-middle
enumeration with left-pair buckets (not original right-pair buckets)
and a different filter ordering. It covers 601^4=130466162401
vectors, with exact modular arithmetic. Exactly 22 vectors
survive; verify_box_survivors.py verifies the entire set, and the
independent rational divisor identities identify all of them.
The only integral x>=4 is 12. Thus n=14,m=363 and S(14,11)=66066.

## Attack 6: full Mordell–Weil group certification

This is the one remaining major dependency on Magma's proprietary
underlying algorithm. Reran MordellWeilGroupGenus2(J) in a fresh
Magma V2.30-1 calculator session using SetClassGroupBoundMaps with
MinkowskiBound as the final proof bound (explicitly unconditional;
the initial search bound uses BachBound only for discovery).
Returned G=Z^4, finite-index flag true, proved flag true, rank
upper bound 4. An exact assertion confirms the basis returned
is identically the four specified rational divisor differences.
The Magma handbook documents these flags and the class-group bounds.
Fresh script and observed output included. Rank and full saturation
were NOT independently derived outside Magma in this audit.

## Reproduction

The included proof candidate is unchanged, with SHA-256
5aae1132e4b961218a67ffc82471deda989c9f0f354c8603e8dd48f37b36e09b.
Use Python 3 with cypari2 2.2.4, PARI 2.17.2, python-flint 0.9.0,
NumPy/SymPy, and a C++17 compiler. Run bash run_audit.sh
(do not disable assertions). Separately run magma_basis_recheck.m
in a fresh Magma session. The independent audit scripts have
been run individually; the wrapper is for convenience.
The original proof package's other exact analytic/verifier
scripts remain supplied in its prior_certificates subdirectory.

## Remaining responsibility

No counterexample or fatal logical flaw was identified. There are
two routes with different numerical constants and partly independent
software implementations that close the same proof. Before a paper
is published, obtain external mathematical review of the analytic
lemmas, both implementations, and the Magma full group certification.
Independent reproduction by a different researcher is not equivalent
to internal reconstruction by the same AI. The historical source
conjecture is credited in the original package; this audit does
not establish novelty or publication priority.

References:
- Bazsó, Mező, Pintér, Tengely, arXiv:2311.06080 (2023).
- Bérczes, Evertse, Győry, arXiv:1301.7168, Theorem 2.2.
- Bugeaud, Mignotte, Siksek, Stoll, Tengely, arXiv:0801.4459.
- Stoll, On the height constant for curves of genus two,
  Acta Arith. 90 (1999), 183–201,
  https://doi.org/10.4064/aa-90-2-183-201.
- Magma Handbook: https://docs.magma-maths.org/ArithmeticGeometry/HyperellipticCurves/jacobians-number-fields.html
  and https://docs.magma-maths.org/GlobalFields/NumberFieldsAndOrders/ideal-class-group.html.
