# The 66066 Stirling–triangular uniqueness problem
## Complete computer-assisted proof candidate — 19 December 2026

Brian Eisold / Atlas collaborative research record. The original conjecture is
Conjecture 1 of Bazsó, Mező, Pintér and Tengely (2023), arXiv:2311.06080.
Their triangular index is m+1 in our notation. This is a proof candidate,
not an independently peer-reviewed result or a claim of priority.

**Claim.** For integers n>=6 and m>=1, S(n,n-3)=m(m+1)/2 if and only
if (n,m)=(14,363). S(14,11)=66066.

## 1. Reduction and earlier certified inputs

The Stirling identity
 S(n,n-3)=binom(n,4)+10 binom(n,5)+15 binom(n,6)
          =n(n-1)(n-2)^2(n-3)^2/48
gives, with x=n-2>=4, y=2m+1,
 f(x)=6y^2,  f(X)=X^6+X^5-3X^4-X^3+2X^2+6.
The curve used for Jacobian computations is z^2=6f(x), z=6y.

The prior packages under prior_certificates/ are required supporting
certificates. Their historical status statements refer to earlier runs;
the gap in their final global step is addressed here.

* atlas_eisold_global_bound.zip: the Bérczes–Evertse–Győry Theorem 2.2
  bound log x < 10^429912; exact sextic arithmetic, maximality, parity
  descent and class-group 2-rank bound using 67 Minkowski prime ideals
  and 66 independent relations.
* atlas_eisold_twelve_class_descent.zip: generators -1, theta^2-9,
  theta^2-12 theta, theta^2+1; the dimension bound and independent
  elements, exact local exclusions at 2 and 3, and twelve possible
  square classes for x-theta in K=Q(theta). Write the surviving
  representative delta=(a-theta)*g_k, g_0=1, g_2=theta^2-9,
  g_4=theta^2-12 theta. Replace (0,4) by (12,0) and (3,2) by (-3,0)
  using exact square factors. Exact residue data and all tests are
  included in the supporting package.
* atlas_eisold_relative_log_reduction.zip: pair-field and real-root
  calculations, necessary relative norm/trace conditions. The
  historical unit-group timeout and proposed method are superseded by
  sections 2–5 below.
* atlas_eisold_mordell_weil.zip: observed Magma certification of the
  rank-four Jacobian basis.
* atlas_eisold_height_certificate.zip: observed Magma height constants
  and exact rational verification of the lower quadratic bound
  (9/50)||v||^2 <= hhat([P-P0]) < 3 log x + 10 for integer x>=4.
* atlas_eisold_bounded_lattice_sieve.zip: exact finite sieve for
  v in [-500,500]^4, using thirteen cyclic Jacobian group reduction
  tables. All 22 surviving vectors have been identified; six are
  rational but nonintegral points. The sole integral x>=4 is 12.
  Thus a hypothetical new integral solution must have x>10^6539.
  The C++ finite enumerator, exact rational verification and original
  Magma group-map computations are supplied.

## 2. Exact arithmetic avoiding complete class and unit groups

For any solution x, write x-theta=delta*xi^2. For a pair of distinct
roots theta_i,theta_j, set s=theta_i+theta_j, p=theta_i theta_j,
D=s^2-4p. The field F=Q(s) has degree 15 and signature (3,6);
p and the symmetric products belong to F. Set d=delta_i delta_j and
E=F(r), r^2=d. Each of the twelve fields E has degree 30 and
signature (6,12). The even defining polynomials used in the exact
certificates have involution bar:t -> -t fixing F.

A=2x-s+2r xi_i xi_j is integral: the square of r xi_i xi_j is
(x-theta_i)(x-theta_j), an algebraic integer. It satisfies
 A bar(A)=D,  A+bar(A)=4x-2s.
The norm of D in F is -108250992, the discriminant of f.

Factor (D) in E. A bar(A)=D fixes the sum of prime ideal
exponents; at involution-fixed primes each exponent is half the
exponent in (D). At split norm-3 primes of odd valuation, the minimum
of the two exponents is determined by the valuation of the trace,
which is constant on the surviving residue class x mod 24. The
valuation at a split prime over 101 is one, so conjugation pairs
the ideals without fixed points. Orient that single prime pair to
enumerate just one representative per orbit. This gives 80 patterns
in total, not 80 candidate integer points.

For each such I, the exported exact data contain a positive integer
h and gamma of norm one, with (gamma)=(I/bar I)^h, up to choosing
the conjugate orientation. We may replace A by bar(A) if necessary.
For B=A/bar(A), u=B^h/gamma is an exact norm-one unit. This avoids
having to prove that I is principal, or that its generator has the
right relative norm. The only necessary input is the certified ratio
ideal identity. All 80 identities have been independently checked
by verify_exact_data.py, as have all exported relative units, the
quadratic extension identities, and the exhaustive enumeration of
the ideal orbits. The class-group computations used to discover
these witnesses may use PARI's default settings; none of their
completeness or GRH-dependent assertions is relied upon.

## 3. Finite-index unit subgroup instead of full saturation

The norm-one unit group of E has free rank 17-8=9 (the square
of each embedded F-unit is in the norm image). Select nine certified
norm-one units epsilon_i. At one archimedean embedding above each
F-place take the logarithms of absolute values. The 9x9 matrix U
of these column vectors has nonzero determinant, certified by Arb
interval arithmetic. Thus these units generate a finite-index
subgroup in the relative norm-one logarithmic lattice.

We bound its index without computing the full unit basis.
Voutier's explicit lower bound (as stated in Lemma 4.2, Bugeaud,
Mignotte, Siksek, Stoll, Tengely, arXiv:0801.4459) gives
 deg(alpha) h(alpha) >= (1/4)(log log 30 / log 30)^3 > 1/1000
for a nontorsion unit in E. For a norm-one unit the nine coordinates
ell have weights 1,1,1,2,2,2,2,2,2, and
 h(alpha)=(sum w_i |ell_i|)/30 <= ||ell||_2/5.
Hence nonzero vectors in the full relative lattice have norm
>1/6000. Open cubes centered at these vectors with side 1/60000
are disjoint (their diagonal is 3/60000). Consequently the
covolume of the full lattice is at least (1/60000)^9.
The finite index is at most J=ceil(|det U|*60000^9), where the
ceiling uses a rigorous upper interval endpoint. Let k be the
order of u in the quotient modulo torsion; 1<=k<=J. Then
 u^k=zeta product epsilon_i^b_i with integers b_i and torsion zeta.
Absolute-value logs annihilate zeta. No unit saturation is needed.

For every embedding, |A|,|bar A|<=4x+28<=11x (x>=4, root bound 7).
Since B=A^2/D, with inverse bar(A)^2/D, the absolute logarithm
of B is bounded by 2(log x+3)+|log |D||. Let R bound the infinity
norm of U^-1 and let C0 bound the maximum absolute logs of D
plus gamma plus 20, as computed with balls. For L>log x, put
 M=J R (2 h_max L+h_max C0+C0)+J.
The coefficient vector of the relative unit relation is bounded
by M, as is k itself, for every I in that field.

## 4. The logarithmic form and explicit starting bound

At each real embedding of F, the pair of roots is complex
conjugate theta=a+ib. Choose the E-embedding sending A to its
large positive root
 A_big=4x-2s+2 b^2/(sqrt((x-a)^2+b^2)+x-a).
For x>=100 the remainder is at most 49/(x-7). The three real
pair sums are separated by more than 2 (exact Sturm verification
in the prior package). Thus at two distinct real places the large
values are unequal and, by the root bound, satisfy
 0<|log(A_sigma/A_tau)|<20/x.
Choose one of the four possible signs for the two embeddings
above those places. Because B=A^2/D, the unit identity gives
 Lambda=sum b_i log|sigma(epsilon_i)/tau(epsilon_i)|
       + k(log|sigma(gamma)/tau(gamma)|+h log|sigma(D)/tau(D)|)
       =2hk log(A_sigma/A_tau).
Therefore 0<|Lambda|<40 h J/x. This is a homogeneous ten-log
form with ten integral coefficients and not an inhomogeneous
form requiring exact principal generators.

To avoid a computationally enormous initial lattice, first use
the standard real-field Matveev explicit product-minus-one
bound. The positive algebraic logarithm arguments lie in the
compositum of two real embeddings of E, of degree at most 900.
For a polynomial expression with rational coefficients in t,
clear denominators Q and use the sum S of the absolute integer
coefficients and the root bound R0=1+max |coefficients| of
the defining polynomial. The integer
 bitlen(Q)+bitlen(S)+29*bitlen(R0)
bounds its absolute logarithmic height. The triangle/product
inequalities for heights give a common upper bound H for the
ten arguments, including the product involving the h-th power
of the D-ratio, as implemented in reduce_field.py. Each
Matveev height parameter is bounded by 900H, including absolute
real logarithm, and the number of nontrivial arguments is <=10.
The deliberately rounded-up constant
 Cmat=2*30^13*10^5*900^2*10*(900H)^10
dominates the usual real-field product-minus-one constant
 1.4*30^(t+3)*t^4.5*Dfield^2*(1+log Dfield)*prod A_i.
The previous general bound log x<10^429912 produces M0
via the coefficient formula. For |Lambda|<1,
 |exp(Lambda)-1|<=3|Lambda|<120 h J/x.
If |Lambda|>=1, the inequality x<40 h J already suffices.
Matveev therefore implies
 log x < Cmat*(1+bitlen(M0))+bitlen(120 h_max J)+1.
Zero coefficients or arguments equal to one can be removed.
All bounds are computed with integers.

## 5. Certified logarithmic lattice reduction (all 320 branches)

Using the reduced log x bound, compute M anew. For each of the
80 ideal patterns and four real-embedding sign choices, take
C=10^(10*digits(M)+10). Arb root isolation and real balls give
unique exact rounded integers a_i=round(C lambda_i), for
all ten logarithm coefficients including the gamma/D term.
Choose any nonzero a_i as the last coefficient if necessary.
Use the ten-dimensional lattice with first nine rows/coordinates
recording coefficients and final coordinate their scaled
logarithmic sum. In the column-basis convention P, the
lattice vector is P*c with c=(b_1,...,b_9,k) (permuted if
necessary). It is nonzero since k>=1 and P has nonzero determinant.

PARI qflll produces a unimodular matrix T verified by exact
determinant. Let L=P*T. Its adjugate is checked exactly by
L adj(L)=det(L) identity. Every nonzero vector v in the lattice
has a nonzero integer coordinate in L^-1 v, so
 ||v||^2 >= det(L)^2 / Hdual
where Hdual is the maximum squared row norm of adj(L).
The first nine coordinates are bounded by M. Subtract their
possible contribution 9 M^2 from this lower bound, take an
integer square-root lower bound, and subtract the maximum
rounding error 10 M/2 (with an additional safety margin).
The result lo is an integer lower bound for C |Lambda|.
All 320 tests returned lo>0. Consequently
 x <= floor(40 h J C/lo)+1.
All listed bounds are <10^1525; the cases x<100 are covered by
the earlier sieve directly. The actual table is in final_summary.log.

The numerical log evaluations are interval-certified; the
lattice determinant, adjugate and lower bound are exact integer
arithmetic. No assertion about LLL's approximation quality,
or the completeness of any computed unit or class group, is
needed. Float rank selection only proposes units; the certified
nonzero determinant is what proves independence.

## 6. Close the proof chain

Any solution with x>=4 has x<10^1525 by section 5 (including
x<100). Therefore log x<4575, and the earlier height bound
implies (9/50)||v||^2 < 3*4575+10. In particular each
coordinate is strictly less than 277 in absolute value. The
certified finite box [-500,500]^4 covers every such vector.
The only surviving integral x>=4 is 12, so f(12)=6*727^2
and y=727, n=14, m=363. Independently,
 S(14,11)=363*364/2=66066.
This proves the stated claim if the supplied computations
and mathematical chain withstand external verification.

## Reproduction and limits

Python 3.11+ with cypari2 2.2.4 (PARI 2.17.2), python-flint
0.9.0 (Arb), NumPy, and SymPy. Run the standalone exact check:
 python verify_exact_data.py
Then for each field run:
 python reduce_field.py FIELD_KEY
Finally:
 python verify_summary.py
Or run bash run_all.sh. Do not disable assertions. The original
exact witness generation scripts are also included (optional and
expensive); they are unnecessary for verification. All twelve
exact data sets and all 320 recorded bounds are supplied, with
calculation logs. The finite-sieve, descent and height rational
rechecks were rerun. The original Magma certified rank/basis,
height constants, group tables and rational divisor identities
are retained as supporting computations; those Magma underlying
algorithms have NOT been independently reimplemented here.
Reproduce their scripts in a licensed Magma installation and
audit the reasoning before publication. The earlier packages are
historical snapshots and contain intermediate exploratory claims,
not additional assumptions of the proof.

References:
- Bazsó, Mező, Pintér, Tengely, Singmaster-type results for Stirling
  numbers and some related diophantine equations:
  https://arxiv.org/abs/2311.06080, Conjecture 1.
- Bérczes, Evertse, Győry, Effective results for hyper- and
  superelliptic equations over number fields:
  https://arxiv.org/abs/1301.7168, Theorem 2.2.
- Bugeaud, Mignotte, Siksek, Stoll, Tengely, Integral points on
  hyperelliptic curves: https://arxiv.org/abs/0801.4459, Lemma 4.2.
- E. M. Matveev, An explicit lower bound for a homogeneous rational
  linear form in logarithms of algebraic numbers II (2000);
  conventional real-field product-minus-one formulation as in
  Bugeaud, Luca, Mignotte, Siksek and related texts.
