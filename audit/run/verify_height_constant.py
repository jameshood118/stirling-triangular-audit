"""Independent conservative height-gap bound using Stoll 1999
On the height constant for curves of genus two, formulas (7.1),
(10.1), (10.2), Theorem 6.1. Arb intervals, not Magma.
"""
from flint import ctx, fmpz_poly, acb, acb_mat, arb
from itertools import combinations
import math
ctx.dps=100
f=fmpz_poly([36,0,12,-6,-18,6,6])
roots=[z for z,m in f.complex_roots() if m==1];assert len(roots)==6
def cubic(roots):
 a,b,c=roots
 return [acb(1),-(a+b+c),a*b+a*c+b*c,-a*b*c]
Y=[];B=[]
for S in combinations(range(1,6),2):
 inds={0,*S}
 s0,s1,s2,s3=[6*v for v in cubic([roots[i] for i in sorted(inds)])]
 t0,t1,t2,t3=cubic([roots[i] for i in range(6) if i not in inds])
 # Stoll's y_{S,S'} quadratic in Kummer coordinates.
 a44=acb(1)
 a34=2*(s2*t0+s0*t2)
 a24=-2*(s3*t0+s0*t3)
 a14=2*(s3*t1+s1*t3)
 a33=(s1*t0-s0*t1)*(s3*t0-s0*t3+s2*t1-s1*t2)+4*s0*s2*t0*t2
 a23=2*(-s1*t1*(s3*t0+s0*t3)+s1*s1*t0*t3+s0*s3*t1*t1-2*s0*t0*(s3*t2+s2*t3))
 a13=2*(-(s3*t0-s0*t3)**2+(s1*t2+s2*t1)*(s3*t0+s0*t3))
 a22=s1*s3*t0*t2+s0*s2*t1*t3-s1*s2*t0*t3-s0*s3*t1*t2+4*s0*s3*t0*t3
 a12=2*(-s2*t2*(s3*t0+s0*t3)+s2*s2*t0*t3+s0*s3*t2*t2-2*(s1*t0+s0*t1)*s3*t3)
 a11=s3*s3*t0*t2+s0*s2*t3*t3+s2*t2*(s3*t1+s1*t3)-(s2*t0+s0*t2)*s3*t3-s2*s2*t1*t3-s1*s3*t2*t2+4*s1*s3*t1*t3
 Y.append([a11,a22,a33,a44,a12,a13,a14,a23,a24,a34])
 # On the Kummer, delta0=0; coefficient vector of y^2 in delta1,...,delta4.
 B.append([s3*t1+s1*t3,-(s3*t0+s0*t3),s2*t0+s0*t2,acb(1)])
Ym=acb_mat(Y);assert not Ym.det().contains(0)
Yi=Ym.inv()
def bound(x):return int(x.upper().ceil().unique_fmpz())
A=max(bound(sum(abs(Yi[i,j]) for j in range(10))) for i in range(4))
bm=max(bound(sum(abs(x) for x in row)) for row in B)
lower=A*A*bm
# Get upper archimedean bound from a nonsingular minor of B.
for I in combinations(range(10),4):
 M=acb_mat([B[i] for i in I])
 if not M.det().contains(0):break
else:raise ValueError("no nonsingular minor")
Mi=M.inv()
binv=max(bound(sum(abs(Mi[i,j]) for j in range(4))) for i in range(4))
ym=max(bound(sum(abs(a) for a in row)) for row in Y)
upper=binv*ym*ym
# Finite primes: c_v >= |16*disc(f)|_v by Stoll Theorem 6.1.
disc=108250992*6**10
assert disc==abs(int(f.discriminant()))
# Telescoping geometric series: 1/3 of local error bound.
# log a < bit_length(a), a >=1. Avoid uncertified transcendental estimates.
C=max((16*disc*lower).bit_length(),upper.bit_length())//3+1
print('Archimedean lower norm ratio >= 1 /',lower)
print('Archimedean upper norm ratio <=',upper)
print('Finite place product lower bound = 1 /',16*disc)
print('Conservative two-sided canonical height gap <',C,flush=True)
assert C<=40
# A regression check of transcription against exact rational doubling
# computed by a separate Cantor arithmetic routine. These checks are
# additional to the identities proved by Stoll, not a substitute for them.
from pathlib import Path
from flint import fmpq
import json
tests=json.loads(Path(__file__).with_name('kummer_doubling_tests.json').read_text())
for a,b in tests:
 x=[acb(arb(fmpq(c))) for c in a]; d=[acb(arb(fmpq(c))) for c in b]
 # Stoll's formula convention for the second coordinate is the
 # negative of the root-sum coordinate in our Cantor conversion.
 # The sign change preserves the sup norm and primitive height.
 x[1]=-x[1];d[1]=-d[1]
 x1,x2,x3,x4=x
 mon=[x1*x1,x2*x2,x3*x3,x4*x4,x1*x2,x1*x3,x1*x4,x2*x3,x2*x4,x3*x4]
 values=[sum(c*m for c,m in zip(row,mon))**2 for row in Y]
 expected=[sum(c*m for c,m in zip(row,d)) for row in B]
 j=next(i for i,w in enumerate(expected) if not w.contains(0))
 assert not values[j].contains(0)
 for v,w in zip(values,expected):assert (v*expected[j]-values[j]*w).contains(0)
print(len(tests),'independent Kummer doubling regression checks PASS')
