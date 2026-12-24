"""Independent odd-model Cantor arithmetic over Q(theta).
Checks all 22 surviving rational divisor identities and the exact Kummer
bit lengths used in the height certificate, with no Magma routines.
"""
from cypari2 import Pari
from fractions import Fraction
from math import lcm,gcd
P=Pari(100_000_000,2_000_000_000)
X=P('x'); f=6*(X**6+X**5-3*X**4-X**3+2*X**2+6)
a=P('a'); q=P.subst(f/6,'x',a)
assert P.polisirreducible(q)
r=P.Mod(a,q); one=r**0; zero=0*one
F=zero
for i in range(7):F+=int(f.polcoef(i))*X**(6-i)*(r*X+one)**i
assert F.poldegree()==5 and P.gcd(F,P.deriv(F)).poldegree()==0
O=(one+zero*X,zero*X)
def monic(u):return u/P.pollead(u)
def exactdiv(a,b):
 q,t=P.divrem(a,b);assert t==0
 return q
def mod(a,u):return P.divrem(a,u)[1]
def bez(a,b):
 v,w,d=P.gcdext(a,b);l=P.pollead(d)
 return v/l,w/l,d/l
def canon(u,v):
 u=monic(u); v=mod(v,u)
 while u.poldegree()>2:
  u=monic(exactdiv(F-v*v,u));v=mod(-v,u)
 assert mod(F-v*v,u)==0
 return u,v
def neg(A):return A[0],mod(-A[1],A[0])
def add(A,B):
 u,v=A;s,t=B
 if u==one:return B
 if s==one:return A
 a,b,d0=bez(u,s);c,e,d=bez(d0,v+t)
 U=exactdiv(u*s,d*d)
 V=mod(exactdiv(c*a*u*t+c*b*s*v+e*(v*t+F),d),U)
 return canon(U,V)
def mul(k,A):
 if k<0:return mul(-k,neg(A))
 B=O
 while k:
  if k&1:B=add(B,A)
  k//=2
  if k:A=add(A,A)
 return B
def point(x,z):
 x=P(str(x));z=P(str(z));t=one/(x*one-r); w=z*t**3
 assert P.subst(F,'x',t)==w*w
 return X*one-t,w+zero*X
def diff(x,z,a,b):return add(point(x,z),neg(point(a,b)))
B=[diff(-2,6,1,-6),diff(0,6,1,-6),diff(-1,6,1,-6),diff(-2,-6,-3,42)]
def lin(v):
 R=O
 for n,A in zip(v,B):R=add(R,mul(n,A))
 return R
W=[(1,-1,0,1),(0,1,1,-1),(0,1,1,0),(1,-1,0,0),(1,1,0,0),(0,-1,1,0),(1,0,1,0),(0,0,0,0),(0,-1,0,0),(1,1,1,0),(0,0,1,1),(1,0,0,-1),(3,0,0,0),(-2,0,1,0),(2,4,1,0),(-1,-4,0,0)]
from math import isqrt
for j,x in enumerate([-3,-2,-1,0,1,2,3,12]):
 z=isqrt(int(P.subst(f,'x',x)))
 for i,s in enumerate([-1,1]):assert lin(W[2*j+i])==diff(x,s*z,0,6)
print('All 16 known integral identities PASS',flush=True)
extra=[(-3,-4,-2,1),(-1,-1,-1,-1),(-1,2,0,-1),(2,-2,1,1),(2,1,2,1),(4,4,3,-1)]
pts=[(x,s*z) for x,z in [(Fraction(-9,5),Fraction(426,125)),(Fraction(2,5),Fraction(762,125)),(Fraction(197,677),Fraction(1881162798,310288733))] for s in [-1,1]]
images=[diff(x,z,0,6) for x,z in pts]
for v in extra:
 j=[i for i,img in enumerate(images) if lin(v)==img]
 assert len(j)==1
 print(v,pts[j[0]],'PASS',flush=True)
assert len({tuple(str(x) for x in A) for A in images})==6
# For degree-2 reduced divisors, convert to original (even-degree) model.
# 2 times the chosen Weierstrass point is the canonical degree-two class.
def rat(a):
 b=P.lift(a)
 if b.type()=="t_POL":
  assert b.poldegree()<=0
  b=b.polcoef(0)
 assert b.type() in ('t_INT','t_FRAC'),b
 return Fraction(str(b))
def kummer(A,return_coords=False):
 u,v=A;assert u.poldegree()==2
 U=monic(sum((u.polcoef(i)*(X-r)**(2-i) for i in range(3)),zero))
 V=mod(sum((v.polcoef(i)*(X-r)**(3-i) for i in range(2)),zero),U)
 assert U.poldegree()==2 and mod(V*V-f,U)==0
 s=-rat(U.polcoef(1)); p=rat(U.polcoef(0))
 v0=rat(V.polcoef(0));v1=rat(V.polcoef(1))
 denom=s*s-4*p;assert denom
 F0=72+12*2*p-6*p*s-36*p*p+6*p*p*s+12*p**3
 # f=6*x^6+6*x^5-18*x^4-6*x^3+12*x^2+36
 k4=(F0-2*(v0*v0+v0*v1*s+v1*v1*p))/denom
 coords=[Fraction(1),s,p,k4]
 if return_coords:return coords
 d=lcm(*(c.denominator for c in coords)); n=[int(c*d) for c in coords]
 assert gcd(*n)==1
 return max(abs(x) for x in n).bit_length()
bits={(0,0):492,(0,1):660,(0,2):2283,(0,3):2150,(1,1):525,(1,2):1534,(1,3):3157,(2,2):1476,(2,3):2820,(3,3):2061}
for i in range(4):
 for j in range(i,4):
  R=B[i] if i==j else add(B[i],B[j])
  b=kummer(mul(32,R))
  print(i+1,j+1,b,flush=True)
  assert b==bits[i,j]
print('All 10 exact Kummer bit lengths PASS',flush=True)

# Independent test inputs for the published Kummer formulas.
import json
from pathlib import Path
tests=[]
for A in [B[0],B[1],B[2],B[3],add(B[0],B[1]),add(B[1],B[2]),add(B[2],B[3])]:
 try:
  a=kummer(A,True); b=kummer(mul(2,A),True)
 except AssertionError:continue # repeated support or special divisor
 tests.append([[str(x) for x in a],[str(x) for x in b]])
assert len(tests)>=4
Path(__file__).with_name('kummer_doubling_tests.json').write_text(json.dumps(tests))
