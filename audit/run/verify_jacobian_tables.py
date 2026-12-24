"""Independent check of all recorded modular Jacobian group maps.
No Magma, no precomputed group law tables: Cantor on an odd-degree
model over the smallest extension containing a Weierstrass point.
"""
from pathlib import Path
from math import gcd
from cypari2 import Pari
import sys
P=Pari(100_000_000)
X=P('x')
f=6*(X**6+X**5-3*X**4-X**3+2*X**2+6)
root=Path(__file__).resolve().parent
table=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/'atlas_eisold_lattice_sieve/modular_tables.txt'
lines=table.read_text().splitlines()
assert int(lines[0])==len(lines)-1
def egcd(a,b):
 if b==0:return abs(a),1 if a>=0 else -1,0
 g,x,y=egcd(b,a%b)
 return g,y,x-(a//b)*y
for line in lines[1:]:
 row=list(map(int,line.split())); p,N,*_=row
 Bco=row[2:6]; nt,chk=row[6:8]; T=row[8:]
 assert nt==len(T)==len(set(T)) and sum(T)%N==chk
 fac=P.factor(P.Mod(1,p)*f)[0]
 poly=min(fac,key=lambda a:int(a.poldegree()))
 degree=int(poly.poldegree())
 r=P.ffgen(poly,'a'); one=r**0; zero=0*one
 assert P.subst(f,'x',r)==0
 # Substitute x=r+1/t, w=z*t^3. Construct polynomial exactly.
 F=zero
 for i in range(7):
  F+=int(f.polcoef(i))*X**(6-i)*(r*X+one)**i
 assert F.poldegree()==5 and P.gcd(F,P.deriv(F)).poldegree()==0
 O=(one+zero*X,zero*X)
 def monic(u):return u/P.pollead(u)
 def exactdiv(a,b):
  q,t=P.divrem(a,b);assert t==0
  return q
 def mod(a,u):return P.divrem(a,u)[1]
 def bez(a,b):
  v,w,d=P.gcdext(a,b); l=P.pollead(d)
  return v/l,w/l,d/l
 def canon(u,v):
  u=monic(u);v=mod(v,u)
  while u.poldegree()>2:
   u=monic(exactdiv(F-v*v,u));v=mod(-v,u)
  assert mod(F-v*v,u)==0
  assert u.poldegree()<=2 and v.poldegree()<u.poldegree()
  return u,v
 def neg(A):return A[0],mod(-A[1],A[0])
 def add(A,B):
  u,v=A; s,t=B
  if u==one:return B
  if s==one:return A
  a,b,d0=bez(u,s)
  c,e,d=bez(d0,v+t)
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
  if x*one==r:
   assert z%p==0
   return O
  t=one/(x*one-r);w=z*t**3
  assert P.subst(F,'x',t)==w*w
  return X*one-t,w+zero*X
 def diff(x,z,a,b):return add(point(x,z),neg(point(a,b)))
 def key(D):return tuple(str(i) for i in D)
 B=[diff(-2,6,1,-6),diff(0,6,1,-6),diff(-1,6,1,-6),diff(-2,-6,-3,42)]
 # A Bezout combination of basis images is generator coordinate 1.
 g=N; coeffs=[]
 for b in Bco:
  g,u,v=egcd(g,b);coeffs=[u*x for x in coeffs]+[v]
 assert g==1 and sum(x*y for x,y in zip(coeffs,Bco))%N==1
 G=O
 for c,A in zip(coeffs,B):G=add(G,mul(c,A))
 assert mul(N,G)==O
 for q in P.factor(N)[0]:assert mul(N//int(q),G)!=O
 assert all(mul(c,G)==A for c,A in zip(Bco,B))
 # Count and compare ALL affine point images, including a point mapped to infinity.
 pts=[]
 zsq={}
 for z in range(p):zsq.setdefault(z*z%p,[]).append(z)
 for a in range(p):
  for z in zsq.get(int(P.subst(f,'x',a))%p,[]):pts.append(diff(a,z,0,6))
 assert len(pts)==nt
 images={key(A) for A in pts}; candidates={key(mul(t,G)) for t in T}
 assert len(images)==len(candidates)==nt and images==candidates
 print(p,'degree',degree,'order',N,'basis and all',nt,'affine images PASS',flush=True)
print('PASS all 13 Jacobian reduction tables',flush=True)
