"""Second independent square-class check: certify sextic class group
(in PARI), then exhaustive global mod-8 residue algebra (no cubic CRT).
"""
from cypari2 import Pari
from flint import fmpz_mod_poly_ctx
from itertools import product
from fractions import Fraction
P=Pari(100_000_000);X=P('x')
f=X**6+X**5-3*X**4-X**3+2*X**2+6
b=P.bnfinit(f,1);assert P.bnfcertify(b)==1
assert list(map(int,b.bnf_get_cyc()))==[2]
nf=P.nfinit(f)
print('Certified sextic class group has order 2',flush=True)
t=P.Mod(X,f)
g=[-1,t*t-9,t*t-12*t,t*t+1]
for z in g:
 fac=P.idealfactor(nf,z)
 assert all(int(e)%2==0 for e in fac[1])
# Independently establish the 3-adic character rows by ideal arithmetic.
primes=P.idealprimedec(nf,3)
rows=[]
for pr in primes:
 if int(pr[2]) not in (2,3):continue
 # Ramification index is pr[2], residue degree pr[3]; the residue
 # field consists of three elements. Choose theta or theta-1 as uniformizer.
 un=next(pi for pi in [t,t-1] if P.idealval(nf,pi,pr)==1)
 row=[]
 for a in g:
  v=int(P.idealval(nf,a,pr));assert v%2==0
  rr=P.nfmodpr(nf,a/un**v,pr)
  row.append(0 if rr==1 else 1 if rr==-1 else 2)
 assert 2 not in row
 rows.append(row)
assert sorted(rows)==[[1,0,0,0],[1,0,0,1]]
print('3-adic characters verified independently',rows,flush=True)
# Divide g2,g3 by convenient global squares to make them units at both 2-primes.
g2=g[1]/(t-1)**2;g3=g[2]/t**2
C=fmpz_mod_poly_ctx(8);fm=C([6,0,2,-1,-3,1,1])
def mod8(z):
 z=P.lift(z);co=[]
 for i in range(6):
  c=Fraction(str(z.polcoef(i)));assert c.denominator%2
  co.append(c.numerator*pow(c.denominator,-1,8)%8)
 return C(co)
def key(a):return tuple(int(a[i]) for i in range(6))
sq=set()
for coeff in product(range(8),repeat=6):
 a=C(list(coeff));sq.add(key((a*a)%fm))
print('Global mod-8 square-residue count',len(sq),'from',8**6,'inputs',flush=True)
assert len(sq)==28**2
G2,G3=mod8(g2),mod8(g3)
out=[]
for a in range(-2,4):
 for mask in [0,2,4,6]:
  ok=[]
  for x in range(16):
   if (x-a)%2:continue
   h=mod8((x-t)/(a-t))
   if mask&2:h=(h*G2)%fm
   if mask&4:h=(h*G3)%fm
   if key(h) in sq:ok.append(x)
  if ok:
   residues={r%24 for r in range(48) if r%3==a%3 and r%16 in ok}
   assert len(residues)==1
   out.append((a,mask,residues.pop()))
expected=[(-2,0,22),(-2,4,10),(-1,0,23),(-1,2,17),(0,0,0),(0,4,12),(1,0,1),(1,2,7),(2,0,2),(2,4,14),(3,0,3),(3,2,21)]
assert out==expected
print('PASS all 12 square classes and residue patterns reproduced',out,flush=True)
