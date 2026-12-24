"""Build an optimized absolute field and compute a finite-index unit subgroup."""
import time,sys,json
from pathlib import Path
from cypari2 import Pari
p=Pari(160_000_000,1_500_000_000)
p.default("debug",1);p.set_real_precision(80)
root=Path(__file__).parent.resolve()
a,k=map(int,sys.argv[1:3]); key=f"{a}_{k}"
Q=p('y^15+5*y^14-2*y^13-40*y^12-26*y^11+110*y^10-52*y^9-608*y^8-283*y^7+961*y^6+806*y^5-368*y^4-1392*y^3-1032*y^2-348*y-36')
s=p.Mod(p('y'),Q)
pp=p('(-30634119*y^14-143607590*y^13+106256272*y^12+1192500200*y^11+422119742*y^10-3504497420*y^9+2694887088*y^8+17785036304*y^7+3088858253*y^6-30350056550*y^5-15144852680*y^4+15906726440*y^3+38336438232*y^2+20320392816*y+3199737780)/770989056').subst('y',s)
d=(a*a-a*s+pp)*({0:p(1),2:pp*pp-9*(s*s-2*pp)+81,4:pp*(pp-12*s+144)}[k])
m=p.minpoly(d); assert m.poldegree()==15
P=m.subst(m.variable(),p('x^2'));assert P.poldegree()==30 and p.polisirreducible(P)
t=time.monotonic(); E=p.polredbest(P)
# For absolute optimized representations, use the unique inclusion and involution later.
print(key,'FIELD',E,'polredbest sec',round(time.monotonic()-t,2),flush=True)
print('Field discrim',p.nfdisc(E),flush=True)
t=time.monotonic(); B=p.bnfinit(E,1)
print('bnf sec',time.monotonic()-t,'tentative class group',B.bnf_get_cyc(),'regulator',B.bnf_get_reg(),flush=True)
p.writebin(str(root/(key+'_bnf.bin')),B)
print('Saved bnf, no GRH certification attempted',flush=True)
