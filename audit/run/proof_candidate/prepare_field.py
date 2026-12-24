from cypari2 import Pari
from pathlib import Path
import json,itertools,sys,math
p=Pari(100_000_000,1_500_000_000);p.set_real_precision(80)
root=Path(__file__).parent.resolve()
a,k=map(int,sys.argv[1:3]);key=f"{a}_{k}"
bnf=p.read(str(root/(key+'_bnf.bin')));E=bnf.nf_get_pol()
Q=p('x^15+5*x^14-2*x^13-40*x^12-26*x^11+110*x^10-52*x^9-608*x^8-283*x^7+961*x^6+806*x^5-368*x^4-1392*x^3-1032*x^2-348*x-36')
incs=p.nfisincl(Q,E);assert len(incs)==1
s=p.Mod(incs[0],E)
pp=p('(-30634119*y^14-143607590*y^13+106256272*y^12+1192500200*y^11+422119742*y^10-3504497420*y^9+2694887088*y^8+17785036304*y^7+3088858253*y^6-30350056550*y^5-15144852680*y^4+15906726440*y^3+38336438232*y^2+20320392816*y+3199737780)/770989056').subst('y',s)
D=s*s-4*pp
d=(a*a-a*s+pp)*({0:p(1),2:pp*pp-9*(s*s-2*pp)+81,4:pp*(pp-12*s+144)}[k])
# This verifies we have the intended quadratic extension of F, not merely
# a field of matching discriminant. nfsqrt returns a root or zero.
roots=p.nfroots(bnf,p('y^2')-d) if False else None
# Since x is the defining variable, construct polynomial in higher-priority
# variable t by substituting x->y in the field; exact square can be verified
# using nfroots on a renamed field.
nf_y=p.nfinit(E.subst('x',p('y')))
d_y=p.Mod(p.lift(d).subst('x',p('y')),nf_y.nf_get_pol())
rs=p.nfroots(nf_y,p('x^2')-d_y)
assert len(rs)==2 and rs[0]**2==d_y
# polredbest gave even polynomials in the initial runs; check rather than assume.
assert E.subst('x',p('-x'))==E and s.subst('x',p('-x'))==s
def bar(a):return p.nfgaloisapply(bnf,p('-x'),a)
def hnf(a):return p.idealhnf(bnf,a)
def coeffs(a):
    a=p.lift(a);return [str(a.polcoef(i)) for i in range(30)]
assert bar(s)==s and bar(D)==D and p.norm(D)==108250992**2
f=p.idealfactor(bnf,D);P=[hnf(pr) for pr in f[0]];v=[int(e) for e in f[1]];prime=[int(pr[0]) for pr in f[0]]
bar_i=[P.index(bar(pr)) for pr in P]
assert all(bar_i[bar_i[i]]==i for i in range(len(P)))
inv=hnf(p(1));split=[]
for i,j in enumerate(bar_i):
    if i==j:
        assert v[i]%2==0
        inv=p.idealmul(bnf,inv,p.idealpow(bnf,P[i],v[i]//2))
    elif i<j:
        assert v[i]==v[j];split.append((prime[i],i,j,v[i]))
xs={(-3,0):21,(-2,0):22,(-1,0):23,(0,0):0,(1,0):1,(2,0):2,(3,0):3,(12,0):12,(-2,4):10,(-1,2):17,(1,2):7,(2,4):14}
res=xs[a,k]
# Independently check trace valuation with prime ideal arithmetic in E:
# valuation of the trace at both split primes above 3 is constant in x mod24.
allowed=[]
for pr,i,j,e in split:
    if pr==101:choices=[0]
    elif pr==3:
        tv=int(p.idealval(bnf,4*res-2*s,f[0][i]));dv=int(p.idealval(bnf,96,f[0][i]))
        assert tv<dv and int(p.idealval(bnf,4*res-2*s,f[0][j]))==tv
        choices=[n for n in range(e+1) if min(n,e-n)==tv]
    else:choices=list(range(e+1))
    allowed.append(choices)
assert any(pr==101 and e==1 for pr,i,j,e in split)
expected=4 if res%3==0 else 8
assert math.prod(map(len,allowed))==expected
patterns=[]
for exps in itertools.product(*allowed):
    I=inv
    for (pr,i,j,e),jexp in zip(split,exps):
        I=p.idealmul(bnf,I,p.idealmul(bnf,p.idealpow(bnf,P[i],jexp),p.idealpow(bnf,P[j],e-jexp)))
    assert p.idealmul(bnf,I,bar(I))==hnf(D)
    cl,_=p.bnfisprincipal(bnf,I,1);cyc=bnf.bnf_get_cyc()
    h=math.lcm(*[int(c)//math.gcd(int(c),int(e)) for c,e in zip(cyc,cl)],1)
    Ipow=p.idealpow(bnf,I,h);cl2,gen=p.bnfisprincipal(bnf,Ipow,1)
    assert all(i==0 for i in cl2)
    beta=p.nfbasistoalg(bnf,gen);assert hnf(beta)==Ipow
    gamma=beta/bar(beta);assert gamma*bar(gamma)==1
    print(key,'pattern',exps,'verified ideal power h=',h,flush=True)
    patterns.append({'exps':list(exps),'h':h,'gamma':coeffs(gamma)})
units=[]
for u in bnf.bnf_get_fu():
    e=u/bar(u);assert e*bar(e)==1 and hnf(e)==hnf(p(1))
    units.append(coeffs(e))
data={'polynomial':[str(E.polcoef(i)) for i in range(31)],'s':coeffs(s),'D':coeffs(D),'units':units,'patterns':patterns}
(root/(key+'_exact_data.json')).write_text(json.dumps(data))
print(key,'exact data ready',flush=True)
