"""Verify all exported arithmetic using only NF arithmetic, no BNF/GRH."""
import json,math,itertools,sys
from pathlib import Path
from cypari2 import Pari
p=Pari(100_000_000,1_500_000_000);p.set_real_precision(80)
root=Path(__file__).parent.resolve()
Q=p('y^15+5*y^14-2*y^13-40*y^12-26*y^11+110*y^10-52*y^9-608*y^8-283*y^7+961*y^6+806*y^5-368*y^4-1392*y^3-1032*y^2-348*y-36')
nfF=p.nfinit(Q);assert p.polisirreducible(Q)
Pp=p('(-30634119*y^14-143607590*y^13+106256272*y^12+1192500200*y^11+422119742*y^10-3504497420*y^9+2694887088*y^8+17785036304*y^7+3088858253*y^6-30350056550*y^5-15144852680*y^4+15906726440*y^3+38336438232*y^2+20320392816*y+3199737780)/770989056')
xs={(-3,0):21,(-2,0):22,(-1,0):23,(0,0):0,(1,0):1,(2,0):2,(3,0):3,(12,0):12,(-2,4):10,(-1,2):17,(1,2):7,(2,4):14}
def poli(co):return p.Polrev([p(c) for c in co])
def dval(a,k,s,P):
    return (a*a-a*s+P)*({0:p(1),2:P*P-9*(s*s-2*P)+81,4:P*(P-12*s+144)}[k])
all_count=0
for (a,k),res in xs.items():
    key=f'{a}_{k}'
    data=json.loads((root/(key+'_exact_data.json')).read_text())
    E=poli(data['polynomial']);assert E.poldegree()==30 and E.polisirreducible() and E.subst('x',p('-x'))==E
    nf=p.nfinit(E)
    s=p.Mod(poli(data['s']),E);D=p.Mod(poli(data['D']),E)
    assert s!=0 and Q.subst('y',s)==0 and p.norm(D)==108250992**2
    pp=Pp.subst('y',s)
    assert D==s*s-4*pp
    def bar(z):return p.nfgaloisapply(nf,p('-x'),z)
    def hnf(z):return p.idealhnf(nf,z)
    assert bar(s)==s and bar(D)==D
    # d is not square in F but is square in E. Thus E is exactly
    # the specified quadratic extension, independent of bnf construction.
    dF=dval(a,k,p.Mod(p('y'),Q),p.Mod(Pp,Q))
    assert len(p.nfroots(nfF,p('x^2')-dF))==0
    d=dval(a,k,s,pp);EY=E.subst('x',p('y'));nfY=p.nfinit(EY)
    dY=p.Mod(p.lift(d).subst('x',p('y')),EY)
    sq=p.nfroots(nfY,p('x^2')-dY);assert len(sq)==2 and sq[0]**2==dY
    # Verify each relative unit exactly, not its asserted status in a computed class group.
    for co in data['units']:
        u=p.Mod(poli(co),E);assert u*bar(u)==1 and hnf(u)==hnf(p(1))
    # Derive allowed local ideal patterns independently from the exact field.
    fac=p.idealfactor(nf,D)
    P=[hnf(pr) for pr in fac[0]]; v=[int(e) for e in fac[1]]; primes=[int(pr[0]) for pr in fac[0]]
    bi=[P.index(bar(pr)) for pr in P];assert all(bi[bi[i]]==i for i in range(len(P)))
    inv=hnf(p(1));spl=[];choices=[]
    for i,j in enumerate(bi):
        if i==j:
            assert v[i]%2==0;inv=p.idealmul(nf,inv,p.idealpow(nf,P[i],v[i]//2))
        elif i<j:
            assert v[i]==v[j];spl.append((i,j,v[i]))
            if primes[i]==101:
                assert v[i]==1;choices.append([0])
            elif primes[i]==3:
                t=int(p.idealval(nf,4*res-2*s,fac[0][i]))
                shift=int(p.idealval(nf,96,fac[0][i]))
                assert t<shift and int(p.idealval(nf,4*res-2*s,fac[0][j]))==t
                assert v[i]%2==1
                choices.append([t0 for t0 in range(v[i]+1) if min(t0,v[i]-t0)==t])
            else: choices.append(list(range(v[i]+1)))
    assert sum(primes[i]==101 for i,j,e in spl)==1
    ideals=[]
    for exps in itertools.product(*choices):
        I=inv
        for (i,j,e),t in zip(spl,exps):I=p.idealmul(nf,I,p.idealmul(nf,p.idealpow(nf,P[i],t),p.idealpow(nf,P[j],e-t)))
        assert p.idealmul(nf,I,bar(I))==hnf(D)
        ideals.append(I)
    assert len(ideals)==len(data['patterns'])==(4 if res%3==0 else 8)
    # The generators may have been produced with different ordering of
    # conjugate primes; match each generator to one (unordered) ideal orbit.
    unused=set(range(len(ideals)))
    for row in data['patterns']:
        h=row['h'];assert isinstance(h,int) and h>=1
        gamma=p.Mod(poli(row['gamma']),E);assert gamma*bar(gamma)==1
        G=hnf(gamma);match=[]
        for n,I in enumerate(ideals):
            Ih=p.idealpow(nf,I,h)
            J=p.idealdiv(nf,Ih,bar(Ih))
            if G==hnf(J) or G==hnf(p.idealinv(nf,J)):match.append(n)
        assert len(match)==1 and match[0] in unused
        unused.remove(match[0])
    assert not unused
    all_count+=len(ideals)
    print(key,'verified',len(ideals),'norm ideal orbits and all exact units',flush=True)
assert all_count==80
print('PASS: all 80 ideal orbits, no reliance on full class group or unit saturation.',flush=True)
