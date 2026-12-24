"""Second certified log/lattice reduction with FLINT row-LLL;
uses different index padding, coefficient/height constants, and scaling.
Requires exported exact data, independently checked in previous candidate.
"""
import sys,json,itertools,math
from pathlib import Path
from fractions import Fraction
from flint import ctx,arb,acb,fmpq,fmpz_poly,arb_mat,fmpz_mat
root=Path(__file__).resolve().parent
base=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/'atlas_eisold_pari'
keys=['-3_0','-2_0','-1_0','0_0','1_0','2_0','3_0','12_0','-2_4','-1_2','1_2','2_4']
def clog(co,z):
    v=acb(0)
    for c in reversed(co):v=v*z+acb(arb(fmpq(c)))
    assert abs(v)>0
    return abs(v).log()
def ceiling_upper(x):return int(x.upper().ceil().unique_fmpz())
def rootreps(poly,dps):
    ctx.dps=dps
    roots=poly.complex_roots()
    assert len(roots)==30 and all(m==1 for z,m in roots)
    rr=sorted([z for z,m in roots if z.imag.is_zero() and z.real>0],key=lambda z:float(z.real))
    cr=[z for z,m in roots if z.imag>0 and z.real>0]
    # Precision-safe ordering of real embeddings (the only ones used in forms).
    assert len(rr)==3 and len(cr)==6 and all(rr[i].real<rr[i+1].real for i in range(2))
    return rr+cr
def hbound(co,rb):
    coeff=[Fraction(c) for c in co];den=math.lcm(*(c.denominator for c in coeff))
    sm=sum(abs(int(c*den)) for c in coeff);assert sm
    return den.bit_length()+sm.bit_length()+29*rb.bit_length()+1
def lower_bound(lam,M,C):
    # Work with interval-rounded integer rows, not PARI qflll.
    t=[]
    for a in lam:
        r=(C*a+arb(fmpq(1,2))).floor().unique_fmpz()
        assert r is not None
        t.append(int(r))
    n=len(t)
    if t[-1]==0:
        j=next(i for i,v in enumerate(t) if v)
        t[j],t[-1]=t[-1],t[j]
    B=fmpz_mat([[int(i==j) for j in range(n-1)]+[t[i]] for i in range(n)])
    L,U=B.lll(transform=True)
    assert U*B==L and abs(U.det())==1
    # Each vector has a nonzero integer pairing with a column of L^-1.
    det=abs(int(L.det()));assert det>0
    inv=L.inv()
    H=max(sum(Fraction(str(inv[i,j]))**2 for i in range(n)) for j in range(n))
    assert H>0
    norm=1/H-(n-1)*M*M
    if norm<=0:return 0
    # lower integer sqrt of vertical^2 minus rounding error
    return math.isqrt(norm.numerator//norm.denominator)-(n*M+1)//2-2
total=0; maximum=0
for key in keys:
    data=json.loads((base/(key+'_exact_data.json')).read_text())
    c=json.loads((base/(key+'_log_constants.json')).read_text())
    poly=fmpz_poly([int(c) for c in data['polynomial']])
    rr=rootreps(poly,160)
    ui=c['ui']; # same witnesses, but independently verify determinant and index
    units=[data['units'][i] for i in ui]
    U=arb_mat([[clog(u,z) for u in units] for z in rr])
    det=U.det();assert not det.contains(0)
    J=ceiling_upper(abs(det)*arb(120000)**9)+1
    inv=U.inv()
    R=1+max(ceiling_upper(sum(abs(inv[i,j]) for j in range(9))) for i in range(9))
    maxh=max(row['h'] for row in data['patterns'])
    D=data['D']
    C0=30+max(ceiling_upper(abs(clog(D,z))) for z in rr)+max(ceiling_upper(abs(clog(row['gamma'],z))) for row in data['patterns'] for z in rr)
    # Starting bound from BEG and Matveev, generous rounding.
    # bit-length estimate for M0 avoids building its 430k-digit decimal form.
    M0=J*R*(2*maxh*10**429912+maxh*C0+C0)+J
    rb=1+max(abs(int(c)) for c in data['polynomial'])
    H=2*max(max(hbound(u,rb) for u in units),max(hbound(row['gamma'],rb)+row['h']*hbound(D,rb) for row in data['patterns']))
    const=3*30**13*10**5*900**2*10*(900*H)**10
    L=const*(M0.bit_length()+2)+(120*maxh*J).bit_length()+2
    M=J*R*(2*maxh*L+maxh*C0+C0)+J
    exp=10*len(str(M))+20; C=10**exp
    rr=rootreps(poly,exp+120); a,b=rr[:2]
    ul=[[clog(u,z) for u in units] for z in (a,b)]
    ld=[clog(D,z) for z in (a,b)]
    mx=0; count=0
    for row in data['patterns']:
        gl=[clog(row['gamma'],z) for z in (a,b)]
        h=row['h']
        for sa,sb in itertools.product([-1,1],repeat=2):
            lam=[sa*u-sb*v for u,v in zip(*ul)]+[sa*gl[0]-sb*gl[1]+h*(ld[0]-ld[1])]
            lo=lower_bound(lam,M,C);assert lo>0,(key,row,sa,sb)
            ub=1+40*h*J*C//lo
            mx=max(mx,len(str(ub)));count+=1
    print(key,count,'branches independent certified bound digits',mx,flush=True)
    assert mx<6539
    total+=count;maximum=max(maximum,mx)
assert total==320 and maximum<=1564
print("PASS: all 320 independent FLINT lattice reductions; x<10^%d"%maximum,flush=True)
