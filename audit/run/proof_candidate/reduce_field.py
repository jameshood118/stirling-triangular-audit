"""Certified real-ball logarithms and integer-lattice exclusion for the target."""
import sys, time, json, itertools, math
from fractions import Fraction
import numpy as np
from pathlib import Path
from flint import ctx, fmpz_poly, acb_poly, arb, acb, fmpq, arb_mat, fmpz_mat
from cypari2 import Pari
sys.set_int_max_str_digits(0)
root=Path(__file__).parent.resolve()
key=sys.argv[1] if len(sys.argv)>1 else 'target'
data=json.loads((root/(key+'_exact_data.json')).read_text())
poly=fmpz_poly([int(c) for c in data['polynomial']])
def ev(co,z):
    # Horner with outward rounding.
    v=acb(0)
    for c in reversed(co): v=v*z+acb(arb(fmpq(c)))
    return v
def logs(co,z):
    a=abs(ev(co,z)); assert a>0
    return a.log()
def upperint(a):
    return int(a.upper().ceil().unique_fmpz())
def setup(prec):
    ctx.dps=prec
    rr=[z for z,m in poly.complex_roots() if m==1]
    assert len(rr)==30
    # Exactly select one embedding over each F real or complex place.
    re=sorted([z for z in rr if z.imag.is_zero() and z.real>0],key=lambda z:float(z.real))
    cm=sorted([z for z in rr if z.imag>0 and z.real>0],key=lambda z:(float(z.real),float(z.imag)))
    assert len(re)==3 and len(cm)==6
    return re+cm
def log_data(roots,unit_indices=None):
    us=data['units']; l=[[logs(u,z) for u in us] for z in roots]
    if unit_indices is None:
        # Heuristic choice; nonzero rigorous determinant below is the certificate.
        mat=np.array([[float(x) for x in row] for row in l])
        chosen=[]
        for i in range(len(us)):
            if np.linalg.matrix_rank(mat[:,chosen+[i]])>len(chosen): chosen.append(i)
            if len(chosen)==9:break
        assert len(chosen)==9; unit_indices=chosen
    U=arb_mat([[row[i] for i in unit_indices] for row in l]); det=U.det(); assert not det.contains(0)
    Uinv=U.inv()
    I=upperint(abs(det)*arb(60000)**9)
    invnorm=max(upperint(sum(abs(Uinv[i,j]) for j in range(9))) for i in range(9))
    d=[logs(data['D'],z) for z in roots]
    gl=[[logs(pa['gamma'],z) for z in roots] for pa in data['patterns']]
    return unit_indices,I,invnorm,d,gl
def lll_lower(logs,M,C,pari):
    # Row-lattice basis with first r-1 coordinates the bounded exponents.
    # Exact round(C*lambda), rigorously enclosed.
    a=[]
    for x in logs:
        y=(x*arb(C)+arb(fmpq(1,2))).floor()
        w=y.unique_fmpz()
        if w is None:
            raise ArithmeticError('uncertain rounding; increase precision')
        a.append(int(w))
    r=len(a)
    if not a[-1]:
        k=next(i for i,v in enumerate(a) if v)
        a[k],a[-1]=a[-1],a[k]
    B=[[int(i==j) if j<r-1 else a[i] for j in range(r)] for i in range(r)]
    # PARI works in columns. qflll returns an exact unimodular change.
    P=pari.matrix(r,r,[B[i][j] for j in range(r) for i in range(r)])
    T=pari.qflll(P,1)
    assert abs(T.matdet())==1
    assert all(int(P[j,i])==B[i][j] for i in range(r) for j in range(r))
    L=P*T
    # For each nonzero lattice vector some pairing with a dual basis
    # vector is a nonzero integer. Thus norm(v)^2 >= 1/max ||dual_i||^2.
    inv=L.matadjoint()
    det=abs(int(L.matdet()))
    assert det and L*inv==pari.matid(r)*L.matdet()
    H=max(sum(int(inv[i,j])**2 for j in range(r)) for i in range(r))
    # inv = adjugate; dual are rows of L inverse.
    num=det*det-(r-1)*M*M*H
    if num<=0:return 0
    vertical=math.isqrt(num//H)
    return max(0,vertical-(r*M+1)//2-1)
def main():
    pari=Pari(128_000_000,2_000_000_000)
    roots=setup(120)
    ui,I,invnorm,d0,g0=log_data(roots)
    C0=max(upperint(abs(x)) for x in d0)+max(upperint(abs(x)) for l in g0 for x in l)+20
    maxh=max(pa['h'] for pa in data['patterns'])
    print(key,'Independent units',ui,'index <=',I,'invnorm <=',invnorm,'C0=',C0,'maxh',maxh,flush=True)
    (root/(key+'_log_constants.json')).write_text(json.dumps({'ui':ui,'I':str(I),'invnorm':invnorm,'C0':C0}))
    def prepare(Xlog):
        M=I*invnorm*(2*maxh*Xlog+maxh*C0+C0)+I
        digits=len(str(M));exp=10*digits+10;prec=max(100,exp+80)
        start=time.monotonic(); roots=setup(prec)
        # Precompute precise logarithms of the positive representative roots.
        U0=[[logs(data['units'][i],z) for i in ui] for z in roots[:2]]
        D0=[logs(data['D'],z) for z in roots[:2]]
        G0=[[logs(pa['gamma'],z) for z in roots[:2]] for pa in data['patterns']]
        print(key,'prepared logs at',prec,'digits in',round(time.monotonic()-start,2),'sec',flush=True)
        return M,exp,prec,U0,D0,G0
    bounds=[{'pattern':j,'signs':[s0,s1],'history':[]} for j,s0,s1 in itertools.product(range(len(data['patterns'])),[-1,1],[-1,1])]
    # Matveev gives a much smaller starting bound for these actual forms.
    # Use the earlier very coarse Berczes--Evertse--Gyory bound, not
    # the specialized 10^1500 bound. All constants here integers.
    rb=1+max(abs(int(c)) for c in data['polynomial'])
    def heightbound(co):
        qs=[Fraction(c) for c in co]
        den=math.lcm(*[q.denominator for q in qs])
        sn=sum(abs(int(q*den)) for q in qs)
        assert sn>0
        return den.bit_length()+sn.bit_length()+29*rb.bit_length()
    H=max(1,2*max(heightbound(data['units'][i]) for i in ui),
          2*max(heightbound(pa['gamma'])+pa['h']*heightbound(data['D']) for pa in data['patterns']))
    M0=I*invnorm*(2*maxh*10**429912+maxh*C0+C0)+I
    # D=[Q(two real embeddings):Q]<=900; gamma_i positive algebraic
    # by taking absolute values, A_i<=900*H and t<=10.
    Cmat=2*30**13*10**5*900**2*10*(900*H)**10
    Xlog=Cmat*(1+M0.bit_length())+(120*maxh*I).bit_length()+1
    print(key,'Matveev starting log bound:',Xlog,'H=',H,flush=True)
    (root/(key+'_matveev.json')).write_text(json.dumps({'H':H,'C':str(Cmat),'M0_bitlength':M0.bit_length(),'Xlog':str(Xlog)}))
    for step in range(4):
        M,exp,prec,U0,D0,G0=prepare(Xlog)
        C=10**exp
        maxnew=0
        for num,row in enumerate(bounds):
            j=row['pattern'];s0,s1=row['signs'];h=data['patterns'][j]['h']
            a=[s0*u0-s1*u1 for u0,u1 in zip(*U0)]
            a0=s0*G0[j][0]-s1*G0[j][1]+h*(D0[0]-D0[1])
            t=time.monotonic()
            lo=lll_lower(a+[a0],M,C,pari)
            # If a nonzero form has too small a lattice-distance bound,
            # fail closed; no candidate has been silently discarded.
            if not lo: raise ArithmeticError(f'{key}: branch {num} scale inadequate')
            xb=(40*h*I*C)//lo+1
            maxnew=max(maxnew,3*len(str(xb)))
            row['history'].append({'old_log_bound':str(Xlog),'new_x_bound':str(xb),'M':str(M),'scale_exponent':exp,'lattice_numerator':str(lo)})
            print(key,'case',num,'round',step,'x_bound digits',len(str(xb)),'LLL seconds',round(time.monotonic()-t,2),flush=True)
        (root/(key+'_all_bounds.json')).write_text(json.dumps(bounds))
        if maxnew<=3*6538:
            print(key,'ALL',len(bounds),'TESTS COVERED BY PRIOR SIEVE; max digit count',max(len(r['history'][-1]['new_x_bound']) for r in bounds),flush=True)
            break
        if maxnew>=Xlog:raise ArithmeticError('no reduction in global bound')
        Xlog=maxnew
if __name__=='__main__':main()
