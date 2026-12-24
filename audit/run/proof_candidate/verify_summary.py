"""Verify completeness and arithmetic of the recorded final bounds.
Run reduce_field.py on every key to reproduce the certified log bounds themselves.
"""
import json,itertools
from pathlib import Path
root=Path(__file__).parent
keys=['-3_0','-2_0','-1_0','0_0','1_0','2_0','3_0','12_0','-2_4','-1_2','1_2','2_4']
load=lambda k,s:json.loads((root/(k+'_'+s+'.json')).read_text())
N=0; high=0
for key in keys:
    dat=load(key,'exact_data'); b=load(key,'all_bounds'); c=load(key,'log_constants'); mat=load(key,'matveev')
    J=int(c['I']); R=c['invnorm']; C0=c['C0']; hmax=max(p['h'] for p in dat['patterns'])
    expected=set(itertools.product(range(len(dat['patterns'])),[-1,1],[-1,1]))
    actual={(r['pattern'],*r['signs']) for r in b}
    assert len(b)==len(expected) and actual==expected
    mx=0
    for row in b:
        h=dat['patterns'][row['pattern']]['h']; L=int(mat['Xlog'])
        for hist in row['history']:
            assert int(hist['old_log_bound'])==L
            M=J*R*(2*hmax*L+hmax*C0+C0)+J
            assert M==int(hist['M'])
            lo=int(hist['lattice_numerator']); exp=hist['scale_exponent']; assert lo>0
            assert exp==10*len(str(M))+10
            bound=(40*h*J*10**exp)//lo+1
            assert bound==int(hist['new_x_bound'])
            # All present runs close in a single LLL pass.
            assert len(row['history'])==1
        mx=max(mx,len(str(bound)))
    print(key,len(dat['patterns']),len(b),mx)
    N+=len(b);high=max(high,mx)
assert N==320 and high<=1525
# log(10)<3, so hhat(D)<3*4575+10; 9/50*277^2 exceeds that.
assert 9*277**2>50*(3*3*high+10)
x=12;y=727;m=363;n=x+2
assert (x+2)*(x+1)*x*x*(x-1)**2+6==6*y*y
assert n*(n-1)*(n-2)**2*(n-3)**2//48==m*(m+1)//2==66066
print('PASS:',N,'branches; x < 10^%d; all coordinates < 277; known point 66066 verified.'%high)
