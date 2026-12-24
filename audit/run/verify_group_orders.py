"""Direct point counts over F_p and F_(p^2), independent of Magma."""
import numpy as np
from math import gcd
from pathlib import Path
import sys
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'atlas_eisold_lattice_sieve/modular_tables.txt'
orders=[]
for row in path.read_text().splitlines()[1:]:
 p,N=map(int,row.split()[:2])
 chars=np.zeros(p,dtype=np.int64)
 chars[1:]=-1
 chars[(np.arange(1,p,dtype=np.int64)**2)%p]=1
 ds=np.where(chars==-1)[0];d=int(ds[0])
 coeff=[36,0,12,-6,-18,6,6]
 # Count F_p affine points + infinity points on the sextic model.
 vals=np.zeros(p,dtype=np.int64);x=np.arange(p,dtype=np.int64)
 for c in reversed(coeff):vals=(vals*x+c)%p
 n1=p+int(chars[vals].sum())+1+int(chars[6%p])
 # For nonzero a+b sqrt(d), its quadratic character in F_{p^2} equals
 # the character in F_p of its norm a^2-d b^2.
 a,b=np.meshgrid(x,x)
 u=np.zeros_like(a);v=np.zeros_like(a)
 for c in reversed(coeff):
  u,v=(a*u+d*b*v+c)%p,(a*v+b*u)%p
 norm=(u*u-d*v*v)%p
 n2=p*p+int(chars[norm].sum())+2
 order=(n1*n1+n2)//2-p
 assert (n1*n1+n2)%2==0 and order==N
 orders.append(N)
 print(p,n1,n2,order,'PASS',flush=True)
assert gcd(*orders)==1
# Torsion injectivity at primes of good reduction away from their residue
# characteristic. Two relatively prime prime-to-p parts alone may miss
# p-primary torsion; three distinct orders with appropriate gcds settle it.
ps=[int(row.split()[0]) for row in path.read_text().splitlines()[1:]]
for ell in ps:
 assert gcd(*(N for p,N in zip(ps,orders) if p!=ell))%ell!=0
print('PASS all 13 independently counted group orders, trivial rational torsion',flush=True)
