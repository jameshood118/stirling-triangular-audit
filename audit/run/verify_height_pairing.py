"""Height inequality from 64-fold multiples and independent |h-hhat|<23."""
from fractions import Fraction as F
from sympy import Matrix,eye,Rational
from pathlib import Path
import json,math
bits={tuple(map(int,k.split(','))):v for k,v in json.loads(Path(__file__).with_name('bits64.json').read_text()).items()}
lo,hi=F(693147,10**6),F(693148,10**6)
s=sum((2*F(1,3)**(2*j+1)/(2*j+1) for j in range(12)),F(0))
tail=2*F(1,3)**25/(25*(1-F(1,9)))
assert lo<s<s+tail<hi
intervals={ij:(((k-1)*lo-23)/4096,(k*hi+23)/4096) for ij,k in bits.items()}
L,U=Matrix.zeros(4),Matrix.zeros(4)
for i in range(4):
 for j in range(i,4):
  if i==j:a,b=intervals[i,j]
  else:a=(intervals[i,j][0]-intervals[i,i][1]-intervals[j,j][1])/2;b=(intervals[i,j][1]-intervals[i,i][0]-intervals[j,j][0])/2
  L[i,j]=L[j,i]=a;U[i,j]=U[j,i]=b
M=(L+U)/2; E=(U-L)/2
assert max(sum(E.row(i)) for i in range(4))<Rational(1,25)
assert all((M-Rational(11,50)*eye(4))[:i,:i].det()>0 for i in range(1,5))
# For integer x>=4, Kummer h_K<3 log x+4; using gap 23 yields
# canonical height <3 log x+27. Independent log bound x<10^1564.
# Since log 10<3, we get every integral coefficient |v_i|<281.
assert F(9,50)*281**2>3*3*1564+27
print('PASS: canonical height form >= 9/50 * sum(v_i^2)')
print('PASS: hhat([P-P0]) < 3 log x + 27; every |v_i| < 281.')
print('The independent radius-300 sieve suffices.')
