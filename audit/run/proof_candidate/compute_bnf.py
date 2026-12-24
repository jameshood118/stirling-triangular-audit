import time, sys
from pathlib import Path
from cypari2 import Pari
p=Pari(256_000_000,3_000_000_000)
p.default("debug",1)
p.set_real_precision(80)
Q="x^15+5*x^14-2*x^13-40*x^12-26*x^11+110*x^10-52*x^9-608*x^8-283*x^7+961*x^6+806*x^5-368*x^4-1392*x^3-1032*x^2-348*x-36"
E="x^30-18*x^28+144*x^26-1548*x^24+10800*x^22-103680*x^20+536544*x^18-2146176*x^16+10637568*x^14-30792960*x^12+67184640*x^10+2297714688*x^8-19228243968*x^6+8707129344*x^4+235092492288*x^2-470184984576"
key=sys.argv[1] if len(sys.argv)>1 else "target"
poly=p(Q if key=="base" else E)
root=Path(__file__).parent.resolve()
print("FIELD",key,poly,flush=True)
print("Field discriminant",p.nfdisc(poly),flush=True)
print("Starting bnfinit",flush=True)
t=time.monotonic()
B=p.bnfinit(poly,1)
print("bnf time",time.monotonic()-t,flush=True)
print("class group",B.bnf_get_cyc(),"regulator",B.bnf_get_reg(),flush=True)
print("Units",B.bnf_get_fu(),flush=True)
p.writebin(str(root/(key+"_bnf.bin")),B)
print("Saved bnf; beginning unconditional certification",flush=True)
t=time.monotonic()
status=p.bnfcertify(B)
print("bnfcertify:",status,"time",time.monotonic()-t,flush=True)
