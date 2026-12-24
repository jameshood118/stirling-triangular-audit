"""Verify exact equality of independent finite box survivors and known 22."""
from pathlib import Path
W={(1,-1,0,1),(0,1,1,-1),(0,1,1,0),(1,-1,0,0),(1,1,0,0),(0,-1,1,0),
   (1,0,1,0),(0,0,0,0),(0,-1,0,0),(1,1,1,0),(0,0,1,1),(1,0,0,-1),
   (3,0,0,0),(-2,0,1,0),(2,4,1,0),(-1,-4,0,0)}
extra={(-3,-4,-2,1),(-1,-1,-1,-1),(-1,2,0,-1),(2,-2,1,1),(2,1,2,1),(4,4,3,-1)}
lines=Path(__file__).with_name('finite_box_audit.log').read_text().splitlines()
assert lines[0].startswith('box radius 300; total 130466162401;')
assert lines[-1]=='survivors 22'
actual=[tuple(map(int,s.split())) for s in lines[1:-1]]
assert len(actual)==22 and set(actual)==W|extra
print('PASS: exactly the same 22 survivors, all identified by independent rational arithmetic.')
