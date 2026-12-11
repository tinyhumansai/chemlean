import sys
sys.path.insert(0, "examples/three_bodies")
import any_start_map as m
from fractions import Fraction as F
m.load(); A=m.LOADED["any"]
for z,w,m3 in [(3,F(7,10),F(1,10)),(3,F(7,10),1),(4,F(3,4),F(1,2)),(5,F(7,10),F(1,10))]:
    rows=[(1,(F(1,2),0,0),(0,w,0)),(1,(F(-1,2),0,0),(0,-w,0)),(m3,(0,0,z),(0,0,0))]
    got=A.what_happens_to(rows,"1/1000",F(1,100))
    print(z,w,m3,got.kind,got.then)
