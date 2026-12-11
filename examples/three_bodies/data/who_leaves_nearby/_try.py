import sys, time
sys.path.insert(0, ".")
import who_leaves_nearby_map as w
from fractions import Fraction
# known: 35 leaves sure at 609; 61 leaves at 1476; 1 leaves at 14.7
for n in (1, 35, 1505, 124):
    t=time.time(); print(n, w.guess(w.near(n, Fraction(1), 0), 700.0), round(time.time()-t,1), flush=True)
