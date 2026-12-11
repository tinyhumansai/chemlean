import sys, time
sys.path.insert(0, ".")
import who_leaves_nearby_map as w, any_start_map
from fractions import Fraction
any_start_map.load()
f = any_start_map.LOADED["any"].what_happens_to
for n in (35,):
    t=time.time(); g=f(w.near(n, Fraction(1), 0), w.SIZE, first=True); print(n, g.kind, g.leaver, float(g.time.value), g.steps, g.bits, round(time.time()-t,1), flush=True)
