import sys
sys.path.insert(0, "examples/three_bodies")
import what_could_be_kept_map as K
from fractions import Fraction
from chemlean import exact, quantity
K.any_start_map.load()
L = K.any_start_map.LOADED["any"]
rows = K.any_start_map.draw("litmas", 71)
st = L._tree.start(rows); masses=[Fraction(m) for m,_,_ in rows]; tot=K.energy(rows)
print("E", float(tot.lo), float(tot.hi))
S, E = L._settled, L._ell
with E._keep(160):
    run = S._Watched(st.bodies, st.strength, 160)
    small = exact("1/1000")*quantity("1 m"); close=(small/run.length).value
    for k in range(400):
        run, hit = S._advance(run, None, close, small, lambda: None)
        s = K._state(run.now(), masses, tot)
        if k % 10 == 0:
            if s is None: print(k, "unclear"); continue
            print(k, float(run.passed*run.time.value), s["pair"], float(s["lean"].lo), float(s["lean"].hi), float(s["R"].lo/s["r"].hi), float(s["u"].lo), float(s["u"].hi))
