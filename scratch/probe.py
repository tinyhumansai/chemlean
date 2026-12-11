import sys, time
sys.path.insert(0, "examples/three_bodies")
import any_start_map as m
m.load()
A = m.LOADED["any"]
rows = m.draw("litmas", 71)
print(rows)
st = A._tree.start(rows)
print(type(st), st.energy_sign, [b.mass for b in st.bodies])
S, E = A._settled, A._ell
from chemlean import quantity, exact
t0=time.time()
with E._keep(160):
    run = S._Watched(st.bodies, st.strength, 160)
    near = exact("1/1000") * quantity("1 m")
    close = (near / run.length).value
    print("length", run.length, "time", run.time)
    for k in range(50):
        run, hit = S._advance(run, None, close, near, lambda: None)
    now = run.now()
    x = now[0].place[0]
    print(type(x), x.least, x.most, type(x.least))
    print(run.clock(), S._no_nearer_than(run), run.h)
print(time.time()-t0)
