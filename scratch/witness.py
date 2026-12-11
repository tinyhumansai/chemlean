from pathlib import Path
from types import SimpleNamespace
from chemlean.library import check_once
K = SimpleNamespace(**check_once(Path("examples/three_bodies/what_could_be_kept.chem.py").resolve()).names)
f = lambda x: f"[{float(x.least):.4f}, {float(x.most):.4f}]"
t = lambda turn: f"{float(turn['after']):.2f}-{float(turn['before']):.2f}s R={f(turn['R'])} r={f(turn['r'])}"
for name in ["179", "460", "646", "192", "100", "220"]:
    run = K.hierarchical_turns(name, 8) if name in ("179",) else K.turns(name)
    w = K.spin_lost(run)
    if w: print("spin", name, t(run[w[0]]), f(run[w[0]]["v"]), "->", t(run[w[1]]), f(run[w[1]]["v"]))
run = K.hierarchical_turns("1505", 8)
w = K.both_ways(run, "u"); print("1505 u", w, [ (t(run[i]), f(run[i]["u"])) for p in w for i in p])
print("1505 u range", min(float(x["u"].least) for x in run), max(float(x["u"].most) for x in run), "v", min(float(x["v"].least) for x in run), max(float(x["v"].most) for x in run), "R/r min", min(float(x["R"].least/x["r"].most) for x in run), "time", float(run[-1]["before"]))
for name in ["124", "1334", "1400"]:
    print("mix", name, K.four_that_fill_space(K.turns(name)))
print("mix 237 far", K.four_that_fill_space(K.hierarchical_turns("237", 8)))
for name in ["mirror", "100", "124", "237", "1777"]:
    run = K.turns(name); k = K.band_left(run)
    print("band", name, t(run[0]), f(run[0]["u"]), "->", t(run[k]), f(run[k]["u"]))
m = K.turns("mirror")
print("mirror v common", float(max(x["v"].least for x in m)), float(min(x["v"].most for x in m)), "u range", float(min(x["u"].least for x in m)), float(max(x["u"].most for x in m)))
for name in ["1400", "1777"]:
    run = K.far_turns(name, 16); print("far", name, [(t(x), f(x["u"]), f(x["v"])) for x in run], float(K.reach(name).most))
    allr = K.turns(name); print("  max u", max(float(x["u"].least) for x in allr), "last", t(allr[-1]), f(allr[-1]["u"]))
for name in ["1334"]:
    allr = K.turns(name); print("1334 max u", max(float(x["u"].least) for x in allr), "last", t(allr[-1]), f(allr[-1]["u"]))
