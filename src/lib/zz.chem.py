from time import perf_counter

from chemlean import *

n = use("light_nuclei")


def f(q):
    return float(getattr(q, "value", q))


@theorem
def x():
    for c in ("0.4", "0.2"):
        t = perf_counter()
        b = n.burn(careful=c)
        p = f(b.protons)
        print(c, b.steps, round(f(b.helium_share), 5), f(b.deuterium) / p, f(b.helium_3 + b.tritium) / p, f(b.lithium + b.beryllium) / p, f(b.neutrons), round(perf_counter() - t, 2))
    for fam in (2, 4):
        b = n.burn(fam)
        print(fam, f(b.helium_share), f(b.deuterium) / f(b.protons))
    return True
