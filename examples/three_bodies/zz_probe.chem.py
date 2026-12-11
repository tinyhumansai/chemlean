from chemlean import *
_e = use("three_body_ellipsoid")
print(sorted(n for n in dir(_e) if not n.startswith("__"))[:40])
import chemlean.library as lib
print(lib)
