import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from chemlean import use
t=time.time()
k = use("for_ever_fence_kam")
print("ok", time.time()-t, k.what_the_kam_theorem_asks)
