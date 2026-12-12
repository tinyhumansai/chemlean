import sys, time, signal
sys.path.insert(0, "tests")
import test_each_n as t
class Slow(Exception): pass
def h(*a): raise Slow()
signal.signal(signal.SIGALRM, h)
shown = refused = bad = slow = 0
for seed in range(120):
    signal.alarm(20)
    t0=time.time()
    try:
        s, f = t._attack(seed)
    except Slow:
        slow += 1; print("slow", seed, flush=True); continue
    finally:
        signal.alarm(0)
    shown += s; refused += (not s); bad += (s and f)
    if time.time()-t0 > 3: print("took", seed, round(time.time()-t0), flush=True)
print(f"shown {shown}, refused {refused}, false-and-shown {bad}, slow {slow}", flush=True)
