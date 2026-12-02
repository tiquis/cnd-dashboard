"""Scalability of the core pipeline on bootstrap-resampled maize data (cutoff selection, norms, critical
chi-square; no report rendering). One untimed warm-up call, then k timed repetitions per size; peak
Python memory measured with tracemalloc in a separate call (tracemalloc slows execution)."""
import time, tracemalloc, platform, os
from common import *
df = load('maiz'); rng = np.random.default_rng(7)
cpu = [l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][:1]
print(f'platform: {platform.platform()}; python {platform.python_version()}; numpy {np.__version__}; pandas {pd.__version__}; scipy {__import__("scipy").__version__}; '
      f'CPU: {cpu[0] if cpu else "n/a"} x {os.cpu_count()}')
pipeline(df.sample(72, replace=True, random_state=1).reset_index(drop=True))     # warm-up
out = []
for n, reps in ((36, 7), (72, 7), (100, 7), (250, 5), (500, 5), (1000, 5), (2000, 3), (4000, 3), (8000, 3)):
    ts = []; pk = []
    for r in range(reps):
        s = df.sample(n, replace=True, random_state=int(rng.integers(1e9))).reset_index(drop=True)
        t = time.perf_counter(); pipeline(s); ts.append(time.perf_counter() - t)
        tracemalloc.start(); pipeline(s); pk.append(tracemalloc.get_traced_memory()[1] / 2 ** 20); tracemalloc.stop()
    out.append((n, reps, np.median(ts), min(ts), max(ts), np.median(pk)))
    print(f'n={n:5d} reps={reps} median={np.median(ts):7.2f}s range=[{min(ts):.2f},{max(ts):.2f}] peak(py)={np.median(pk):6.1f} MB', flush=True)
a = np.array([(o[0], o[2]) for o in out])
for lo, hi, lab in ((0, 6, '36-1000'), (0, 9, '36-8000'), (5, 9, '1000-8000')):
    k = np.polyfit(np.log(a[lo:hi, 0]), np.log(a[lo:hi, 1]), 1)[0]; print(lab, 'exponent %.2f' % k)
