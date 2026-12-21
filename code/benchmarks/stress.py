"""Stress test: build the triangulation for large n and report time and memory.

Each size runs in a fresh process so that peak memory is per size.

Run from code/:  python3 -m benchmarks.stress [n ...]      (default: 100000)
                 python3 -m benchmarks.stress --no-gc 100000
"""
import gc
import math
import random
import resource
import subprocess
import sys
import time


def run_one(n: int, use_gc: bool) -> None:
    from src.divide_conquer import divide_and_conquer
    from src.primitives import Point
    if not use_gc:
        gc.disable()
    rng = random.Random(n)
    pts = [Point(rng.random(), rng.random(), i) for i in range(n)]
    t0 = time.perf_counter()
    dcel, _, _ = divide_and_conquer(pts)
    elapsed = time.perf_counter() - t0
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_mb = peak / (1e6 if sys.platform == "darwin" else 1e3)   # bytes on macOS, kB on Linux
    edges, tris = len(dcel.edge) // 2, len(dcel.triangles())
    hull = 3 * n - 3 - edges                                     # from E = 3n - 3 - h
    ok = tris == 2 * n - 2 - hull and all(e.twin.twin is e for e in dcel.edge.values())
    print(f"{n:>9} | {'on' if use_gc else 'off':>3} | {elapsed:9.2f} | {elapsed / (n * math.log2(n)) * 1e6:10.2f} | "
          f"{peak_mb:9.0f} | {peak_mb * 1e6 / n:9.0f} | {edges:>9} | {tris:>9} | {'ok' if ok else 'FAIL'}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--child":
        run_one(int(args[1]), args[2] == "gc")
    else:
        use_gc = "--no-gc" not in args
        sizes = [int(a) for a in args if not a.startswith("--")] or [100000]
        print(f"{'n':>9} | {'gc':>3} | {'time (s)':>9} | {'µs/nlog2n':>10} | {'peak MB':>9} | "
              f"{'bytes/n':>9} | {'edges':>9} | {'triangles':>9} | Euler")
        for n in sizes:
            subprocess.run([sys.executable, "-m", "benchmarks.stress", "--child", str(n),
                            "gc" if use_gc else "nogc"], check=True)
