#!/usr/bin/env python3
"""Optional existence check: a joint [6/11] minimax at x0, W = 2^5, rel 1e-15.

Not part of the M3/M4 deliverable.  The fixed-denominator re-fit of the
deposited [6/11] fit misses the 1e-15 target (1.36e-15).  This script asks
whether a *different* [6/11] fit, with its own denominator, meets at 60
digits: the generator's rat_remez and rat_lawson solve the joint rational
minimax.  Slow; run only if wanted.
"""

import importlib.util
import sys
from pathlib import Path

H = Path(r"C:\Users\myaml\dev\_harness-v1045\coefficient-count-sweep")
SCRATCH = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def main():
    g = load("boys_gen", H / "records/chebyshev_recount/generators/"
             "gen_boys_coefficients_v5.0.0.py")
    g.mp.dps = g.RAT_DPS
    cs = load("count_sweep", H / "count_sweep.py")
    c60 = load("c60", H / "control-60dig/control_60dig_brasil.py")
    a = g.mpf("11.899848152108484")
    b = a + g.mpf("32")
    ts, xs = cs.make_nodes(g, a, b, 2000)
    fs = cs.reference(g, xs)
    indices = list(range(0, 2001, 5))
    ts_double = [float(t) for t in ts]
    fs_70 = [c60.f0_mp(c60.mp.mpf(float(x))) for x in xs]
    for name, solver, kwargs in (
            ("remez", g.rat_remez, {"iters": 60}),
            ("lawson", g.rat_lawson, {"outer": 300})):
        print(f"solving [6/11] with {name} ...", flush=True)
        try:
            result = solver(6, 11, indices, ts, fs, None, **kwargs)
        except Exception as ex:  # noqa: BLE001
            print(name, "exception", repr(ex), flush=True)
            continue
        if result is None:
            print(name, "returned None", flush=True)
            continue
        _, p, q = result
        P = [c60.mp.mpf(c) for c in p]
        Q = [c60.mp.mpf(1)] + [c60.mp.mpf(c) for c in q]
        score = c60.score_at_60(P, Q, ts_double, fs_70, 1e-15)
        print(name, "e60", score["e60"], "e64r", score["e64r"],
              "e64", score["e64"], "meets60", score["meets60"], flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
