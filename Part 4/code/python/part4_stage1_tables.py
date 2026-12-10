"""Part 4, Stage 1: for every hour t and every valid configuration C, the best DER reactive
powers on the exact DistFlow model WITH the voltage limits enforced (taps fixed at 1.0125).

Same method as Part 3 Stage 1, with configurations in place of tap pairs:
  1. Vectorised grid over the Q box (night: 2 wind Qs, 17x17 at 50 kvar;
     day: 2 wind + 2 PV Qs, 5^4 at 200 / 150 kvar).
  2. SLSQP with the 64 voltage limits as constraints (1e-7 pu margin), started from the grid's
     best point, its best voltage-feasible point (or least-violating point), and Q = 0.
  3. Keep the best result the exact power flow confirms is within limits.
Result per (hour, C): c_t(C) = lowest mean (V-1)^2 (inf if no Q keeps the limits) and its Qs.

Checkpointed: one file per hour in work\\stage1\\ (existing hours skipped unless --redo).
Usage:  python part4_stage1_tables.py                  (all hours not yet done)
        python part4_stage1_tables.py --hours 1-4 --redo 2
"""
import os
import time
import argparse
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize

from part4_common import (enumerate_configs, build_topology, load_hour, Net, sq_dev, feasible, nvars,
                          q_bounds, parse_hours, WORK, VMIN, VMAX, NB)

SCALE = 1e4
H_FD = 0.01                                     # kvar, finite-difference step
MARGIN = 1e-7                                   # pu, inside 0.95-1.05
STAGE1 = os.path.join(WORK, 'stage1')

_NETS = {}


def get_net(hour, cid):
    k = (hour, cid)
    if k not in _NETS:
        _NETS[k] = Net(load_hour(hour), build_topology(enumerate_configs()[cid]))
    return _NETS[k]


class Evaluator:
    """Exact power flow for one (hour, configuration) with cached voltages and FD Jacobian."""

    def __init__(self, net, k):
        self.net, self.k = net, k
        self.cache, self.jcache = {}, {}

    def V(self, x):
        key = tuple(np.round(x, 12))
        if key not in self.cache:
            self.cache[key] = self.net.V1(x)
        return self.cache[key]

    def J(self, x):
        key = tuple(np.round(x, 12))
        if key not in self.jcache:
            V0 = self.V(x)
            J = np.empty((NB, self.k))
            for i in range(self.k):
                xp = np.array(x, float); xp[i] += H_FD
                J[:, i] = (self.V(xp) - V0) / H_FD
            self.jcache[key] = J
        return self.jcache[key]

    def f(self, x):
        return SCALE * sq_dev(self.V(x))

    def g(self, x):
        return SCALE * 2.0 / NB * (self.V(x) - 1.0) @ self.J(x)


def solve_config(args):
    """Constrained Q optimisation for one (hour, configuration), from several starts."""
    hour, cid, starts = args
    k = nvars(hour)
    ev = Evaluator(get_net(hour, cid), k)
    m = MARGIN
    cons = [dict(type='ineq', fun=lambda x: ev.V(x)[1:] - VMIN - m, jac=lambda x: ev.J(x)[1:]),
            dict(type='ineq', fun=lambda x: VMAX - m - ev.V(x)[1:], jac=lambda x: -ev.J(x)[1:])]
    bnds = q_bounds(hour)
    lo = np.array([b[0] for b in bnds]); hi = np.array([b[1] for b in bnds])
    best_x, best_f, results = None, np.inf, []
    for x0 in starts:                                   # a feasible start is itself a fallback answer
        V0 = ev.V(np.asarray(x0, float))
        if feasible(V0) and sq_dev(V0) < best_f:
            best_x, best_f = np.asarray(x0, float), float(sq_dev(V0))
    for x0 in starts:
        try:
            res = minimize(ev.f, np.asarray(x0, float), jac=ev.g, method='SLSQP', bounds=bnds,
                           constraints=cons, options=dict(ftol=1e-13, maxiter=300))
            x = np.clip(res.x, lo, hi)
        except Exception:
            continue
        V = ev.V(x)
        ok = bool(feasible(V))
        fx = float(sq_dev(V))
        results.append(fx if ok else np.inf)
        if ok and fx < best_f:
            best_x, best_f = x, fx
    if best_x is None:
        return hour, cid, np.full(4, np.nan), np.inf, np.nan, np.nan, results
    V = ev.V(best_x)
    q4 = np.zeros(4); q4[:k] = best_x
    return hour, cid, q4, best_f, float(V.min()), float(V.max()), results


def grid_starts(hour, cid):
    """Coarse vectorised grid for one (hour, configuration) -> start points, grid feasible?"""
    k = nvars(hour)
    if k == 2:
        axes = [np.linspace(-400, 400, 17)] * 2
    else:
        axes = [np.linspace(-400, 400, 5)] * 2 + [np.linspace(-300, 300, 5)] * 2
    G = np.array([a.ravel() for a in np.meshgrid(*axes, indexing='ij')]).T
    V = get_net(hour, cid).V(G)
    obj = sq_dev(V)
    viol = np.maximum(0, VMIN - V).sum(1) + np.maximum(0, V - VMAX).sum(1)
    pts = [G[np.argmin(obj)], np.zeros(k)]
    if (viol == 0).any():
        pts.append(G[np.argmin(np.where(viol == 0, obj, np.inf))])
    else:
        pts.append(G[np.argmin(viol)])
    uniq = []
    for p in pts:
        if not any(np.allclose(p, u) for u in uniq):
            uniq.append(p)
    return uniq, bool((viol == 0).any())


def job(args):
    hour, cid = args
    starts, gfeas = grid_starts(hour, cid)
    return solve_config((hour, cid, starts)) + (gfeas,)


def run_hours(hours, workers):
    nc = len(enumerate_configs())
    t0 = time.time()
    with mp.Pool(workers) as pool:
        out = pool.map(job, [(h, c) for h in hours for c in range(nc)], chunksize=2)
    os.makedirs(STAGE1, exist_ok=True)
    for h in hours:
        o = sorted([r for r in out if r[0] == h], key=lambda r: r[1])
        f = np.array([r[3] for r in o])
        spread = np.array([(max(v for v in r[6] if np.isfinite(v)) - min(r[6])) if np.isfinite(r[3]) else np.nan
                           for r in o])
        np.savez(os.path.join(STAGE1, f'hour_{h:02d}.npz'), hour=h, config=np.array([r[1] for r in o]),
                 Q=np.array([r[2] for r in o]), sqdev=f, Vmin=np.array([r[4] for r in o]),
                 Vmax=np.array([r[5] for r in o]), grid_feasible=np.array([r[7] for r in o]),
                 start_spread=spread)
        j = int(np.argmin(f))
        msg = (f'hour {h:2d}: {np.isfinite(f).sum():2d} of {nc} configurations feasible; best config {j} '
               f'RMS {np.sqrt(f[j]):.6f}; starts disagreed by >1e-10 on {(spread > 1e-10).sum()}')
        print(msg, flush=True)
        with open(os.path.join(STAGE1, 'stage1_log.txt'), 'a', encoding='utf-8') as fh:
            fh.write(time.strftime('%Y-%m-%d %H:%M  ') + msg + '\n')
    print(f'{len(hours)} hours in {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--hours', nargs='*', default=['1-24'])
    ap.add_argument('--redo', nargs='*', default=[], help='hours to recompute even if saved')
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    redo = set(parse_hours(a.redo))
    hours = [h for h in sorted(set(parse_hours(a.hours)) | redo)
             if h in redo or not os.path.exists(os.path.join(STAGE1, f'hour_{h:02d}.npz'))]
    skipped = sorted(set(parse_hours(a.hours)) - set(hours))
    if skipped:
        print('already done, skipped: hours ' + ', '.join(map(str, skipped)), flush=True)
    if hours:
        run_hours(hours, a.workers)
