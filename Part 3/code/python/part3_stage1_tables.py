"""Part 3, Stage 1: for every hour t and every tap pair (n1, n2), the best DER reactive
powers on the exact DistFlow model WITH the voltage limits enforced.

Result per hour: the lowest mean (V-1)^2 that pair can reach in that hour while keeping all
33 buses within 0.95-1.05 pu (inf if no Q setting can), and the Qs that reach it.
Because the Qs of hour t affect only hour t, these tables make the 24-hour problem exact:
Stage 2 only has to choose the tap path.

Search per (hour, pair):
  1. Vectorised grid over the Q box (night: 2 wind Qs, 17x17 at 50 kvar;
     day: 2 wind + 2 PV Qs, 5^4 at 200 / 150 kvar).
  2. SLSQP with the 64 voltage limits as constraints, started from: the grid's best point,
     its best voltage-feasible point, its least-violating point, and Q = 0.
  3. Keep the best result that the exact power flow confirms is within limits.

Checkpointed: one file per hour in work\\stage1\\, existing hours are skipped.
Usage:  python part3_stage1_tables.py                 (all hours not yet done)
        python part3_stage1_tables.py --hours 1-4 20-24
        python part3_stage1_tables.py --workers 6 --redo 13
"""
import os
import sys
import time
import argparse
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize

from part3_common import (load_case, pf_exact, pf_exact_scalar, sq_dev, feasible, TAPS, STEPS,
                          WORK, PV_ON_HOURS, VMIN, VMAX, NB)

SCALE = 1e4
H_FD = 0.01                                     # kvar, finite-difference step
MARGIN = 1e-7                                   # pu, safety margin inside 0.95-1.05 for SLSQP
STAGE1 = os.path.join(WORK, 'stage1')


def nvars(hour):
    return 4 if hour in PV_ON_HOURS else 2


def bounds(hour):
    return [(-400.0, 400.0)] * 2 + ([(-300.0, 300.0)] * 2 if nvars(hour) == 4 else [])


def full_q(x):
    """[Qw1, Qw2, Qpv1, Qpv2] from a 2- or 4-vector."""
    x = list(x)
    return x + [0.0] * (4 - len(x))


class Evaluator:
    """Exact power flow for one (hour, tap pair) with cached voltages and FD Jacobian."""

    def __init__(self, case, t1, t2, k):
        self.c, self.t1, self.t2, self.k = case, t1, t2, k
        self.cache = {}
        self.jcache = {}

    def V(self, x):
        key = tuple(np.round(x, 12))
        if key not in self.cache:
            q = full_q(x)
            self.cache[key] = pf_exact_scalar(self.c, q[0], q[1], self.t1, self.t2, q[2], q[3])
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


def solve_pair(args):
    """Constrained Q optimisation for one tap pair, from several starts."""
    hour, n1, n2, starts = args
    c = load_case(hour)
    k = nvars(hour)
    ev = Evaluator(c, TAPS[n1 + 16], TAPS[n2 + 16], k)
    m = MARGIN                                          # land strictly inside the limits
    cons = [dict(type='ineq', fun=lambda x: ev.V(x)[1:] - VMIN - m, jac=lambda x: ev.J(x)[1:]),
            dict(type='ineq', fun=lambda x: VMAX - m - ev.V(x)[1:], jac=lambda x: -ev.J(x)[1:])]
    bnds = bounds(hour)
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
        return n1, n2, np.full(4, np.nan), np.inf, np.nan, np.nan, results
    V = ev.V(best_x)
    return n1, n2, np.array(full_q(best_x)), best_f, float(V.min()), float(V.max()), results


def grid_starts(hour):
    """Vectorised grid over the Q box for all 1,089 pairs -> list of start points per pair."""
    c = load_case(hour)
    k = nvars(hour)
    if k == 2:
        axes = [np.linspace(-400, 400, 17)] * 2
    else:
        axes = [np.linspace(-400, 400, 5)] * 2 + [np.linspace(-300, 300, 5)] * 2
    G = np.array([a.ravel() for a in np.meshgrid(*axes, indexing='ij')]).T     # (m, k)
    Gq = np.zeros((len(G), 4)); Gq[:, :k] = G
    starts = {}
    for n1 in STEPS:
        for n2 in STEPS:
            V = pf_exact(c, Gq[:, 0], Gq[:, 1], TAPS[n1 + 16], TAPS[n2 + 16], Gq[:, 2], Gq[:, 3])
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
            starts[(int(n1), int(n2))] = (uniq, bool((viol == 0).any()), float(obj.min()))
    return starts


def run_hour(hour, workers):
    t0 = time.time()
    starts = grid_starts(hour)
    t_grid = time.time() - t0
    jobs = [(hour, n1, n2, s[0]) for (n1, n2), s in starts.items()]
    with mp.Pool(workers) as pool:
        out = pool.map(solve_pair, jobs, chunksize=8)
    n1 = np.array([o[0] for o in out]); n2 = np.array([o[1] for o in out])
    Q = np.array([o[2] for o in out]); f = np.array([o[3] for o in out])
    vmin = np.array([o[4] for o in out]); vmax = np.array([o[5] for o in out])
    grid_feas = np.array([starts[(a, b)][1] for a, b in zip(n1, n2)])
    # how far apart the starts ended (multi-start spread, among feasible finishes)
    spread = np.array([(max(r for r in o[6] if np.isfinite(r)) - min(o[6])) if np.isfinite(o[3]) else np.nan
                       for o in out])
    os.makedirs(STAGE1, exist_ok=True)
    np.savez(os.path.join(STAGE1, f'hour_{hour:02d}.npz'), hour=hour, n1=n1, n2=n2, Q=Q, sqdev=f,
             Vmin=vmin, Vmax=vmax, grid_feasible=grid_feas, start_spread=spread)
    j = int(np.argmin(f))
    msg = (f'hour {hour:2d}: {np.isfinite(f).sum():4d} feasible pairs '
           f'(grid found a feasible point for {grid_feas.sum()}); best n=({n1[j]:+d},{n2[j]:+d}) '
           f'RMS {np.sqrt(f[j]):.6f}; starts disagreed by >1e-10 on {(spread > 1e-10).sum()} pairs; '
           f'{time.time() - t0:.0f} s (grid {t_grid:.0f} s)')
    print(msg, flush=True)
    with open(os.path.join(STAGE1, 'stage1_log.txt'), 'a', encoding='utf-8') as fh:
        fh.write(time.strftime('%Y-%m-%d %H:%M  ') + msg + '\n')


def parse_hours(tokens):
    hours = []
    for tok in tokens:
        a, _, b = tok.partition('-')
        hours += list(range(int(a), int(b or a) + 1))
    return hours


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--hours', nargs='*', default=['1-24'])
    ap.add_argument('--redo', nargs='*', default=[], help='hours to recompute even if saved')
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    redo = set(parse_hours(a.redo))
    hours = sorted(set(parse_hours(a.hours)) | redo)
    for h in hours:
        if os.path.exists(os.path.join(STAGE1, f'hour_{h:02d}.npz')) and h not in redo:
            print(f'hour {h:2d}: already done, skipped', flush=True)
            continue
        run_hour(h, a.workers)
