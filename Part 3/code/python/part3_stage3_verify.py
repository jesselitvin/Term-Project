"""Part 3, Stage 3: brute-force check of the per-hour Q optimisation.

For every hour, the tap pair the Stage 2 schedule uses and its neighbours within 2 steps
(the pairs the schedule could have moved to instead; up to 25 per hour) are re-solved by
exhaustive search on the exact model:
  night (2 Qs): every point of a 5-kvar grid   (161^2  =    25,921 power flows)
  day   (4 Qs): every point of a 20-kvar grid  (41^2 x 31^2 = 1,615,441 power flows)
then SLSQP is started from the best voltage-feasible grid point. If that ends lower than
Stage 1 found, the Stage 1 value was not the global optimum for that pair: the better value
is saved here and Stage 2 picks it up on its next run.

Checkpointed after every tap pair in work\\stage3\\hour_XX.npz (written atomically); pairs
already checked are skipped, so a stopped run resumes where it left off (losing only the
pairs in progress), and after a re-run of Stage 2 only new pairs are added.
Usage:  python part3_stage3_verify.py                  (all hours)
        python part3_stage3_verify.py --hours 5-12 --workers 7
        python part3_stage3_verify.py --hours 1-4 20-24 --all-pairs   (every tap pair; ~70 min)
"""
import os
import time
import argparse
import multiprocessing as mp
import numpy as np
import pandas as pd

from part3_common import load_case, pf_exact, sq_dev, feasible, TAPS, WORK, PV_ON_HOURS, VMIN, VMAX
from part3_stage1_tables import solve_pair, nvars, parse_hours
from part3_stage2_schedule import load_tables

STAGE3 = os.path.join(WORK, 'stage3')
CHUNK = 60000
REL_TOL = 1e-9                     # improvement smaller than this (relative) counts as "same"


def grid_axes(hour):
    if nvars(hour) == 2:
        return [np.arange(-400, 400.1, 5.0)] * 2
    return [np.arange(-400, 400.1, 20.0)] * 2 + [np.arange(-300, 300.1, 20.0)] * 2


def brute_force(args):
    hour, n1, n2 = args
    c = load_case(hour)
    t1, t2 = TAPS[n1 + 16], TAPS[n2 + 16]
    axes = grid_axes(hour)
    G = np.array([a.ravel() for a in np.meshgrid(*axes, indexing='ij')]).T
    k = G.shape[1]
    best_f, best_x = np.inf, None
    for s in range(0, len(G), CHUNK):
        g = G[s:s + CHUNK]
        q = np.zeros((len(g), 4)); q[:, :k] = g
        V = pf_exact(c, q[:, 0], q[:, 1], t1, t2, q[:, 2], q[:, 3])
        f = np.where(feasible(V), sq_dev(V), np.inf)
        j = int(np.argmin(f))
        if f[j] < best_f:
            best_f, best_x = float(f[j]), g[j]
    if best_x is None:                          # no feasible grid point
        return n1, n2, len(G), np.inf, np.inf, np.full(4, np.nan)
    _, _, q, f_pol, _, _, _ = solve_pair((hour, n1, n2, [best_x]))
    if not np.isfinite(f_pol):                  # polish failed: keep the grid point
        q = np.zeros(4); q[:k] = best_x; f_pol = best_f
    return n1, n2, len(G), best_f, f_pol, q


def replace_with_retry(src, dst, tries=60):
    """os.replace, retried: OneDrive (or a virus scanner) can briefly lock a just-written file."""
    for i in range(tries):
        try:
            os.replace(src, dst)
            return
        except PermissionError:
            if i == tries - 1:
                raise
            time.sleep(0.5)


def run_hour(hour, pairs, workers):
    f = os.path.join(STAGE3, f'hour_{hour:02d}.npz')
    old = None
    if os.path.exists(f):
        with np.load(f) as z:                    # close the file so it can be replaced later
            old = {k: z[k] for k in z.files}
    done = set() if old is None else set(zip(old['n1'].tolist(), old['n2'].tolist()))
    todo = [p for p in pairs if p not in done]
    if not todo:
        print(f'hour {hour:2d}: all {len(pairs)} pairs already checked', flush=True)
        return
    t0 = time.time()
    s1 = np.load(os.path.join(WORK, 'stage1', f'hour_{hour:02d}.npz'))
    s1map = {(a, b): v for a, b, v in zip(s1['n1'].tolist(), s1['n2'].tolist(), s1['sqdev'])}
    keys = ('n1', 'n2', 'n_grid', 'grid_sqdev', 'best_sqdev', 'best_Q', 'stage1_sqdev')
    rows = {k: [] for k in keys}                 # everything saved so far, old + new
    if old is not None:
        for k in keys:
            rows[k] = list(old[k])
    os.makedirs(STAGE3, exist_ok=True)
    out = []
    print(f'hour {hour:2d}: {len(todo)} pairs to check ({len(done)} already done)', flush=True)
    with mp.Pool(workers) as pool:
        # save after every pair, so a stop loses at most the pairs still running
        for o in pool.imap_unordered(brute_force, [(hour, a, b) for a, b in todo], chunksize=1):
            out.append(o)
            for k, v in zip(keys, (o[0], o[1], o[2], o[3], o[4], o[5], s1map[(o[0], o[1])])):
                rows[k].append(v)
            tmp = f[:-4] + '.tmp.npz'
            np.savez(tmp, hour=hour, **{k: np.array(rows[k]) for k in keys})
            replace_with_retry(tmp, f)           # atomic: the checkpoint is never half-written
            print(f'  hour {hour:2d} pair ({o[0]:+d}, {o[1]:+d}) done '
                  f'[{len(out)}/{len(todo)}, {time.time() - t0:.0f} s]', flush=True)
    stage1 = np.array([s1map[(o[0], o[1])] for o in out])
    # report on the pairs just checked
    b, g = np.array([o[4] for o in out]), np.array([o[3] for o in out])
    better = (b < stage1 * (1 - REL_TOL)) & np.isfinite(b)
    newly_feasible = np.isfinite(b) & ~np.isfinite(stage1)
    grid_beats = (g < stage1 * (1 - REL_TOL))
    msg = (f'hour {hour:2d}: {len(todo)} pairs, {out[0][2]:,} grid points each; '
           f'grid below Stage 1 on {grid_beats.sum()}; polished below Stage 1 on {better.sum()} '
           f'(of which {newly_feasible.sum()} Stage 1 had as infeasible)')
    if better.any():
        gain = np.max(np.where(better & np.isfinite(stage1), (stage1 - b) / stage1, 0))
        msg += f'; largest relative gain {gain:.2e}'
    msg += f'; {time.time() - t0:.0f} s'
    print(msg, flush=True)
    with open(os.path.join(STAGE3, 'stage3_log.txt'), 'a', encoding='utf-8') as fh:
        fh.write(time.strftime('%Y-%m-%d %H:%M  ') + msg + '\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--hours', nargs='*', default=['1-24'])
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--all-pairs', action='store_true',
                    help='check all 1,089 tap pairs, not only the schedule pair +/-2 steps '
                         '(about 8 min per night hour, about 5 h per day hour)')
    a = ap.parse_args()
    sched = pd.read_csv(os.path.join(WORK, 'stage2_schedule.csv'))
    cost, _ = load_tables(verbose=False)
    for h in parse_hours(a.hours):
        if a.all_pairs:
            pairs = [(n1, n2) for n1 in range(-16, 17) for n2 in range(-16, 17)]
        else:
            r = sched[sched.hour == h].iloc[0]
            pairs = [(int(r.n1) + d1, int(r.n2) + d2) for d1 in range(-2, 3) for d2 in range(-2, 3)
                     if abs(int(r.n1) + d1) <= 16 and abs(int(r.n2) + d2) <= 16]
        run_hour(h, pairs, a.workers)
