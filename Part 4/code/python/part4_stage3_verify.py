"""Part 4, Stage 3: brute-force check of the per-(hour, configuration) Q optimisation.

There are only 24 valid configurations, so by default EVERY configuration in every requested
hour is re-solved by exhaustive search on the exact model:
  night (2 Qs): every point of a 5-kvar grid   (161^2  =    25,921 power flows)
  day   (4 Qs): every point of a 20-kvar grid  (41^2 x 31^2 = 1,615,441 power flows)
then SLSQP (same set-up as Stage 1) is started from the best voltage-feasible grid point. If that
ends lower than Stage 1 found (relative 1e-9), the better value is saved here and Stage 2
picks it up on its next run. A configuration Stage 1 had as infeasible but the grid finds
feasible is also reported.

Checkpointed after EVERY configuration in work\\stage3\\hour_XX.npz (atomic write, retried if
OneDrive briefly locks the file); configurations already checked are skipped, so a stopped
run resumes where it left off, losing only the configurations in progress.

Usage:  python part4_stage3_verify.py                        (all hours, all configurations)
        python part4_stage3_verify.py --hours 1-4 20-24      (night: about 1 min per hour)
        python part4_stage3_verify.py --hours 5-19           (day: roughly 10 min per hour on 7 cores)
        python part4_stage3_verify.py --near-path            (only the schedule's configuration and
                                                              those within one swap of it, per hour)
Log: work\\stage3\\stage3_log.txt (one line per finished hour).
"""
import os
import time
import argparse
import multiprocessing as mp
import numpy as np
import pandas as pd

from part4_common import enumerate_configs, n_changes, sq_dev, feasible, nvars, parse_hours, WORK
from part4_stage1_tables import solve_config, get_net

STAGE3 = os.path.join(WORK, 'stage3')
CHUNK = 60000
REL_TOL = 1e-9


def grid_axes(hour):
    if nvars(hour) == 2:
        return [np.arange(-400, 400.1, 5.0)] * 2
    return [np.arange(-400, 400.1, 20.0)] * 2 + [np.arange(-300, 300.1, 20.0)] * 2


def brute_force(args):
    hour, cid = args
    net = get_net(hour, cid)
    axes = grid_axes(hour)
    G = np.array([a.ravel() for a in np.meshgrid(*axes, indexing='ij')]).T
    k = G.shape[1]
    best_f, best_x = np.inf, None
    for s in range(0, len(G), CHUNK):
        g = G[s:s + CHUNK]
        V = net.V(g)
        f = np.where(feasible(V), sq_dev(V), np.inf)
        j = int(np.argmin(f))
        if f[j] < best_f:
            best_f, best_x = float(f[j]), g[j]
    if best_x is None:                                  # no feasible grid point
        return cid, len(G), np.inf, np.inf, np.full(4, np.nan)
    _, _, q, f_pol, _, _, _ = solve_config((hour, cid, [best_x]))
    if not np.isfinite(f_pol):                          # polish failed: keep the grid point
        q = np.zeros(4); q[:k] = best_x; f_pol = best_f
    return cid, len(G), best_f, f_pol, q


def replace_with_retry(src, dst, tries=60):
    for i in range(tries):
        try:
            os.replace(src, dst)
            return
        except PermissionError:
            if i == tries - 1:
                raise
            time.sleep(0.5)


def run_hour(hour, cids, workers):
    f = os.path.join(STAGE3, f'hour_{hour:02d}.npz')
    old = None
    if os.path.exists(f):
        with np.load(f) as z:
            old = {k: z[k] for k in z.files}
    done = set() if old is None else set(old['config'].tolist())
    todo = [c for c in cids if c not in done]
    if not todo:
        print(f'hour {hour:2d}: all {len(cids)} configurations already checked', flush=True)
        return
    t0 = time.time()
    with np.load(os.path.join(WORK, 'stage1', f'hour_{hour:02d}.npz')) as s1:
        s1map = dict(zip(s1['config'].tolist(), s1['sqdev']))
    keys = ('config', 'n_grid', 'grid_sqdev', 'best_sqdev', 'best_Q', 'stage1_sqdev')
    rows = {k: ([] if old is None else list(old[k])) for k in keys}
    os.makedirs(STAGE3, exist_ok=True)
    out = []
    print(f'hour {hour:2d}: {len(todo)} configurations to check ({len(done)} already done)', flush=True)
    with mp.Pool(workers) as pool:
        for o in pool.imap_unordered(brute_force, [(hour, c) for c in todo], chunksize=1):
            out.append(o)
            for k, v in zip(keys, (o[0], o[1], o[2], o[3], o[4], s1map[o[0]])):
                rows[k].append(v)
            tmp = f[:-4] + '.tmp.npz'
            np.savez(tmp, hour=hour, **{k: np.array(rows[k]) for k in keys})
            replace_with_retry(tmp, f)
            print(f'  hour {hour:2d} config {o[0]:2d} done [{len(out)}/{len(todo)}, {time.time() - t0:.0f} s]',
                  flush=True)
    stage1 = np.array([s1map[o[0]] for o in out])
    b, g = np.array([o[3] for o in out]), np.array([o[2] for o in out])
    better = (b < stage1 * (1 - REL_TOL)) & np.isfinite(b)
    newly_feasible = np.isfinite(b) & ~np.isfinite(stage1)
    grid_beats = g < stage1 * (1 - REL_TOL)
    msg = (f'hour {hour:2d}: {len(todo)} configurations, {out[0][1]:,} grid points each; '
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
    ap.add_argument('--near-path', action='store_true',
                    help="only the schedule's configuration and those within one swap of it")
    a = ap.parse_args()
    configs = enumerate_configs()
    sched = pd.read_csv(os.path.join(WORK, 'stage2_schedule.csv')) if a.near_path else None
    for h in parse_hours(a.hours):
        if a.near_path:
            c0 = configs[int(sched.loc[sched.hour == h, 'config'].item())]
            cids = [i for i, c in enumerate(configs) if n_changes(c, c0) <= 2]
        else:
            cids = list(range(len(configs)))
        run_hour(h, cids, a.workers)
