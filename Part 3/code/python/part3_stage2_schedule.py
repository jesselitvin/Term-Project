"""Part 3, Stage 2: the optimal 24-hour tap schedule by dynamic programming.

State in hour t = tap pair (n1, n2); cost of a state = best mean (V-1)^2 of that hour with
that pair (Stage 1 table, improved by any Stage 3 results; inf if no Q keeps the limits).
Allowed moves: |n1(t) - n1(t-1)| <= 2 and |n2(t) - n2(t-1)| <= 2, t = 2..24.
Daily cycle: n(24) = n(1). Handled exactly by running the DP once per possible starting
pair (all 1,089 at once, vectorised) and keeping only paths that end where they started.

Because the Qs of hour t only affect hour t, minimising the sum of these per-hour minima
over tap paths gives the exact optimum of the full 144-variable problem (up to the accuracy
of the per-hour Q optimisation, which Stage 3 checks).

Writes work\\stage2_schedule.csv and prints the schedule.
"""
import os
import glob
import numpy as np
import pandas as pd

from part3_common import TAPS, WORK

STAGE1 = os.path.join(WORK, 'stage1')
STAGE3 = os.path.join(WORK, 'stage3')
K = 2                                                    # max tap steps per hour


def load_tables(verbose=True):
    """cost[t-1, n1+16, n2+16] and Q[t-1, n1+16, n2+16, 4]; Stage 3 improvements applied."""
    cost = np.full((24, 33, 33), np.inf)
    Q = np.full((24, 33, 33, 4), np.nan)
    for t in range(1, 25):
        f = os.path.join(STAGE1, f'hour_{t:02d}.npz')
        if not os.path.exists(f):
            raise SystemExit(f'Stage 1 is missing hour {t}: run part3_stage1_tables.py first')
        d = np.load(f)
        i, j = d['n1'] + 16, d['n2'] + 16
        cost[t - 1, i, j] = d['sqdev']
        Q[t - 1, i, j] = d['Q']
    n_imp = 0
    for f in sorted(glob.glob(os.path.join(STAGE3, 'hour_*.npz'))):
        d = np.load(f)
        t = int(d['hour'])
        for a, b, val, q in zip(d['n1'], d['n2'], d['best_sqdev'], d['best_Q']):
            if val < cost[t - 1, a + 16, b + 16]:
                cost[t - 1, a + 16, b + 16] = val
                Q[t - 1, a + 16, b + 16] = q
                n_imp += 1
    if verbose and n_imp:
        print(f'applied {n_imp} Stage 3 improvements to the Stage 1 tables')
    return cost, Q


def dp_cyclic(cost):
    """Exact minimum over cyclic, ramp-limited tap paths. Returns (total, path[24 x 2])."""
    T = cost.shape[0]
    S = 33 * 33
    D = np.full((S, 33, 33), np.inf)
    s_idx = np.arange(S)
    D[s_idx, s_idx // 33, s_idx % 33] = cost[0].ravel()          # start pair s in hour 1
    offs = [(a, b) for a in range(-K, K + 1) for b in range(-K, K + 1)]
    back = np.zeros((T, S, 33, 33), dtype=np.uint8)
    for t in range(1, T):
        P = np.pad(D, ((0, 0), (K, K), (K, K)), constant_values=np.inf)
        best = np.full_like(D, np.inf)
        arg = np.zeros(D.shape, dtype=np.uint8)
        for k, (a, b) in enumerate(offs):                       # predecessor = (i+a, j+b)
            cand = P[:, K + a:K + a + 33, K + b:K + b + 33]
            better = cand < best
            best[better] = cand[better]
            arg[better] = k
        D = best + cost[t][None]
        back[t] = arg
    total = D[s_idx, s_idx // 33, s_idx % 33]                     # must end where it started
    s = int(np.argmin(total))
    if not np.isfinite(total[s]):
        raise SystemExit('no feasible cyclic tap schedule exists')
    path = np.zeros((T, 2), dtype=int)
    i, j = s // 33, s % 33
    for t in range(T - 1, -1, -1):
        path[t] = (i - 16, j - 16)
        if t > 0:
            a, b = offs[back[t, s, i, j]]
            i, j = i + a, j + b
    assert tuple(path[0]) == (s // 33 - 16, s % 33 - 16)
    return float(total[s]), path


def main():
    cost, Q = load_tables()
    total, path = dp_cyclic(cost)
    T = cost.shape[0]
    rows = []
    for t in range(T):
        i, j = path[t] + 16
        rows.append(dict(hour=t + 1, n1=path[t, 0], n2=path[t, 1], Tap1=TAPS[i], Tap2=TAPS[j],
                         Q_wind1=Q[t, i, j, 0], Q_wind2=Q[t, i, j, 1], Q_PV1=Q[t, i, j, 2],
                         Q_PV2=Q[t, i, j, 3], sqdev=cost[t, i, j],
                         hour_best_sqdev=np.nanmin(np.where(np.isfinite(cost[t]), cost[t], np.nan))))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(WORK, 'stage2_schedule.csv'), index=False, float_format='%.12g')
    # checks on the path itself
    steps = np.abs(np.diff(path, axis=0)).max()
    assert steps <= K and (path[0] == path[-1]).all()
    lower = df.hour_best_sqdev.mean()
    print(df[['hour', 'n1', 'n2', 'Q_wind1', 'Q_wind2', 'Q_PV1', 'Q_PV2']].round(1).to_string(index=False))
    print(f'\nDP optimum: RMS metric {np.sqrt(total / T):.7f} (Python exact model)')
    print(f'Without the tap-speed and daily-cycle rules (each hour on its own): {np.sqrt(lower):.7f}')
    print(f'Largest tap move {steps} steps; Tap(1) = Tap(24) = steps ({path[0, 0]:+d}, {path[0, 1]:+d})')


if __name__ == '__main__':
    main()
