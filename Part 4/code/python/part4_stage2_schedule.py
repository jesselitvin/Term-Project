"""Part 4, Stage 2: the optimal 24-hour switching schedule by dynamic programming.

State in hour t = configuration C (one of the valid radial configurations); cost of a state =
best mean (V-1)^2 of that hour in that configuration (Stage 1 table, improved by any Stage 3
results; inf if no Q keeps the limits).
Allowed moves: at most 2 of the 8 switch states change from one hour to the next (one swap),
t = 2..24, and also from hour 24 to hour 1 of the next day. Handled exactly by running the DP
once per starting configuration (all at once) and keeping only paths whose hour-24
configuration is within 2 changes of their hour-1 configuration.

Because the Qs of hour t only affect hour t, minimising the sum of these per-hour minima over
switching paths gives the exact optimum of the full problem (up to the accuracy of the
per-hour Q optimisation, which Stage 3 checks).

Writes work\\stage2_schedule.csv and prints the schedule.
"""
import os
import glob
import numpy as np
import pandas as pd

from part4_common import enumerate_configs, open_names, n_changes, NORMAL, SWITCH_NAMES, WORK

STAGE1 = os.path.join(WORK, 'stage1')
STAGE3 = os.path.join(WORK, 'stage3')
MAX_CHANGES = 2


def load_tables(verbose=True):
    """cost[t-1, C] and Q[t-1, C, 4]; Stage 3 improvements applied."""
    nc = len(enumerate_configs())
    cost = np.full((24, nc), np.inf)
    Q = np.full((24, nc, 4), np.nan)
    for t in range(1, 25):
        f = os.path.join(STAGE1, f'hour_{t:02d}.npz')
        if not os.path.exists(f):
            raise SystemExit(f'Stage 1 is missing hour {t}: run part4_stage1_tables.py first')
        with np.load(f) as d:
            cost[t - 1, d['config']] = d['sqdev']
            Q[t - 1, d['config']] = d['Q']
    n_imp = 0
    for f in sorted(glob.glob(os.path.join(STAGE3, 'hour_*.npz'))):
        with np.load(f) as d:
            t = int(d['hour'])
            for c, val, q in zip(d['config'], d['best_sqdev'], d['best_Q']):
                if val < cost[t - 1, c]:
                    cost[t - 1, c] = val
                    Q[t - 1, c] = q
                    n_imp += 1
    if verbose and n_imp:
        print(f'applied {n_imp} Stage 3 improvements to the Stage 1 tables')
    return cost, Q


def adjacency():
    C = enumerate_configs()
    return np.array([[n_changes(a, b) <= MAX_CHANGES for b in C] for a in C])


def dp_cyclic(cost, A):
    """Exact minimum over switching paths with the cyclic limit. Returns (total, path[24])."""
    T, n = cost.shape
    s_idx = np.arange(n)
    D = np.full((n, n), np.inf)                         # D[s, C]: start s in hour 1, now in C
    D[s_idx, s_idx] = cost[0]
    back = np.zeros((T, n, n), dtype=np.int16)
    prev_of = [np.flatnonzero(A[:, c]) for c in range(n)]
    for t in range(1, T):
        Dn = np.full_like(D, np.inf)
        for c in range(n):
            sub = D[:, prev_of[c]]
            j = np.argmin(sub, axis=1)
            Dn[:, c] = sub[s_idx, j] + cost[t, c]
            back[t, :, c] = prev_of[c][j]
        D = Dn
    closing = np.where(A.T, D, np.inf)                   # hour 24 config within 2 changes of hour 1's
    end = np.argmin(closing, axis=1)
    total = closing[s_idx, end]
    s = int(np.argmin(total))
    if not np.isfinite(total[s]):
        raise SystemExit('no feasible switching schedule exists')
    path = np.zeros(T, int)
    c = int(end[s])
    for t in range(T - 1, -1, -1):
        path[t] = c
        if t > 0:
            c = int(back[t, s, c])
    assert path[0] == s
    return float(total[s]), path


def main():
    configs = enumerate_configs()
    cost, Q = load_tables()
    A = adjacency()
    total, path = dp_cyclic(cost, A)
    T = cost.shape[0]
    rows = []
    for t in range(T):
        c = path[t]
        bits = configs[c]
        rows.append(dict(hour=t + 1, config=c, open=open_names(bits),
                         **{f'b_{n}': s for n, s in zip(SWITCH_NAMES, bits)},
                         Q_wind1=Q[t, c, 0], Q_wind2=Q[t, c, 1], Q_PV1=Q[t, c, 2], Q_PV2=Q[t, c, 3],
                         sqdev=cost[t, c], hour_best_sqdev=np.min(cost[t]), hour_best_config=int(np.argmin(cost[t])),
                         changes_from_previous=n_changes(bits, configs[path[t - 1]])))   # t = 0: from hour 24
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(WORK, 'stage2_schedule.csv'), index=False, float_format='%.12g')
    assert df.changes_from_previous.max() <= MAX_CHANGES
    normal = configs.index(NORMAL)
    print(df[['hour', 'config', 'open', 'Q_wind1', 'Q_wind2', 'Q_PV1', 'Q_PV2', 'changes_from_previous']]
          .round(1).to_string(index=False))
    print(f'\nDP optimum: RMS metric {np.sqrt(total / T):.7f} (Python exact model)')
    print(f'Each hour in its own best configuration, ignoring the switching limit: {np.sqrt(np.mean(np.min(cost, 1))):.7f}')
    if np.isfinite(cost[:, normal]).all():
        print(f'Normal configuration all day, best Q each hour (no switching):   {np.sqrt(np.mean(cost[:, normal])):.7f}')
    else:
        bad = [t + 1 for t in range(T) if not np.isfinite(cost[t, normal])]
        print(f'Normal configuration all day: infeasible in hours {bad}')
    print(f'Configurations used: {sorted(set(path.tolist()))}; switch changes per hour (incl. 24 -> 1): '
          f'max {df.changes_from_previous.max()}, total {df.changes_from_previous.sum()}')


if __name__ == '__main__':
    main()
