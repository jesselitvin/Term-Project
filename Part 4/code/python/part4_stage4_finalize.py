"""Part 4, Stage 4 (Python side): write the cases for MATLAB validation.

Part4_Cases.csv, one row per (case, hour), with the decisions and this model's voltages:
  Optimal              : the Stage 2 schedule (after any Stage 3 improvements)
  Normal config, best Q: normal configuration all day (no switching), best Q each hour (Stage 1)
                         - shows what the switching itself adds
  Do nothing           : normal configuration, all Q = 0 (taps 1.0125, as fixed in Part 4)
Also copies the schedule to Part4_Schedule.csv.
Then: matlab -batch Part4_Validate (in CA_MATLAB_code), then python part4_figures.py.
"""
import os
import numpy as np
import pandas as pd

from part4_common import (enumerate_configs, build_topology, load_hour, Net, open_names, NORMAL,
                          SWITCH_NAMES, TAP_FIXED, OUT, WORK)
from part4_stage2_schedule import load_tables


def main():
    configs = enumerate_configs()
    normal = configs.index(NORMAL)
    sched = pd.read_csv(os.path.join(WORK, 'stage2_schedule.csv'))
    cost, Q = load_tables(verbose=False)
    rows = []
    for t in range(1, 25):
        case = load_hour(t)
        r = sched[sched.hour == t].iloc[0]
        cases = {'Optimal': (int(r.config), [r.Q_wind1, r.Q_wind2, r.Q_PV1, r.Q_PV2]),
                 'Do nothing': (normal, [0.0, 0.0, 0.0, 0.0])}
        if np.isfinite(cost[:, normal]).all():
            cases['Normal config, best Q'] = (normal, list(Q[t - 1, normal]))
        for name, (c, q) in cases.items():
            V = Net(case, build_topology(configs[c])).V1(q)
            row = dict(scenario=name, hour=t, config=c, open=open_names(configs[c]),
                       **{f'b_{n}': s for n, s in zip(SWITCH_NAMES, configs[c])},
                       Q_wind1=q[0], Q_wind2=q[1], Q_PV1=q[2], Q_PV2=q[3], Tap1=TAP_FIXED, Tap2=TAP_FIXED)
            row.update({f'V{j + 1}': V[j] for j in range(33)})
            rows.append(row)
    df = pd.DataFrame(rows)
    order = {'Optimal': 0, 'Normal config, best Q': 1, 'Do nothing': 2}
    df = df.sort_values(['scenario', 'hour'], key=lambda s: s.map(order) if s.name == 'scenario' else s)
    df.to_csv(os.path.join(OUT, 'Part4_Cases.csv'), index=False, float_format='%.12g')
    for name, g in df.groupby('scenario', sort=False):
        V = g[[f'V{j}' for j in range(1, 34)]].values
        print(f'{name:<22s} metric {np.sqrt(np.mean((V - 1) ** 2)):.7f}   V {V.min():.4f} .. {V.max():.4f}')
    sched.to_csv(os.path.join(OUT, 'Part4_Schedule.csv'), index=False, float_format='%.10g')


if __name__ == '__main__':
    main()
