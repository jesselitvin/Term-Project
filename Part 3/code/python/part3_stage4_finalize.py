"""Part 3, Stage 4 (Python side): write the cases for MATLAB validation.

Part3_Cases.csv, one row per (case, hour), with the decisions and this model's voltages:
  Optimal        : the Stage 2 schedule (after any Stage 3 improvements)
  Do nothing     : all Q = 0, both taps 1.0 (reference)
  Example pf 0.9 : every DER injects Q = P tan(acos 0.9), taps neutral; the setting of the
                   Problem Statement's example graphs (limits not enforced), used as a set-up check
Then run Part2-style validation: matlab -batch Part3_Validate (in CA_MATLAB_code), then part3_figures.py.
"""
import os
import numpy as np
import pandas as pd

from part3_common import load_case, pf_exact_scalar, metric, OUT, WORK

TAN = np.tan(np.arccos(0.9))


def main():
    sched = pd.read_csv(os.path.join(WORK, 'stage2_schedule.csv'))
    rows = []
    for t in range(1, 25):
        c = load_case(t)
        r = sched[sched.hour == t].iloc[0]
        P = c['Pgen']
        cases = {
            'Optimal': (r.Q_wind1, r.Q_wind2, r.Q_PV1, r.Q_PV2, r.Tap1, r.Tap2),
            'Do nothing': (0.0, 0.0, 0.0, 0.0, 1.0, 1.0),
            'Example pf 0.9': (TAN * P['Wind1'], TAN * P['Wind2'], TAN * P['PV1'], TAN * P['PV2'], 1.0, 1.0),
        }
        for name, (q1, q2, q3, q4, t1, t2) in cases.items():
            V = pf_exact_scalar(c, q1, q2, t1, t2, q3, q4)
            row = dict(scenario=name, hour=t, Q_wind1=q1, Q_wind2=q2, Q_PV1=q3, Q_PV2=q4, Tap1=t1, Tap2=t2)
            row.update({f'V{j + 1}': V[j] for j in range(33)})
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'Part3_Cases.csv'), index=False, float_format='%.12g')
    for name, g in df.groupby('scenario', sort=False):
        V = g[[f'V{j}' for j in range(1, 34)]].values
        print(f'{name:<16s} metric {np.sqrt(np.mean((V - 1) ** 2)):.7f}   V {V.min():.4f} .. {V.max():.4f}')
    sched.to_csv(os.path.join(OUT, 'Part3_Schedule.csv'), index=False, float_format='%.10g')


if __name__ == '__main__':
    main()
