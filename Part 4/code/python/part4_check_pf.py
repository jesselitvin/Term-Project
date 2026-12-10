"""Part 4, power-flow checks (run before any search; Problem Statement p. 10 / README).

1. Lists every valid configuration (3 of the 8 switches open, radial, connected) and writes
   work\\configs.csv (id, the 8 switch states, open lines, reversed regulators).
2. For every configuration, at several hours and random Q settings (and Q = 0), compares the
   tree DistFlow (Net.V, Net.V1) with an independent Newton-Raphson AC power flow on the
   admittance matrix (pf_newton). Also checks bus 1 = 1.0 pu and the power balance
   (power drawn at bus 1 = total net load + losses, losses >= 0, same in both methods).
3. In the normal configuration, compares with the Part 3 exact DistFlow (already shown to
   agree with SolveDistFlow.m to 5e-12 pu), if the Part 3 code is present.
4. Writes work\\pf_check_points.csv; Part4_CheckPF.m (MATLAB) then runs the unmodified
   SolveDistFlow.m on each point (tree re-labelled independently in MATLAB) and compares.
Log: Part4_pf_check_log.txt.   Usage: python part4_check_pf.py
"""
import os
import sys
import numpy as np
import pandas as pd

from part4_common import (enumerate_configs, build_topology, open_names, load_hour, Net, pf_newton,
                          nvars, q_bounds, NORMAL, SWITCH_NAMES, OUT, WORK, TAP_FIXED, NB)

HOURS = (1, 6, 12, 17, 20, 24)
N_RANDOM = 4


def main():
    os.makedirs(WORK, exist_ok=True)
    logp = os.path.join(OUT, 'Part4_pf_check_log.txt')
    fh = open(logp, 'w', encoding='utf-8')

    def say(s=''):
        print(s, flush=True)
        fh.write(s + '\n')

    configs = enumerate_configs()
    rows = []
    for i, c in enumerate(configs):
        T = build_topology(c)
        rows.append(dict(config=i, **{f'b_{n}': s for n, s in zip(SWITCH_NAMES, c)},
                         open=open_names(c), reversed_regulators=' '.join(f'#{r}' for r in sorted(T['reversed'])),
                         n_lines_CA_form=T['N']))
    cfg = pd.DataFrame(rows)
    cfg.to_csv(os.path.join(WORK, 'configs.csv'), index=False)
    say(f'{len(configs)} valid configurations of the 56 ways to open 3 of the 8 switchable lines')
    say(f'normal configuration = config {configs.index(NORMAL)} (open: {open_names(NORMAL)})')
    say('configurations with regulator #2 fed from its load side (bus 11): '
        + ', '.join(f'{r.config} (open {r.open})' for r in cfg.itertuples() if r.reversed_regulators))
    say()

    rng = np.random.default_rng(1)
    pts, worst_tree, worst_scalar, worst_dP, worst_dQ = [], 0.0, 0.0, 0.0, 0.0
    for h in HOURS:
        case = load_hour(h)
        lo = np.array([b[0] for b in q_bounds(h)]); hi = np.array([b[1] for b in q_bounds(h)])
        Qs = [np.zeros(nvars(h))] + [rng.uniform(lo, hi) for _ in range(N_RANDOM)]
        for i, c in enumerate(configs):
            net = Net(case, build_topology(c))
            Vb, Psub, Qsub = net.V(np.array(Qs), flows=True)
            for j, Q in enumerate(Qs):
                v1 = net.V1(Q)
                vn, S1 = pf_newton(case, c, Q)
                worst_tree = max(worst_tree, np.abs(Vb[j] - vn).max())
                worst_scalar = max(worst_scalar, np.abs(v1 - Vb[j]).max())
                assert abs(Vb[j, 0] - 1) < 1e-14 and abs(vn[0] - 1) < 1e-14
                load_P = case['p0'].sum()
                loss = Psub[j] - load_P
                assert loss >= -1e-6, 'negative losses'
                worst_dP = max(worst_dP, abs(Psub[j] - S1.real * 1e6) / 1e3)      # kW
                worst_dQ = max(worst_dQ, abs(Qsub[j] - S1.imag * 1e6) / 1e3)
                q4 = np.zeros(4); q4[:len(Q)] = Q
                pts.append(dict(point=len(pts), config=i, hour=h, Q_wind1=q4[0], Q_wind2=q4[1],
                                Q_PV1=q4[2], Q_PV2=q4[3], Tap1=TAP_FIXED, Tap2=TAP_FIXED,
                                **{f'b_{n}': s for n, s in zip(SWITCH_NAMES, c)},
                                **{f'V{k + 1}': Vb[j, k] for k in range(NB)}))
    say(f'{len(pts)} operating points ({len(configs)} configurations x hours {", ".join(map(str, HOURS))} '
        f'x {N_RANDOM + 1} Q settings incl. Q = 0):')
    say(f'  tree DistFlow (vectorised) vs Newton-Raphson AC power flow: max |dV| = {worst_tree:.2e} pu')
    say(f'  tree DistFlow scalar vs vectorised version:                  max |dV| = {worst_scalar:.2e} pu')
    say(f'  power drawn at bus 1, DistFlow vs Newton-Raphson:            max |dP| = {worst_dP:.2e} kW, '
        f'max |dQ| = {worst_dQ:.2e} kvar')
    say('  bus 1 = 1.0 pu in both; losses (bus 1 power - total net load) >= 0 at every point')
    assert worst_tree < 1e-9 and worst_scalar < 1e-12

    # normal configuration vs the Part 3 model (any taps)
    p3dir = os.path.normpath(os.path.join(OUT, '..', 'Part 3', 'code', 'python'))
    if os.path.isdir(p3dir):
        sys.path.insert(0, p3dir)
        import part3_common as p3
        w = 0.0
        for h in HOURS:
            c3, c4 = p3.load_case(h), load_hour(h)
            for _ in range(5):
                Q = rng.uniform(-300, 300, 4); n1, n2 = rng.integers(-16, 17, 2)
                t1, t2 = p3.TAPS[n1 + 16], p3.TAPS[n2 + 16]
                a = p3.pf_exact_scalar(c3, Q[0], Q[1], t1, t2, Q[2], Q[3])
                b = Net(c4, build_topology(NORMAL), t1, t2).V1(Q)
                w = max(w, np.abs(a - b).max())
        say(f'  normal configuration vs Part 3 exact DistFlow (random taps and Q, 30 points): max |dV| = {w:.2e} pu')
    pd.DataFrame(pts).to_csv(os.path.join(WORK, 'pf_check_points.csv'), index=False, float_format='%.15g')
    say(f'\nwrote work\\configs.csv and work\\pf_check_points.csv; next: matlab -batch Part4_CheckPF (in CA_MATLAB_code)')
    fh.close()


if __name__ == '__main__':
    main()
