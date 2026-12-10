"""Part 2: voltage regulation at 20:00. Two methods, compared.

Method A (exact enumeration): all 33 x 33 = 1,089 tap pairs. For each pair the two wind
Q values are optimised on the exact DistFlow model (coarse 50-kvar grid for a start point,
then L-BFGS-B within the +/-400 kvar box). Voltage limits are enforced afterwards; any pair
whose optimum violates them but would beat the best feasible pair is re-solved with the
limits as SLSQP constraints.

Method B (LinDistFlow QP): convex QP in [Q_wind1, Q_wind2, tau1, tau2], tau = 1/Tap^2 - 1
continuous; taps rounded to the nearest step afterwards. Variants:
  B1  QP solution with taps rounded, Q as solved
  B2  taps rounded, then the QP re-solved for the two Qs with the taps fixed
  B3  LinDistFlow MIQP solved exactly by enumerating the 1,089 tap pairs (QP in Q per pair)

Every candidate is then re-evaluated on the exact model here and on SolveDistFlow.m by
Part2_Validate.m (MATLAB), which produces the reported numbers.
Writes to Deliverable Outputs\\Part 2: Part2_TapPairs_Exact.csv, Part2_Solutions.csv,
Part2_PF_check_points.csv, Part2_search_log.txt.
"""
import os
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from part2_common import (load_case, pf_exact, pf_exact_scalar, sq_dev, metric, feasible,
                          LinDist, tap_to_tau, tau_to_tap, nearest_step, TAPS, STEPS, OUT,
                          VMIN, VMAX, NB)

HOUR = 20
QW = 400.0
SCALE = 1e4                                     # objective scaling for the optimisers

log_lines = []


def say(s=''):
    print(s)
    log_lines.append(s)


def summary(V):
    V = np.asarray(V)
    return dict(metric=float(metric(V)), Vmin=float(V.min()), bus_min=int(V.argmin()) + 1,
                Vmax=float(V.max()), bus_max=int(V.argmax()) + 1, feasible=bool(feasible(V)))


# ======================================================================= Method A
def optimise_Q_exact(c, t1, t2, x0, constrained=False):
    f = lambda q: SCALE * sq_dev(pf_exact_scalar(c, q[0], q[1], t1, t2))
    bounds = [(-QW, QW)] * 2
    if not constrained:
        res = minimize(f, x0, method='L-BFGS-B', bounds=bounds,
                       options=dict(ftol=1e-15, gtol=1e-10, maxiter=500, eps=1e-4))
    else:
        cons = [dict(type='ineq', fun=lambda q: pf_exact_scalar(c, q[0], q[1], t1, t2)[1:] - VMIN),
                dict(type='ineq', fun=lambda q: VMAX - pf_exact_scalar(c, q[0], q[1], t1, t2)[1:])]
        res = minimize(f, x0, method='SLSQP', bounds=bounds, constraints=cons,
                       options=dict(ftol=1e-14, maxiter=500))
    q = np.clip(res.x, -QW, QW)
    return q, pf_exact_scalar(c, q[0], q[1], t1, t2)


def enumerate_exact(c):
    grid = np.linspace(-QW, QW, 17)                     # 50-kvar coarse grid
    G1, G2 = [a.ravel() for a in np.meshgrid(grid, grid, indexing='ij')]
    rows = []
    t0 = time.time()
    for i, n1 in enumerate(STEPS):
        for n2 in STEPS:
            t1, t2 = TAPS[n1 + 16], TAPS[n2 + 16]
            Vg = pf_exact(c, G1, G2, t1, t2)
            j = int(np.argmin(sq_dev(Vg)))
            q, V = optimise_Q_exact(c, t1, t2, [G1[j], G2[j]])
            rows.append(dict(n1=n1, n2=n2, Tap1=t1, Tap2=t2, Q_wind1=q[0], Q_wind2=q[1],
                             constrained=False, **summary(V)))
        say(f'  tap1 n={n1:+d} done ({time.time() - t0:.0f} s)')
    df = pd.DataFrame(rows)

    # Pairs whose unconstrained optimum is infeasible but better than the best feasible one
    best_feas = df.loc[df.feasible, 'metric'].min()
    redo = df.index[(~df.feasible) & (df.metric < best_feas)]
    say(f'  {int(df.feasible.sum())} of 1089 pairs feasible at their Q optimum; '
        f'{len(redo)} infeasible pairs beat the best feasible one and are re-solved with limits')
    for idx in redo:
        r = df.loc[idx]
        q, V = optimise_Q_exact(c, r.Tap1, r.Tap2, [r.Q_wind1, r.Q_wind2], constrained=True)
        s = summary(V)
        if s['feasible']:
            df.loc[idx, ['Q_wind1', 'Q_wind2', 'constrained'] + list(s)] = [q[0], q[1], True] + list(s.values())
        else:
            df.loc[idx, 'feasible'] = False
    return df


def fine_check(c, df, top=5, step=5.0):
    """Guard against local optima: brute-force a 5-kvar grid for the best pairs."""
    grid = np.arange(-QW, QW + 1e-9, step)
    G1, G2 = [a.ravel() for a in np.meshgrid(grid, grid, indexing='ij')]
    for _, r in df[df.feasible].nsmallest(top, 'metric').iterrows():
        V = pf_exact(c, G1, G2, r.Tap1, r.Tap2)
        m = metric(V); m[~feasible(V)] = np.inf
        j = int(np.argmin(m))
        say(f'  n=({r.n1:+d},{r.n2:+d}): optimiser {r.metric:.7f} at Q=({r.Q_wind1:.1f},{r.Q_wind2:.1f}); '
            f'best of {len(G1)} grid points {m[j]:.7f} at ({G1[j]:.0f},{G2[j]:.0f})'
            + ('' if r.metric <= m[j] + 1e-9 else '  <-- GRID BETTER'))


# ======================================================================= Method B
def lin_objective(L, y, tau_fixed=None):
    """Return f(y), grad(y) of the LinDistFlow objective (1/33) sum ((v-1)/2)^2 (bus 1 adds 0).
    y = [Q1, Q2, tau1, tau2], or [Q1, Q2] if tau_fixed is given."""
    if tau_fixed is None:
        A = np.hstack([L.Gu[:, :2], L.Gt]); b = L.v0
    else:
        A = L.Gu[:, :2]; b = L.v0 + L.Gt @ tau_fixed
    e = (b + A @ y - 1) / 2
    return SCALE * np.sum(e ** 2) / NB, SCALE * (A.T @ e) / NB, A, b


def solve_lin_qp(L, tau_fixed=None):
    n = 4 if tau_fixed is None else 2
    _, _, A, b = lin_objective(L, np.zeros(n), tau_fixed)
    bounds = [(-QW, QW)] * 2
    if tau_fixed is None:
        bounds += [(float(tap_to_tau(1.1)), float(tap_to_tau(0.9)))] * 2
    cons = [dict(type='ineq', fun=lambda y: b + A @ y - VMIN ** 2, jac=lambda y: A),
            dict(type='ineq', fun=lambda y: VMAX ** 2 - b - A @ y, jac=lambda y: -A)]
    best = None
    for x0 in (np.zeros(n), np.r_[np.full(2, 200.0), np.zeros(n - 2)], np.r_[np.full(2, -200.0), np.zeros(n - 2)]):
        res = minimize(lambda y: lin_objective(L, y, tau_fixed)[:2], x0, jac=True, method='SLSQP',
                       bounds=bounds, constraints=cons, options=dict(ftol=1e-16, maxiter=1000))
        if res.success and (best is None or res.fun < best.fun - 1e-12):
            best = res
    if best is None:
        return None, np.inf
    return best.x, best.fun / SCALE        # objective = LinDistFlow estimate of mean (V-1)^2


def main():
    c = load_case(HOUR)
    L = LinDist(c)
    say(f'Part 2, hour {HOUR}: load factor {c["lf"]:.8f}; wind P = {c["Pgen"]["Wind1"]:.3f} kW each; PV P = 0')
    sols = []

    def add(method, q1, q2, t1, t2, predicted=np.nan, note=''):
        V = pf_exact_scalar(c, q1, q2, t1, t2)
        s = summary(V)
        sols.append(dict(method=method, Q_wind1=q1, Q_wind2=q2, Q_PV1=0.0, Q_PV2=0.0, Tap1=t1, Tap2=t2,
                         n1=round((t1 - 1) / 0.00625, 4), n2=round((t2 - 1) / 0.00625, 4),
                         model_metric=predicted, **{'py_' + k: v for k, v in s.items()}, note=note))
        say(f'  {method:<34s} Q=({q1:8.2f},{q2:8.2f}) kvar  Tap=({t1:.5f},{t2:.5f})  exact metric '
            f'{s["metric"]:.6f}  V {s["Vmin"]:.4f} (bus {s["bus_min"]}) to {s["Vmax"]:.4f} (bus {s["bus_max"]})'
            f'  {"ok" if s["feasible"] else "VIOLATES LIMITS"}')
        return s

    say('\nReference')
    add('Do nothing (Q=0, Tap=1)', 0.0, 0.0, 1.0, 1.0)

    # ---------------- Method A
    say('\nMethod A: exact enumeration of 1,089 tap pairs')
    t0 = time.time()
    df = enumerate_exact(c)
    say(f'  enumeration time {time.time() - t0:.0f} s')
    df.sort_values(['n1', 'n2']).to_csv(os.path.join(OUT, 'Part2_TapPairs_Exact.csv'), index=False, float_format='%.8g')
    top = df[df.feasible].nsmallest(10, 'metric')
    say('  best 10 feasible tap pairs:')
    for _, r in top.iterrows():
        say(f'    n=({r.n1:+3d},{r.n2:+3d})  Tap=({r.Tap1:.5f},{r.Tap2:.5f})  Q=({r.Q_wind1:8.2f},{r.Q_wind2:8.2f})  '
            f'metric {r.metric:.7f}  Vmin {r.Vmin:.4f}  Vmax {r.Vmax:.4f}' + ('  [limits active]' if r.constrained else ''))
    say('  local-optimum check (5-kvar brute-force grid, top 5 pairs):')
    fine_check(c, df)
    bA = top.iloc[0]

    # ---------------- Method B
    say('\nMethod B: LinDistFlow QP')
    y, fq = solve_lin_qp(L)
    tc = tau_to_tap(y[2:])
    say(f'  B0 continuous QP: Q=({y[0]:.2f},{y[1]:.2f}) kvar, tau=({y[2]:.5f},{y[3]:.5f}) -> '
        f'Tap=({tc[0]:.5f},{tc[1]:.5f}) = steps ({(tc[0]-1)/0.00625:+.2f},{(tc[1]-1)/0.00625:+.2f}); '
        f'LinDistFlow metric {np.sqrt(fq):.6f}')
    nB = [nearest_step(t) for t in tc]
    tB = [TAPS[n + 16] for n in nB]
    yB2, fB2 = solve_lin_qp(L, tau_fixed=tap_to_tau(tB))
    lin_rows = []
    for n1 in STEPS:
        for n2 in STEPS:
            yy, ff = solve_lin_qp(L, tau_fixed=tap_to_tau([TAPS[n1 + 16], TAPS[n2 + 16]]))
            if yy is not None:
                lin_rows.append((ff, n1, n2, yy[0], yy[1]))
    lin_rows.sort()
    ff, m1, m2, q1, q2 = lin_rows[0]
    say(f'  B3 MIQP (LinDistFlow, all 1,089 pairs): {len(lin_rows)} pairs feasible in the linear model; '
        f'best n=({m1:+d},{m2:+d}), LinDistFlow metric {np.sqrt(ff):.6f}')
    say('  LinDistFlow ranking, top 5: ' + '; '.join(f'({a:+d},{b:+d}) {np.sqrt(f):.6f}' for f, a, b, _, _ in lin_rows[:5]))

    say('\nAll candidates on the exact model (final numbers come from SolveDistFlow.m, see Part2_Validate.m)')
    add('B0 LinDistFlow QP, continuous taps', y[0], y[1], tc[0], tc[1], np.sqrt(fq), 'not allowed: taps not on a step')
    add('B1 LinDistFlow QP, taps rounded', y[0], y[1], tB[0], tB[1],
        float(metric(L.V([y[0], y[1], 0, 0], tap_to_tau(tB)))))
    add('B2 QP, rounded taps, Q re-solved', yB2[0], yB2[1], tB[0], tB[1], np.sqrt(fB2))
    add('B3 LinDistFlow MIQP (enumerated)', q1, q2, TAPS[m1 + 16], TAPS[m2 + 16], np.sqrt(ff))
    add('A  Exact enumeration (optimal)', bA.Q_wind1, bA.Q_wind2, bA.Tap1, bA.Tap2, bA.metric)

    pd.DataFrame(sols).to_csv(os.path.join(OUT, 'Part2_Solutions.csv'), index=False, float_format='%.10g')

    # Random operating points for checking this power flow against SolveDistFlow.m
    rng = np.random.default_rng(2026)
    n = 30
    pts = pd.DataFrame(dict(Q_wind1=rng.uniform(-400, 400, n), Q_wind2=rng.uniform(-400, 400, n),
                            Q_PV1=0.0, Q_PV2=0.0,
                            Tap1=TAPS[rng.integers(0, 33, n)], Tap2=TAPS[rng.integers(0, 33, n)]))
    S = pd.DataFrame(sols)
    pts = pd.concat([S[['Q_wind1', 'Q_wind2', 'Q_PV1', 'Q_PV2', 'Tap1', 'Tap2']], pts], ignore_index=True)
    V = np.array([pf_exact_scalar(c, *r[['Q_wind1', 'Q_wind2', 'Tap1', 'Tap2']], r.Q_PV1, r.Q_PV2) for _, r in pts.iterrows()])
    for j in range(NB):
        pts[f'V{j + 1}'] = V[:, j]
    pts.to_csv(os.path.join(OUT, 'Part2_PF_check_points.csv'), index=False, float_format='%.12g')

    with open(os.path.join(OUT, 'Part2_search_log.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(log_lines) + '\n')


if __name__ == '__main__':
    main()
