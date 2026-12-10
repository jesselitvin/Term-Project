"""Part 3 method figure: how Stage 1 uses the coarse grid to start SLSQP (night hour, 2 wind Qs).

Three hour-21 tap pairs, one per case of the start-point rule in part3_stage1_tables.grid_starts:
  (-7,+2)  the schedule's pair: the grid's best point is feasible        -> 2 starts
  (-2,-6)  the grid's best point breaks a voltage limit                  -> 3 starts
  (-2,-7)  no grid point is feasible (least-violating point used)        -> 3 starts
Background: RMS of (V-1) on a 5-kvar grid of the exact power flow; hatched = breaks 0.95-1.05 pu.
Paths: every SLSQP iterate, run with exactly the Stage 1 setup (Evaluator, constraints, options).
Output: Deliverable Outputs\\Part 3\\Part3_Fig_Method_Stage1Search.png
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.optimize import minimize

from part3_common import load_case, pf_exact, sq_dev, feasible, TAPS, WORK, OUT, VMIN, VMAX
from part3_stage1_tables import Evaluator, grid_starts, bounds, MARGIN

HOUR = 21
CASES = [((-7, 2), 'Grid best point is feasible'),
         ((-2, -6), 'Grid best point breaks a limit'),
         ((-2, -7), 'No grid point is feasible')]
START_STYLE = {'best': ('#257de0', 'o', 'Start: grid best point'),
               'feas': ('#f47230', 's', 'Start: best feasible grid point'),
               'viol': ('#f47230', 'D', 'Start: least-violating grid point'),
               'zero': ('#00b894', '^', 'Start: Q = 0')}
plt.rcParams.update({'font.size': 15})


def worst_violation(V):
    """Largest amount (pu) by which any bus is outside 0.95-1.05; <= 0 means feasible."""
    return np.maximum(VMIN - V, V - VMAX).max(axis=1)


def shade_infeasible(ax, A, B, viol):
    top = max(float(viol.max()), 1e-9) * 2
    ax.contourf(A, B, viol, levels=[0, top], colors='none', hatches=['//'])
    ax.contourf(A, B, viol, levels=[0, top], colors=['#bbbbbb'], alpha=0.45)
    ax.contour(A, B, viol, levels=[0], colors='red', linestyles='--', linewidths=2)


def run_slsqp(ev, x0, hour):
    m = MARGIN
    cons = [dict(type='ineq', fun=lambda x: ev.V(x)[1:] - VMIN - m, jac=lambda x: ev.J(x)[1:]),
            dict(type='ineq', fun=lambda x: VMAX - m - ev.V(x)[1:], jac=lambda x: -ev.J(x)[1:])]
    path = [np.array(x0, float)]
    res = minimize(ev.f, np.array(x0, float), jac=ev.g, method='SLSQP', bounds=bounds(hour),
                   constraints=cons, options=dict(ftol=1e-13, maxiter=300),
                   callback=lambda xk: path.append(np.array(xk)))
    return np.array(path), res.x


def main():
    c = load_case(HOUR)
    starts = grid_starts(HOUR)
    table = np.load(os.path.join(WORK, 'stage1', f'hour_{HOUR:02d}.npz'))
    q = np.linspace(-400, 400, 161)
    Q1, Q2 = np.meshgrid(q, q, indexing='ij')
    g = np.linspace(-400, 400, 17)
    G1, G2 = np.meshgrid(g, g, indexing='ij')

    fig, axes = plt.subplots(1, 3, figsize=(22, 8.4), constrained_layout=True)
    for ax, ((n1, n2), title) in zip(axes, CASES):
        t1, t2 = TAPS[n1 + 16], TAPS[n2 + 16]
        V = pf_exact(c, Q1.ravel(), Q2.ravel(), t1, t2)
        rms = np.sqrt(sq_dev(V)).reshape(Q1.shape)
        bad = worst_violation(V).reshape(Q1.shape)          # > 0 where some bus is outside the limits
        Vg = pf_exact(c, G1.ravel(), G2.ravel(), t1, t2)
        gbad = ~feasible(Vg)

        # objective surface (single hue, darker = lower RMS) and labelled contours
        lv = np.quantile(rms, np.linspace(0, 1, 13))
        ax.contourf(Q1, Q2, rms, levels=lv, cmap='Purples_r', alpha=0.55)
        cs = ax.contour(Q1, Q2, rms, levels=lv[1:-1:2], colors='#5a4a8a', linewidths=1)
        ax.clabel(cs, fmt='%.4f', fontsize=11)
        # infeasible region, boundary = voltage limit
        shade_infeasible(ax, Q1, Q2, bad)
        # coarse 17x17 grid: filled = feasible, hollow = breaks a limit
        ax.scatter(G1.ravel()[~gbad], G2.ravel()[~gbad], s=14, c='#444444', zorder=3)
        ax.scatter(G1.ravel()[gbad], G2.ravel()[gbad], s=14, facecolors='none', edgecolors='#444444',
                   linewidths=0.8, zorder=3)

        # Stage 1 start rule, labelled by role
        pts, grid_feas, _ = starts[(n1, n2)]
        roles = ['best', 'zero'] + (['feas' if grid_feas else 'viol'] if len(pts) == 3 else [])
        ev = Evaluator(c, t1, t2, 2)
        finals, paths = [], []
        for p, role in zip(pts, roles):
            col, mk, _ = START_STYLE[role]
            path, x = run_slsqp(ev, p, HOUR)
            ax.plot(path[:, 0], path[:, 1], '-', color=col, lw=2.5, zorder=4)
            ax.plot(path[:, 0], path[:, 1], '.', color=col, ms=7, zorder=4)
            ax.scatter(*p, s=190, marker=mk, c=col, edgecolors='white', linewidths=2, zorder=5)
            Vx = ev.V(np.clip(x, -400, 400))
            finals.append((sq_dev(Vx) if feasible(Vx) else np.inf, x, len(path) - 1))
            paths.append((path, col, mk))
        f, x, _ = min(finals, key=lambda r: r[0])
        ax.scatter(*x, s=520, marker='*', facecolors='none', edgecolors='black', linewidths=2, zorder=6)

        if (n1, n2) == (-2, -7):                           # feasible region is ~14 x 2.5 kvar: zoom in
            ins = ax.inset_axes([0.09, 0.12, 0.5, 0.36])
            z1, z2 = np.meshgrid(np.linspace(380, 400, 401), np.linspace(37, 47, 401), indexing='ij')
            Vz = pf_exact(c, z1.ravel(), z2.ravel(), t1, t2)
            ins.contourf(z1, z2, np.sqrt(sq_dev(Vz)).reshape(z1.shape), levels=lv, cmap='Purples_r', alpha=0.55)
            shade_infeasible(ins, z1, z2, worst_violation(Vz).reshape(z1.shape))
            for path, col, mk in paths:
                ins.plot(path[:, 0], path[:, 1], '.-', color=col, lw=2, ms=6, zorder=4)
                ins.scatter(path[0, 0], path[0, 1], s=120, marker=mk, c=col, edgecolors='white',
                            linewidths=1.5, zorder=5)
            ins.scatter(*x, s=320, marker='*', facecolors='none', edgecolors='black', linewidths=2, zorder=6)
            ins.set_xlim(380, 400); ins.set_ylim(37, 47)
            ins.tick_params(labelsize=10); ins.set_facecolor('white')
            ins.set_xlabel('Zoom: the unhatched sliver is the only feasible region', fontsize=11)
            ax.indicate_inset_zoom(ins, edgecolor='#333333')

        j = np.where((table['n1'] == n1) & (table['n2'] == n2))[0][0]
        assert abs(f - table['sqdev'][j]) <= 1e-9 * max(1.0, table['sqdev'][j]), 'does not match Stage 1 table'
        ax.set_title(f'{title}\nTaps n = ({n1:+d}, {n2:+d}); optimum RMS {np.sqrt(f):.5f} at '
                     f'({x[0]:.0f}, {x[1]:.1f})', fontsize=15)
        ax.set_xlabel('Q wind #1, bus 25 (kvar)')
        ax.set_xlim(-415, 415); ax.set_ylim(-415, 415); ax.set_aspect('equal')
        ax.set_xticks(np.arange(-400, 401, 200)); ax.set_yticks(np.arange(-400, 401, 200))
        print(f'({n1:+d},{n2:+d}): starts {[tuple(map(float, p)) for p in pts]}; '
              f'iterations {[r[2] for r in finals]}; finals RMS {[np.sqrt(r[0]) for r in finals]}')
    axes[0].set_ylabel('Q wind #2, bus 18 (kvar)')

    handles = [Line2D([], [], ls='none', marker='o', color='#444444', ms=6, label='17 x 17 coarse grid point (feasible)'),
               Line2D([], [], ls='none', marker='o', mfc='none', mec='#444444', ms=6, label='Coarse grid point (breaks a limit)')]
    handles += [Line2D([], [], ls='-', lw=2.5, color=START_STYLE[r][0], marker=START_STYLE[r][1], ms=12,
                       mec='white', label=START_STYLE[r][2] + ', then SLSQP path') for r in ('best', 'feas', 'viol', 'zero')]
    handles += [Line2D([], [], ls='none', marker='*', mfc='none', mec='black', mew=2, ms=20, label='Kept answer (Stage 1 table)'),
                Patch(facecolor='#bbbbbb', hatch='//', edgecolor='red', ls='--', label='Some bus outside 0.95-1.05 pu')]
    fig.legend(handles=handles, loc='outside lower center', ncol=4, fontsize=13, frameon=False)
    out = os.path.join(OUT, 'Part3_Fig_Method_Stage1Search.png')
    fig.savefig(out, dpi=150)
    print('wrote', out)


if __name__ == '__main__':
    main()
