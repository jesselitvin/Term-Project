"""Part 2 figures. Voltages and metrics come from SolveDistFlow.m (Part2_CA_*.csv,
written by Part2_Validate.m); the tap-pair map uses the exact Python model, which
agrees with SolveDistFlow.m to ~1e-11 pu (see Part2_validation_log.txt)."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from part2_common import OUT, VMIN, VMAX

INK, INK2, GRID, SURF = '#191919', '#666666', '#e7e7e7', '#ffffff'
C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17']   # categorical slots 1-6
GRAY = '#9c9c9c'

plt.rcParams.update({
    'font.size': 15, 'axes.titlesize': 17, 'axes.labelsize': 16, 'xtick.labelsize': 13,
    'ytick.labelsize': 13, 'legend.fontsize': 13, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK, 'axes.spines.top': False,
    'axes.spines.right': False, 'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.dpi': 200,
})

BEST = 'A  Exact enumeration (optimal)'


def finish(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print('wrote', name)


def ygrid(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def limit_lines(ax, horizontal=True):
    for v in (VMIN, VMAX):
        ax.axhline(v, color='#ec4647', lw=1.5, ls='--', zorder=1)
    ax.axhline(1.0, color=INK2, lw=1.0, zorder=1)


def fig_voltages(V, res):
    fig, ax = plt.subplots(figsize=(10, 7))
    buses = np.arange(1, 34)
    ax.bar(buses, V - 0.9, bottom=0.9, width=0.75, color=C[0], zorder=2)
    limit_lines(ax)
    ax.set_ylim(0.9, 1.06)
    ax.set_xlim(0.3, 33.7)
    ax.set_xticks([1, 5, 10, 15, 18, 22, 25, 29, 33])
    ax.set_xlabel('Bus')
    ax.set_ylabel('Voltage (pu)')
    ax.set_title(f'Bus voltages at 20:00 (RMS deviation = {res.metric:.5f} pu)')
    for v in (VMIN, VMAX):
        ax.annotate(f'limit\n{v:.2f}', (1.0, v), xycoords=('axes fraction', 'data'), xytext=(6, 0),
                    textcoords='offset points', va='center', ha='left', color=INK2, fontsize=12, annotation_clip=False)
    ygrid(ax)
    finish(fig, 'Part2_Fig_Voltages.png')


def fig_q(res):
    fig, ax = plt.subplots(figsize=(8, 7))
    names = ['Wind #1\n(bus 25)', 'Wind #2\n(bus 18)', 'PV #1\n(bus 33)', 'PV #2\n(bus 22)']
    vals = [res.Q_wind1_kvar, res.Q_wind2_kvar, res.Q_PV1_kvar, res.Q_PV2_kvar]
    x = np.arange(4)
    ax.bar(x, vals, width=0.6, color=C[0], zorder=2)
    for xi, v, lim in zip(x, vals, (400, 400, 300, 300)):
        if abs(v) < 1e-9:
            ax.text(xi, 12, '0 (PV off)', ha='center', va='bottom', fontsize=14)
        else:
            ax.text(xi, v - np.sign(v) * 15, f'{v:+.1f}', ha='center', va='top' if v > 0 else 'bottom',
                    fontsize=14, color='#ffffff', fontweight='bold')
        ax.hlines([-lim, lim], xi - 0.38, xi + 0.38, color=INK2, lw=1.2, ls=':', zorder=3)
    ax.axhline(0, color=INK2, lw=1)
    ax.set_xticks(x, names)
    ax.set_ylim(-470, 470)
    ax.set_ylabel('Reactive power (kvar, + = injection)')
    ax.set_title('DER reactive power at 20:00')
    ax.text(3.45, -440, 'dotted lines: Q limits', ha='right', va='center', color=INK2, fontsize=12)
    ygrid(ax)
    finish(fig, 'Part2_Fig_ReactivePower.png')


def fig_taps(res):
    fig, ax = plt.subplots(figsize=(7, 7))
    vals = [res.Tap1, res.Tap2]
    ns = [res.n1, res.n2]
    x = np.arange(2)
    ax.bar(x, np.array(vals) - 0.9, bottom=0.9, width=0.5, color=C[0], zorder=2)
    for xi, v, n in zip(x, vals, ns):
        ax.text(xi, v + 0.003, f'{v:.5f}\n(n = {int(round(n)):+d})', ha='center', va='bottom', fontsize=14)
    ax.axhline(1.0, color=INK2, lw=1)
    ax.set_xticks(x, ['Regulator #1\n(line 5-6)', 'Regulator #2\n(line 10-11)'])
    ax.set_ylim(0.9, 1.1)
    ax.set_ylabel('Tap ratio  Vs / Vr')
    ax.set_title('Regulator tap ratios at 20:00')
    ygrid(ax)
    finish(fig, 'Part2_Fig_TapRatios.png')


def fig_heatmap(df, sol):
    n = np.arange(-16, 17)
    Mt = np.full((33, 33), np.nan)
    for _, r in df.iterrows():
        Mt[int(r.n2) + 16, int(r.n1) + 16] = r.metric if r.feasible else np.nan
    fig, ax = plt.subplots(figsize=(9, 10))
    ax.add_patch(plt.Rectangle((-16.5, -16.5), 33, 33, color='#efefef', zorder=0))
    cmap = LinearSegmentedColormap.from_list('blue', ['#0e3d7e', '#2370cd', '#6aabf1', '#cce3fd'])
    im = ax.imshow(Mt, origin='lower', extent=(-16.5, 16.5, -16.5, 16.5), cmap=cmap,
                   vmin=0.009, vmax=0.025, zorder=1, interpolation='nearest', aspect='auto')
    cb = fig.colorbar(im, ax=ax, shrink=0.85, extend='max')
    cb.set_label('RMS voltage deviation (pu), best Q for each pair')
    marks = [(BEST, 'o', C[1], 'Exact enumeration (A)'),
             ('B2 QP, rounded taps, Q re-solved', 's', C[3], 'LinDistFlow QP, rounded (B1/B2)'),
             ('B3 LinDistFlow MIQP (enumerated)', 'D', C[4], 'LinDistFlow MIQP (B3)')]
    for m, mk, col, lab in marks:
        r = sol[sol.method == m].iloc[0]
        ax.plot(r.n1, r.n2, mk, ms=13, mfc='none', mec=col, mew=3, label=lab, zorder=3)
    r = sol[sol.method.str.startswith('B0')].iloc[0]
    ax.plot(r.n1, r.n2, 'x', ms=12, color=C[5], mew=3, label='LinDistFlow QP, continuous (B0)', zorder=3)
    ax.set_xlabel('Regulator #1 tap step n1')
    ax.set_ylabel('Regulator #2 tap step n2')
    ax.set_xlim(-14.5, 0.5); ax.set_ylim(-14.5, 16.5)
    ax.set_xticks(range(-14, 1, 2)); ax.set_yticks(range(-14, 17, 2))
    ax.set_title('Tap-pair search: gray = outside 0.95-1.05 pu at best Q')
    ax.legend(loc='lower left', frameon=True, framealpha=0.95, fontsize=12)
    ax.text(0.3, 16.2, 'All pairs outside this\nwindow are also gray', fontsize=11, color=INK2, ha='right', va='top')
    finish(fig, 'Part2_Fig_TapPairMap.png')


def fig_profiles(VT):
    cols = [('Do nothing (Q=0, Tap=1)', GRAY, 'Do nothing'),
            ('B2 QP, rounded taps, Q re-solved', C[3], 'LinDistFlow QP, rounded (B2)'),
            ('B3 LinDistFlow MIQP (enumerated)', C[4], 'LinDistFlow MIQP (B3)'),
            (BEST, C[0], 'Exact enumeration (A)')]
    branches = [(1, 18, 'Main 1-18'), (19, 22, '19-22'), (23, 25, '23-25'), (26, 33, '26-33')]
    fig, ax = plt.subplots(figsize=(11, 7))
    for m, col, lab in cols:
        for i, (a, b, _) in enumerate(branches):
            bs = np.arange(a, b + 1)
            ax.plot(bs, VT.loc[bs - 1, m], '-o', color=col, lw=2, ms=6 if col != GRAY else 5,
                    label=lab if i == 0 else None, zorder=3 if col == C[0] else 2)
    limit_lines(ax)
    for a, b, name in branches:
        ax.text((a + b) / 2, 1.057, name, ha='center', color=INK2, fontsize=12)
        if a > 1:
            ax.axvline(a - 0.5, color=GRID, lw=1.5, zorder=0)
    ax.set_ylim(0.93, 1.065)
    ax.set_xlim(0.5, 33.5)
    ax.set_xticks([1, 5, 10, 15, 18, 22, 25, 29, 33])
    ax.set_xlabel('Bus (lines drawn within each branch only)')
    ax.set_ylabel('Voltage (pu)')
    ax.set_title('Voltage profiles at 20:00 by method')
    ax.legend(loc='lower left', ncol=2, frameon=False)
    ygrid(ax)
    finish(fig, 'Part2_Fig_MethodProfiles.png')


def fig_metric_bars(res):
    order = ['Do nothing (Q=0, Tap=1)', 'B1 LinDistFlow QP, taps rounded', 'B3 LinDistFlow MIQP (enumerated)',
             'B2 QP, rounded taps, Q re-solved', BEST]
    labels = ['Do nothing\n(violates 0.95)', 'B1 LinDistFlow QP,\ntaps rounded', 'B3 LinDistFlow\nMIQP',
              'B2 QP, rounded taps,\nQ re-solved', 'A Exact enumeration']
    vals = [res.set_index('method').loc[m, 'metric'] for m in order]
    cols = [GRAY, C[3], C[3], C[3], C[0]]
    fig, ax = plt.subplots(figsize=(10, 7))
    y = np.arange(len(order))
    ax.barh(y, vals, height=0.6, color=cols, zorder=2)
    for yi, v in zip(y, vals):
        ax.text(v + 0.0004, yi, f'{v:.5f}', va='center', fontsize=14)
    ax.set_yticks(y, labels)
    ax.set_xlim(0, 0.035)
    ax.set_xlabel('RMS voltage deviation (pu), from SolveDistFlow.m')
    ax.set_title('Performance metric by method (lower is better)')
    ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    finish(fig, 'Part2_Fig_MethodMetrics.png')


def main():
    res = pd.read_csv(os.path.join(OUT, 'Part2_CA_Results.csv'))
    VT = pd.read_csv(os.path.join(OUT, 'Part2_CA_Voltages.csv'))
    VT.columns = ['bus'] + list(res.method)
    sol = pd.read_csv(os.path.join(OUT, 'Part2_Solutions.csv'))
    df = pd.read_csv(os.path.join(OUT, 'Part2_TapPairs_Exact.csv'))
    best = res[res.method == BEST].iloc[0]
    fig_voltages(VT[BEST].values, best)
    fig_q(best)
    fig_taps(best)
    fig_heatmap(df, sol)
    fig_profiles(VT)
    fig_metric_bars(res)


if __name__ == '__main__':
    main()
