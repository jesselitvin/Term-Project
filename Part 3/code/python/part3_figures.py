"""Part 3 figures, from the SolveDistFlow.m voltages (Part3_CA_Voltages.csv).
  Part3_Fig_V1_Bus01-06.png ... Part3_Fig_V6_Bus26-33.png   six voltage graphs (required)
  Part3_Fig_ReactivePower.png                                4 DER Q curves (required)
  Part3_Fig_TapRatios.png                                    2 tap-ratio curves (required)
  Part3_Fig_HourlyRMS.png                                    hourly RMS deviation vs references
  Part3_Fig_Example_pf09_V*.png                              set-up check vs the Problem Statement's example graphs
Usage: python part3_figures.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from part3_common import OUT, VMIN, VMAX, WORK

INK, INK2, GRID, SURF = '#191919', '#666666', '#e7e7e7', '#ffffff'
CAT = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
GRAY = '#9c9c9c'
GROUPS = [(1, 6), (7, 12), (13, 18), (19, 22), (23, 25), (26, 33)]
HOURS = np.arange(1, 25)

plt.rcParams.update({
    'font.size': 15, 'axes.titlesize': 17, 'axes.labelsize': 16, 'xtick.labelsize': 13,
    'ytick.labelsize': 13, 'legend.fontsize': 12, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK, 'axes.spines.top': False,
    'axes.spines.right': False, 'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.dpi': 200,
})


def finish(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print('wrote', name)


def hour_axis(ax):
    ax.set_xlim(0.5, 24.5)
    ax.set_xticks([1, 4, 8, 12, 16, 20, 24])
    ax.set_xlabel('Hour')
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def voltage_graphs(V, prefix, title_note=''):
    for g, (a, b) in enumerate(GROUPS, 1):
        fig, ax = plt.subplots(figsize=(9, 7.5))
        for k, bus in enumerate(range(a, b + 1)):
            ax.plot(HOURS, V[:, bus - 1], '-o', color=CAT[k], lw=2, ms=4, label=f'Bus {bus}')
        for v in (VMIN, VMAX):
            ax.axhline(v, color='#ec4647', lw=1.5, ls='--', zorder=1)
        ax.axhline(1.0, color=INK2, lw=1.0, zorder=1)
        # 0.94-1.06 by default; widen in 0.02 steps if a curve goes outside it
        Vg = V[:, a - 1:b]
        ax.set_ylim(min(0.94, np.floor(Vg.min() / 0.02) * 0.02), max(1.06, np.ceil(Vg.max() / 0.02) * 0.02))
        ax.set_ylabel('Voltage (pu)')
        ax.set_title(f'Graph {g}: voltages of buses {a}-{b}{title_note}')
        hour_axis(ax)
        ax.legend(loc='upper center', ncol=4 if b - a + 1 > 4 else b - a + 1, frameon=False,
                  bbox_to_anchor=(0.5, -0.13))
        finish(fig, f'{prefix}{g}_Bus{a:02d}-{b:02d}.png')


def main():
    VT = pd.read_csv(os.path.join(OUT, 'Part3_CA_Voltages.csv'))
    res = pd.read_csv(os.path.join(OUT, 'Part3_CA_Results.csv'))
    sch = pd.read_csv(os.path.join(OUT, 'Part3_Schedule.csv'))
    Vc = [f'V{j}' for j in range(1, 34)]
    V = {c: g.sort_values('hour')[Vc].values for c, g in VT.groupby('scenario')}
    m = res.set_index('scenario')['metric']

    voltage_graphs(V['Optimal'], 'Part3_Fig_V')
    voltage_graphs(V['Example pf 0.9'], 'Part3_Fig_Example_pf09_V', ' (pf 0.9, taps neutral)')

    # Reactive power
    fig, ax = plt.subplots(figsize=(10, 7.5))
    for k, (col, lab) in enumerate([('Q_wind1', 'Wind #1 (bus 25)'), ('Q_wind2', 'Wind #2 (bus 18)'),
                                    ('Q_PV1', 'PV #1 (bus 33)'), ('Q_PV2', 'PV #2 (bus 22)')]):
        ax.plot(HOURS, sch[col], '-o', color=CAT[k], lw=2, ms=5, label=lab)
    for v, txt in ((400, 'wind limit'), (300, 'PV limit')):
        for s in (1, -1):
            ax.axhline(s * v, color=INK2, lw=1, ls=':')
        ax.text(24.4, v + 8, txt, ha='right', va='bottom', color=INK2, fontsize=11)
    ax.axvspan(0.5, 4.5, color='#f3f3f3', zorder=0); ax.axvspan(19.5, 24.5, color='#f3f3f3', zorder=0)
    ax.text(2.5, -455, 'PV off', ha='center', color=INK2, fontsize=11)
    ax.text(22, -455, 'PV off', ha='center', color=INK2, fontsize=11)
    ax.axhline(0, color=INK2, lw=1)
    ax.set_ylim(-480, 480)
    ax.set_ylabel('Reactive power (kvar, + = injection)')
    ax.set_title('DER reactive power over the day')
    hour_axis(ax)
    ax.legend(loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.13))
    finish(fig, 'Part3_Fig_ReactivePower.png')

    # Taps
    fig, ax = plt.subplots(figsize=(10, 7.5))
    for k, (col, ncol, lab) in enumerate([('Tap1', 'n1', 'Regulator #1 (line 5-6)'),
                                          ('Tap2', 'n2', 'Regulator #2 (line 10-11)')]):
        ax.step(HOURS, sch[col], where='mid', color=CAT[k], lw=2.5, label=lab)
        ax.plot(HOURS, sch[col], 'o', color=CAT[k], ms=6)
    ax.axhline(1.0, color=INK2, lw=1)
    lo = min(sch.Tap1.min(), sch.Tap2.min()) - 0.0125
    hi = max(sch.Tap1.max(), sch.Tap2.max()) + 0.0125
    ax.set_ylim(lo, hi)
    ticks = np.arange(np.ceil((lo - 1) / 0.00625), np.floor((hi - 1) / 0.00625) + 1) * 0.00625 + 1
    ax.set_yticks(ticks[::2] if len(ticks) > 14 else ticks)
    ax.set_yticklabels([f'{t:.5f} ({round((t - 1) / 0.00625):+d})' for t in ax.get_yticks()])
    ax.set_ylabel('Tap ratio Vs/Vr  (step n)')
    ax.set_title('Regulator tap ratios over the day')
    hour_axis(ax)
    ax.legend(loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.13))
    finish(fig, 'Part3_Fig_TapRatios.png')

    # Hourly RMS
    fig, ax = plt.subplots(figsize=(10, 7.5))
    for c, col, lab in [('Do nothing', GRAY, 'Do nothing (Q = 0, taps 1.0)'),
                        ('Optimal', CAT[0], 'Optimal schedule')]:
        r = np.sqrt(np.mean((V[c] - 1) ** 2, axis=1))
        ax.plot(HOURS, r, '-o', color=col, lw=2, ms=5, label=f'{lab}: day metric {m[c]:.5f}')
    lb = np.sqrt(pd.read_csv(os.path.join(WORK, 'stage2_schedule.csv')).hour_best_sqdev.values)
    ax.plot(HOURS, lb, '--', color=CAT[1], lw=1.8, label='Best for each hour alone (no tap rules)')
    ax.set_ylabel('RMS voltage deviation in the hour (pu)')
    ax.set_ylim(0, None)
    ax.set_title('Hourly voltage deviation')
    hour_axis(ax)
    ax.legend(loc='upper center', ncol=1, frameon=False, bbox_to_anchor=(0.5, -0.13))
    finish(fig, 'Part3_Fig_HourlyRMS.png')


if __name__ == '__main__':
    main()
