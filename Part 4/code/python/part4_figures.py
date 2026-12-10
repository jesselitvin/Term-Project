"""Part 4 figures, from the SolveDistFlow.m voltages (Part4_CA_Voltages.csv).
  Part4_Fig_V1_Bus01-06.png ... Part4_Fig_V6_Bus26-33.png   six voltage graphs (required)
  Part4_Fig_ReactivePower.png                                4 DER Q curves (required)
  Part4_Fig_Switch_<line>.png  (8 files)                     one switch-state graph per line (required)
  Part4_Fig_Switches.png                                     the 8 switch states on one page
  Part4_Fig_HourlyRMS.png                                    hourly RMS deviation vs references
Usage: python part4_figures.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from part4_common import OUT, WORK, VMIN, VMAX, SWITCH_NAMES, NORMAL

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


def voltage_graphs(V):
    for g, (a, b) in enumerate(GROUPS, 1):
        fig, ax = plt.subplots(figsize=(9, 7.5))
        for k, bus in enumerate(range(a, b + 1)):
            ax.plot(HOURS, V[:, bus - 1], '-o', color=CAT[k], lw=2, ms=4, label=f'Bus {bus}')
        for v in (VMIN, VMAX):
            ax.axhline(v, color='#ec4647', lw=1.5, ls='--', zorder=1)
        ax.axhline(1.0, color=INK2, lw=1.0, zorder=1)
        ax.set_ylim(0.94, 1.06)
        ax.set_ylabel('Voltage (pu)')
        ax.set_title(f'Graph {g}: voltages of buses {a}-{b}')
        hour_axis(ax)
        ax.legend(loc='upper center', ncol=4 if b - a + 1 > 4 else b - a + 1, frameon=False,
                  bbox_to_anchor=(0.5, -0.13))
        finish(fig, f'Part4_Fig_V{g}_Bus{a:02d}-{b:02d}.png')


def switch_axis(ax, s, normal_state):
    ax.set_ylim(-0.25, 1.25)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(['0 open', '1 closed'])
    ax.axhline(normal_state, color=GRAY, lw=1, ls=':', zorder=0)


def main():
    VT = pd.read_csv(os.path.join(OUT, 'Part4_CA_Voltages.csv'))
    res = pd.read_csv(os.path.join(OUT, 'Part4_CA_Results.csv'))
    sch = pd.read_csv(os.path.join(OUT, 'Part4_Schedule.csv'))
    Vc = [f'V{j}' for j in range(1, 34)]
    V = {c: g.sort_values('hour')[Vc].values for c, g in VT.groupby('scenario')}
    m = res.set_index('scenario')['metric']

    voltage_graphs(V['Optimal'])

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
    finish(fig, 'Part4_Fig_ReactivePower.png')

    # Switch states: one graph per line (required), and all 8 on one page
    for s, (name, nstate) in enumerate(zip(SWITCH_NAMES, NORMAL)):
        fig, ax = plt.subplots(figsize=(9, 4.5))
        y = sch[f'b_{name}'].values
        ax.step(HOURS, y, where='mid', color=CAT[0], lw=2.5)
        ax.plot(HOURS, y, 'o', color=CAT[0], ms=6)
        switch_axis(ax, s, nstate)
        ax.set_title(f'Line {name}: switch state (dotted = normal state, {"closed" if nstate else "open"})')
        hour_axis(ax)
        finish(fig, f'Part4_Fig_Switch_{name}.png')
    fig, axes = plt.subplots(8, 1, figsize=(10, 14), sharex=True)
    for s, (ax, name, nstate) in enumerate(zip(axes, SWITCH_NAMES, NORMAL)):
        y = sch[f'b_{name}'].values
        ax.step(HOURS, y, where='mid', color=CAT[0], lw=2.5)
        ax.plot(HOURS, y, 'o', color=CAT[0], ms=5)
        switch_axis(ax, s, nstate)
        ax.set_ylabel(name, rotation=0, ha='right', va='center')
        ax.set_xlim(0.5, 24.5)
        ax.yaxis.grid(True, color=GRID, lw=0.8)
    axes[-1].set_xticks([1, 4, 8, 12, 16, 20, 24])
    axes[-1].set_xlabel('Hour')
    axes[0].set_title('Switch states over the day (1 = closed; dotted = normal state)')
    finish(fig, 'Part4_Fig_Switches.png')

    # Hourly RMS
    fig, ax = plt.subplots(figsize=(10, 7.5))
    refs = [('Do nothing', GRAY, 'Do nothing (normal configuration, Q = 0)'),
            ('Normal config, best Q', CAT[2], 'Normal configuration, best Q (no switching)'),
            ('Optimal', CAT[0], 'Optimal schedule')]
    for c, col, lab in refs:
        if c in V:
            r = np.sqrt(np.mean((V[c] - 1) ** 2, axis=1))
            ax.plot(HOURS, r, '-o', color=col, lw=2, ms=5, label=f'{lab}: day metric {m[c]:.5f}')
    lb = np.sqrt(pd.read_csv(os.path.join(WORK, 'stage2_schedule.csv')).hour_best_sqdev.values)
    ax.plot(HOURS, lb, '--', color=CAT[1], lw=1.8, label='Best configuration for each hour alone (no switching limit)')
    ax.set_ylabel('RMS voltage deviation in the hour (pu)')
    ax.set_ylim(0, None)
    ax.set_title('Hourly voltage deviation')
    hour_axis(ax)
    ax.legend(loc='upper center', ncol=1, frameon=False, bbox_to_anchor=(0.5, -0.13))
    finish(fig, 'Part4_Fig_HourlyRMS.png')


if __name__ == '__main__':
    main()
