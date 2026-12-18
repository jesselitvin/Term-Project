"""Part 3 method figures: how the per-hour tap-pair tables and the DP path fit together.
  Part3_Fig_Method_Cube.png        3-D cube: tap step n1 x tap step n2 x hour, every feasible pair
                                   coloured by its hourly RMS (best Q), with the chosen DP path
  Part3_Fig_Method_HourlyMaps.png  the cube unrolled: 24 tap-pair maps (3-D version of the Part 2
                                   map), each with the chosen pair, the hour's own best pair and
                                   the +/-2-step window reachable from the previous hour
  Part3_Fig_Method_Projections.png two faces of the cube: hour x n1 and hour x n2 (best over the
                                   other tap), with the DP path and the per-hour best path
Reads the Stage 1 tables (with Stage 3 improvements) and work\\stage2_schedule.csv.
Usage: python part3_method_figures.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, LinearSegmentedColormap
from matplotlib.patches import Rectangle
from part3_common import OUT, WORK
from part3_stage2_schedule import load_tables

INK, INK2, GRID, SURF = '#191919', '#666666', '#e7e7e7', '#ffffff'
INFEAS = '#eeeeee'
PATH_C, BEST_C = '#f47230', '#008a17'          # chosen path (orange), per-hour best (green)
CMAP = LinearSegmentedColormap.from_list('blues_r', ['#0d3b7a', '#1f6fd1', '#7db4f0', '#d6e8fb'])

plt.rcParams.update({
    'font.size': 15, 'axes.titlesize': 17, 'axes.labelsize': 16, 'xtick.labelsize': 13,
    'ytick.labelsize': 13, 'legend.fontsize': 12, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK, 'axes.spines.top': False,
    'axes.spines.right': False, 'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.dpi': 200,
})

cost, _ = load_tables(verbose=False)                 # mean (V-1)^2 per [hour, n1+16, n2+16]
rms = np.sqrt(cost)                                  # hourly RMS deviation, inf = infeasible
sched = pd.read_csv(os.path.join(WORK, 'stage2_schedule.csv'))
path = sched[['n1', 'n2']].to_numpy()               # rows = hours 1..24
HOURS = np.arange(1, 25)
STEPS = np.arange(-16, 17)
best_idx = [np.unravel_index(np.argmin(cost[t]), (33, 33)) for t in range(24)]
best = np.array([(i - 16, j - 16) for i, j in best_idx])

feas = np.isfinite(rms)
any_feas = feas.any(axis=0)
n1_lo, n1_hi = STEPS[any_feas.any(axis=1)][[0, -1]]
n2_lo, n2_hi = STEPS[any_feas.any(axis=0)][[0, -1]]
fin = rms[feas]
norm = Normalize(vmin=fin.min(), vmax=np.percentile(fin, 60))
day_metric = np.sqrt(np.mean([cost[t, a + 16, b + 16] for t, (a, b) in enumerate(path)]))


def finish(fig, name, tight=True):
    if tight:
        fig.tight_layout()
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print('wrote', name)


# ---------------------------------------------------------------- 1. the cube
def cube():
    fig = plt.figure(figsize=(11, 10))
    ax = fig.add_subplot(projection='3d', computed_zorder=False)
    T, I, J = np.nonzero(feas & (rms <= norm.vmax))        # the low-RMS core only
    v = rms[T, I, J]
    # draw the worst cells first so the low-RMS core sits on top
    o = np.argsort(-v)
    ax.scatter(I[o] - 16, J[o] - 16, T[o] + 1, c=v[o], cmap=CMAP, norm=norm, s=16, marker='s',
               alpha=0.3, linewidths=0, depthshade=False)
    ax.plot(best[:, 0], best[:, 1], HOURS, color=BEST_C, lw=1.8, ls='--', marker='o', ms=4, zorder=10,
            label='Best pair of each hour alone (ignores tap rules)')
    ax.plot(path[:, 0], path[:, 1], HOURS, color=PATH_C, lw=3.5, marker='o', ms=7,
            markeredgecolor='white', zorder=11, label='Chosen schedule (cyclic DP, ±2 steps/h)')
    # close the cycle visually: hour 24 -> hour 1 drawn on the floor
    ax.plot(path[[0, 0], 0], path[[0, 0], 1], [1, 24], color=PATH_C, lw=1, ls=':')
    for t in (1, 12, 20, 24):
        a, b = path[t - 1]
        dx = 3.0 if t == 1 else 0.8
        ax.text(a + dx, b + 0.8, t, f'h{t} ({a:+d},{b:+d})', fontsize=11, color=INK)
    ax.set_xlim(n1_lo - 0.5, n1_hi + 0.5)
    ax.set_ylim(n2_lo - 0.5, n2_hi + 0.5)
    ax.set_zlim(0.5, 24.5)
    ax.set_zticks([1, 4, 8, 12, 16, 20, 24])
    ax.set_xlabel('Regulator #1 tap step n1', labelpad=12)
    ax.set_ylabel('Regulator #2 tap step n2', labelpad=12)
    ax.set_zlabel('Hour', labelpad=8)
    ax.view_init(elev=18, azim=-58)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_facecolor('#fafafa')
        a.pane.set_edgecolor(GRID)
    ax.set_title(f'Tap pair x hour: best-Q RMS of the better 60% of feasible pairs,\nand the chosen schedule (day metric {day_metric:.7f})', pad=0)
    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=norm)
    cb = fig.colorbar(sm, ax=ax, shrink=0.5, pad=0.13, extend='max')
    cb.set_label('Hourly RMS deviation (pu), best Q for each pair')
    ax.legend(loc='upper left', frameon=True, bbox_to_anchor=(0.0, 0.95))
    fig.savefig(os.path.join(OUT, 'Part3_Fig_Method_Cube.png'), bbox_inches='tight', pad_inches=0.3)
    plt.close(fig)
    print('wrote Part3_Fig_Method_Cube.png')


# ---------------------------------------------------------------- 2. unrolled cube
def hourly_maps():
    """6 rows x 4 columns, drawn at its printed size (6.5 in wide) so font sizes are the sizes on the page."""
    fig, axes = plt.subplots(6, 4, figsize=(6.5, 8.7), sharex=True, sharey=True)
    ext = (-16.5, 16.5, -16.5, 16.5)
    for t, ax in enumerate(axes.ravel()):
        img = np.ma.masked_invalid(np.where(feas[t], rms[t], np.nan)).T
        ax.set_facecolor(INFEAS)
        im = ax.imshow(img, origin='lower', extent=ext, cmap=CMAP, norm=norm,
                       interpolation='nearest', aspect='auto')
        if t > 0:                                       # hour 1 has no predecessor (its pair = hour 24's)
            pa, pb = path[t - 1]
            ax.add_patch(Rectangle((pa - 2.5, pb - 2.5), 5, 5, fill=False, ec=INK, lw=1, ls='--'))
        ax.plot(*best[t], 'o', ms=7, mfc='none', mec=BEST_C, mew=1.6)
        ax.plot(*path[t], 'X', ms=7, color=PATH_C, mec='white', mew=0.7)
        ax.set_xlim(n1_lo - 1.5, n1_hi + 1.5)
        ax.set_ylim(n2_lo - 1.5, n2_hi + 1.5)
        ax.set_xticks([-10, 0, 10]); ax.set_yticks([-10, 0, 10])
        ax.tick_params(labelsize=10, length=3)
        gap = rms[t, path[t][0] + 16, path[t][1] + 16] / rms[t].min() - 1
        ax.text(0.04, 0.05, 'best' if gap < 1e-9 else f'+{100 * gap:.0f}%', transform=ax.transAxes,
                fontsize=10, fontweight='normal' if gap < 1e-9 else 'bold')
        ax.set_title(f'h{t + 1}: ({path[t][0]:+d}, {path[t][1]:+d})', fontsize=10.5, pad=3)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(True)
    h = [plt.Line2D([], [], ls='none', marker='X', ms=8, color=PATH_C, mec='white',
                    label='Chosen pair (DP path)'),
         plt.Line2D([], [], ls='none', marker='o', ms=7, mfc='none', mec=BEST_C, mew=1.6,
                    label="Hour's own best pair"),
         Rectangle((0, 0), 1, 1, fill=False, ec=INK, ls='--', label='Reachable (±2 steps)'),
         Rectangle((0, 0), 1, 1, fc=INFEAS, ec=INK2, lw=0.5, label='No Q keeps 0.95-1.05 pu')]
    fig.subplots_adjust(left=0.105, right=0.985, top=0.975, bottom=0.205, hspace=0.3, wspace=0.08)
    fig.text(0.545, 0.157, 'Regulator #1 tap step $n_1$', ha='center', fontsize=11)
    fig.text(0.012, 0.59, 'Regulator #2 tap step $n_2$', va='center', rotation=90, fontsize=11)
    fig.legend(handles=h, loc='lower center', ncol=2, frameon=False, fontsize=10,
               bbox_to_anchor=(0.545, 0.096), borderaxespad=0, labelspacing=0.3)
    cax = fig.add_axes((0.2, 0.068, 0.69, 0.016))
    cb = fig.colorbar(im, cax=cax, extend='max', orientation='horizontal')
    cb.ax.tick_params(labelsize=10)
    cb.set_label('Hourly RMS deviation (pu), best Q for each pair', fontsize=10.5)
    fig.savefig(os.path.join(OUT, 'Part3_Fig_Method_HourlyMaps.png'), dpi=300)
    plt.close(fig)
    print('wrote Part3_Fig_Method_HourlyMaps.png')


# ---------------------------------------------------------------- 3. projections
def projections():
    fig, axes = plt.subplots(1, 2, figsize=(16, 7.5), sharey=False)
    for k, (ax, lab) in enumerate(zip(axes, ('Regulator #1 tap step n1', 'Regulator #2 tap step n2'))):
        face = rms.min(axis=2 - k)                                  # [hour, n_k]: best over the other tap
        ax.set_facecolor(INFEAS)
        im = ax.imshow(np.ma.masked_invalid(np.where(np.isfinite(face), face, np.nan)).T,
                       origin='lower', extent=(0.5, 24.5, -16.5, 16.5), cmap=CMAP, norm=norm,
                       interpolation='nearest', aspect='auto')
        ax.plot(HOURS, best[:, k], '--o', color=BEST_C, lw=1.8, ms=5, label="Each hour's own best")
        ax.plot(HOURS, path[:, k], '-o', color=PATH_C, lw=3, ms=7, mec='white',
                label='Chosen schedule (±2 steps/h, hour 24 = hour 1)')
        lo, hi = (n1_lo, n1_hi) if k == 0 else (n2_lo, n2_hi)
        ax.set_ylim(lo - 1.5, hi + 1.5)
        ax.set_xticks([1, 4, 8, 12, 16, 20, 24])
        ax.set_xlabel('Hour')
        ax.set_ylabel(lab)
        ax.set_title(f'Hour x n{k + 1} face of the cube (best over n{2 - k})')
        ax.legend(loc='lower left', frameon=True, fontsize=11)
    cb = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.02, extend='max')
    cb.set_label('Hourly RMS deviation (pu), best Q')
    fig.savefig(os.path.join(OUT, 'Part3_Fig_Method_Projections.png'), bbox_inches='tight')
    plt.close(fig)
    print('wrote Part3_Fig_Method_Projections.png')


if __name__ == '__main__':
    cube()
    hourly_maps()
    projections()
