import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.lines import Line2D

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Liberation Serif', 'DejaVu Serif'],
                     'mathtext.fontset': 'stix', 'font.size': 8, 'axes.titlesize': 8,
                     'axes.labelsize': 8, 'legend.fontsize': 7.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'text.color': 'black', 'axes.labelcolor': 'black', 'axes.titlecolor': 'black',
                     'axes.edgecolor': 'black', 'xtick.color': 'black', 'ytick.color': 'black',
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#dddddd', 'grid.linewidth': 0.5, 'axes.axisbelow': True,
                     'legend.frameon': True, 'legend.edgecolor': 'black', 'legend.fancybox': False,
                     'legend.framealpha': 1.0, 'patch.linewidth': 0.6,
                     'figure.facecolor': 'white', 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02})
# fixed method identities (colors follow the original submission; markers are a second encoding)
M = {
    'Opt':    dict(color='#1f77b4', marker='*', ms=6.5, label='Optimal (BFS)'),
    'MaGC':   dict(color='#2ca02c', marker='o', ms=4, label='MaG-C'),
    'Greedy': dict(color='#ff7f0e', marker='D', ms=3.5, label='Greedy'),
    'LB':     dict(color='#d62728', marker='s', ms=3.5, label='Matching'),
}
TOP = {'scale_free': dict(color='#d62728', marker='s', ms=4, label='Scale-free'),
       'clustered': dict(color='#2ca02c', marker='^', ms=4.5, label='Clustered'),
       'small_world': dict(color='#ff7f0e', marker='D', ms=3.5, label='Small-world')}
VER = {'cert': dict(color='#555555', marker='v', ms=4, ls='--', label='Verification (structural)'),
       'rank': dict(color='#7b3fbf', marker='^', ms=4, ls='-.', label='Verification (rank)')}


def line(ax, x, y, s, err=None, ls=None, lw=1.2, z=3):
    ax.plot(x, y, color=s['color'], ls=ls or s.get('ls', '-'), marker=s['marker'], ms=s['ms'], lw=lw,
            markeredgecolor='black', markeredgewidth=0.5, label=s['label'], zorder=z)
    if err is not None:
        ax.fill_between(x, y - err, y + err, color=s['color'], alpha=0.15, lw=0, zorder=1)


def raw(ax, x, y, s, dx=0.0, logx=False, rng=np.random.default_rng(0)):
    """individual instances, slightly jittered horizontally"""
    j = rng.uniform(-1, 1, len(x)) * dx
    xx = np.asarray(x, float) * (10 ** j) if logx else np.asarray(x, float) + j
    ax.scatter(xx, y, s=9, color=s['color'], marker=s['marker'], alpha=0.45, edgecolors='black',
               linewidths=0.25, zorder=2)


ORDER = ['Opt', 'MaGC', 'Greedy', 'LB']          # legend order of the original submission


def legend_below(fig, handles, ncol, y=-0.02):
    leg = fig.legend(handles=handles, loc='upper center', ncol=ncol, bbox_to_anchor=(0.5, y),
                     columnspacing=1.0, handlelength=2.0, handletextpad=0.5, borderpad=0.4)
    leg.get_frame().set_linewidth(0.6)

# identical fixed layout for Figs. 2 and 3 (inches): square panels, same margins, same legend space
W, H = 3.5, 3.72
PW = 1.22                                   # panel width = panel height
LEFT, GAPX, BOTTOM, GAPY = 0.55, 0.42, 0.94, 0.12


def grid2x2():
    fig = plt.figure(figsize=(W, H))
    axes = np.empty((2, 2), dtype=object)
    for r in range(2):
        for c in range(2):
            x0 = LEFT + c * (PW + GAPX); y0 = BOTTOM + (1 - r) * (PW + GAPY)
            kw = {'sharex': axes[0, c]} if r == 1 else {}
            axes[r, c] = fig.add_axes([x0 / W, y0 / H, PW / W, PW / H], **kw)
    for c in range(2):
        axes[0, c].tick_params(labelbottom=False)
    return fig, axes


def legend_bottom(fig, handles):
    leg = fig.legend(handles=handles, loc='lower center', ncol=2, bbox_to_anchor=(0.5, 0.0),
                     columnspacing=1.0, handlelength=2.0, handletextpad=0.5, borderpad=0.4)
    leg.get_frame().set_linewidth(0.6)


def fig_small(out='figures/fig_exp_1.pdf', k=4):
    d = pd.read_csv('data/small.csv'); d = d[d.k == k]
    fig, axes = grid2x2()
    off = {'Opt': -0.45, 'MaGC': -0.15, 'Greedy': 0.15, 'LB': 0.45}   # side-by-side raw points
    for j, a in enumerate((0.5, 1.0)):
        x = d[d.alpha == a]; n = np.array(sorted(x.n.unique()))
        ax = axes[0, j]
        for c in ORDER:
            raw(ax, x.n + off[c], x[c], M[c], dx=0.12)
            line(ax, n, x.groupby('n')[c].mean().values, M[c])
        ax.set_title(f'$\\alpha={a:g}$')
        ax = axes[1, j]
        ax.axhline(0, color='black', lw=0.6, zorder=1)
        for c in ORDER[1:]:
            gap = 100 * (x[c] - x.Opt) / x.Opt
            raw(ax, x.n + off[c], gap, M[c], dx=0.12)
            line(ax, n, gap.groupby(x.n).mean().values, M[c])
        ax.set_xlabel('Dimension $n$'); ax.set_xticks(n)
    axes[0, 0].set_ylabel('Driver set size'); axes[1, 0].set_ylabel('Optimality gap (%)')
    lo = min(a.get_ylim()[0] for a in axes[1]); hi = max(a.get_ylim()[1] for a in axes[1])
    for a in axes[1]:
        a.set_ylim(lo, hi)
    hs = [Line2D([], [], color=M[c]['color'], marker=M[c]['marker'], ms=M[c]['ms'], markeredgecolor='black',
                 markeredgewidth=0.5, lw=1.2, label=M[c]['label']) for c in ORDER]
    legend_bottom(fig, hs)
    fig.savefig(out, bbox_inches=fig.bbox_inches, metadata={'CreationDate': None}); fig.savefig(out.replace('.pdf', '.png'), dpi=250, bbox_inches=fig.bbox_inches)


def table_small(out='figures/table_small.tex'):
    d = pd.read_csv('data/small.csv'); lines = []
    for k in (4, 6, 8):
        lines.append('\\midrule\n\\multicolumn{6}{c}{$k=%d$}\\\\\n\\midrule' % k)
        for a in (0.5, 1.0):
            rows = []
            for n in (10, 15, 20):
                x = d[(d.k == k) & (d.alpha == a) & (d.n == n)]
                cells = ['%.1f $\\pm$ %.1f' % (x[c].mean(), x[c].std()) for c in ['LB', 'MaGC', 'Greedy', 'Opt']]
                rows.append(('\\multirow[c]{3}{*}{%g}' % a if n == 10 else '') + ' & %d & ' % n + ' & '.join(cells) + ' \\\\')
            lines.append('\n'.join(rows))
            if a == 0.5:
                lines.append('\\midrule')
    open(out, 'w').write('\n'.join(lines) + '\n')


def fig_large(out='figures/fig_exp_2.pdf'):
    d = pd.concat([pd.read_csv('data/large_0.5.csv'), pd.read_csv('data/large_1.0.csv')])
    fig, axes = grid2x2()
    for j, a in enumerate((0.5, 1.0)):
        x = d[d.alpha == a]; g = x.groupby('n').mean(numeric_only=True); n = g.index.values
        ax = axes[0, j]
        series = [('MaGC_sec', M['MaGC']), ('Greedy_sec', M['Greedy']), ('LB_sec', M['LB']),
                  ('rank_MaGC_sec', VER['rank']), ('verify_sec', VER['cert'])]
        for col, s in series:
            xr = x[['n', col]].dropna(); raw(ax, xr.n, xr[col], s, dx=0.03, logx=True)
            gm = g[col].dropna(); line(ax, gm.index.values, gm.values, s)
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_title(f'$\\alpha={a:g}$')
        ax.set_ylim(1e-5, 1e3)
        ax = axes[1, j]
        for c in ['MaGC', 'Greedy', 'LB']:
            xr = x[['n', c]].dropna(); raw(ax, xr.n, xr[c] / xr.n, M[c], dx=0.03, logx=True)
            gm = (g[c] / g.index.to_series()).dropna(); line(ax, gm.index.values, gm.values, M[c])
        ax.set_xscale('log'); ax.set_xlabel('Dimension $n$'); ax.set_ylim(0, 1)
    axes[0, 0].set_ylabel('Runtime (s)'); axes[1, 0].set_ylabel('Fraction of driver nodes')
    for ax in axes[0]:
        ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(numticks=5))
    hs = [Line2D([], [], color=s['color'], marker=s['marker'], ms=s['ms'], ls=s.get('ls', '-'), lw=1.2,
                 markeredgecolor='black', markeredgewidth=0.5, label=s['label'])
          for s in (M['MaGC'], M['Greedy'], M['LB'], VER['cert'], VER['rank'])]
    legend_bottom(fig, hs)
    fig.savefig(out, bbox_inches=fig.bbox_inches, metadata={'CreationDate': None}); fig.savefig(out.replace('.pdf', '.png'), dpi=250, bbox_inches=fig.bbox_inches)


def fig_structured(out='figures/EXP_3.pdf'):
    d = pd.read_csv('data/structured.csv')
    fig, axes = plt.subplots(1, 4, figsize=(7.16, 2.0))
    panels = [('r_in', 'In-degree', 'Ratio (driver / average)'), ('r_out', 'Out-degree', None),
              ('r_btw', 'Betweenness', None), ('MaGC', 'Driver nodes', 'Driver set size')]
    for ax, (c, t, yl) in zip(axes, panels):
        for top, s in TOP.items():
            x = d[d.topology == top]; g = x.groupby('alpha')[c]
            raw(ax, x.alpha, x[c], s, dx=0.12)
            line(ax, g.mean().index.values, g.mean().values, s, g.std().values)
        if c != 'MaGC':
            ax.axhline(1, color='black', lw=0.7, ls='--', zorder=1)
        ax.set_title(t); ax.set_xlabel('Density $\\alpha$'); ax.set_xticks([0, 2, 4, 6, 8, 10])
        if yl:
            ax.set_ylabel(yl)
    axes[3].set_ylim(bottom=0)
    hs = [Line2D([], [], color=s['color'], marker=s['marker'], ms=s['ms'], lw=1.2, markeredgecolor='black',
                 markeredgewidth=0.5, label=s['label']) for s in TOP.values()]
    hs.append(Line2D([], [], color='black', ls='--', lw=0.7, label='Network average'))
    fig.tight_layout(w_pad=1.0)
    legend_below(fig, hs, 4, y=0.02)
    fig.savefig(out, metadata={'CreationDate': None}); fig.savefig(out.replace('.pdf', '.png'), dpi=250)


if __name__ == '__main__':
    {'small': lambda: (fig_small(), table_small()), 'large': fig_large, 'structured': fig_structured}[sys.argv[1]]()
