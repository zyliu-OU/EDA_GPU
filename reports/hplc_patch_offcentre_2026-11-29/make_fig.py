"""Figure: per-placement GKS-EDA(sol) totals for A/C/G/U/dT on the C8 patch, centred vs off-centre seeds, filled =
base ring inside the central hollow; bars = pooled Boltzmann average. Reads pooled.json."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
HERE = Path(__file__).parent
SURF, INK, INK2, MUTED, GRID, BLUE, ORANGE = '#fcfcfb', '#0b0b0b', '#52514e', '#8a8984', '#e4e3df', '#257de0', '#f47230'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK2,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.facecolor': SURF, 'figure.facecolor': SURF, 'axes.grid': True,
    'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.axisbelow': True, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.titleweight': 'bold', 'axes.titlesize': 10, 'axes.titlecolor': INK, 'savefig.dpi': 220})
d = json.loads((HERE / 'pooled.json').read_text())
ORDER = ['C', 'U', 'G', 'A', 'T']  # Maurer NTP order (least -> most retained), then dT
fig, ax = plt.subplots(figsize=(5.6, 3.6)); ax.grid(axis='x', visible=False)
for i, b in enumerate(ORDER):
    for camp, col, mk, dx in (('centred', BLUE, 'o', -0.13), ('offcentre', ORANGE, '^', 0.13)):
        for r in [r for r in d['placements'] if r['base'] == b and r['campaign'] == camp]:
            ax.scatter(i + dx, r['total'], s=34, marker=mk, color=col if r['inserted'] else SURF, edgecolor=col, linewidth=1.4, zorder=3)
    y = d['sets']['pooled']['per_base'][b]['total']
    ax.plot([i - 0.3, i + 0.3], [y, y], color=INK, lw=2, solid_capstyle='round', zorder=4)
    ax.annotate(f'{y:.1f}'.replace('-', '−'), (i + 0.3, y), xytext=(3, 0), textcoords='offset points', va='center', fontsize=8, color=INK)
ax.set_xticks(range(len(ORDER)), ['C', 'U', 'G', 'A', 'dT']); ax.set_xlim(-0.5, len(ORDER) - 0.3)
ax.set_ylabel('GKS-EDA(sol) total (kcal/mol)')
ax.set_title('Base binding on the C8 patch: centred and off-centre seeds', loc='left', pad=16)
ax.text(0.0, 1.015, 'Bars: pooled Boltzmann average (298 K). Filled: base ring in the central hollow. C, U, G, A in NTP retention order.',
        transform=ax.transAxes, fontsize=7, color=MUTED, va='bottom', ha='left')
h = [Line2D([], [], ls='', marker='o', mfc=BLUE, mec=BLUE, label='centred seed'), Line2D([], [], ls='', marker='^', mfc=ORANGE, mec=ORANGE, label='off-centre seed'),
     Line2D([], [], ls='', marker='o', mfc=SURF, mec=MUTED, label='not in hollow'), Line2D([], [], color=INK, lw=2, label='Boltzmann')]
ax.legend(handles=h, fontsize=7, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=4)
fig.savefig(HERE / 'bases_offcentre.png', bbox_inches='tight', facecolor=SURF)
