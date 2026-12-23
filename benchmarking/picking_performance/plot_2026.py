"""Plot data/benchmark_2026.tsv. Usage: uv run python plot_2026.py"""
from pathlib import Path

import matplotlib as mpl

mpl.use('agg')

import pandas as pd
from matplotlib import pyplot as plt

DATA = Path(__file__).parent / 'data'
VERSIONS = {
    'scoary': ('Scoary', '#257de0'),
    'scoary2_original': ('Scoary2, as published', '#f47230'),
    'scoary2_now': ('Scoary2, now', '#00b894'),
}
TEXT, TEXT_LIGHT, GRID = '#191919', '#666666', '#e4e4e4'

df = pd.read_csv(DATA / 'benchmark_2026.tsv', sep='\t')

plt.rcParams.update({'font.size': 10, 'text.color': TEXT, 'axes.labelcolor': TEXT_LIGHT,
                     'xtick.color': TEXT_LIGHT, 'ytick.color': TEXT_LIGHT})
fig, ax = plt.subplots(figsize=(7.5, 4.5), layout='constrained')

for column, (name, color) in VERSIONS.items():
    ax.plot(df.n_isolates, df[column], color=color, linewidth=2, marker='o', markersize=8,
            markeredgecolor='white', markeredgewidth=1.5, label=name, solid_capstyle='round')
    seconds = df[column].iloc[-1]
    ax.annotate(f'{name}\n{seconds:.2g} sec', (df.n_isolates.iloc[-1], seconds),
                xytext=(10, 0), textcoords='offset points', va='center')

ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xticks(df.n_isolates, [f'{n:,}' for n in df.n_isolates])
ax.xaxis.minorticks_off()
ax.yaxis.minorticks_off()
ax.yaxis.set_major_formatter(lambda y, _: f'{y:g}')
ax.set_xlabel('Number of genomes (log scale)')
ax.set_ylabel('Time [sec] (log scale)')
ax.set_title(f'Pair picking: runtime for {df.n_genes.iloc[0]:,} genes', loc='left', fontweight='bold')
ax.grid(axis='y', color=GRID, linewidth=1)
ax.set_axisbelow(True)
ax.spines[['top', 'right', 'left']].set_visible(False)
ax.spines['bottom'].set_color(GRID)
ax.tick_params(length=0)

fig.savefig(DATA / 'benchmark_2026.png', dpi=200)
