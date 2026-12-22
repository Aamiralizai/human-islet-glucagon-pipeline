"""Shared typography and transparent data access for publication figures."""
from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
import textwrap

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

CONTROL = '#237E94'
T2D = '#CC7246'
BLUE = CONTROL
GREEN = '#558A70'
PURPLE = '#8574A4'
GRAY = '#697582'
INK = '#253341'
PALETTE = [CONTROL, T2D, GREEN, PURPLE, GRAY, '#B16072', '#A39658']
SCENARIO_COLORS = {'capacity_only': CONTROL, 'independent_windows': T2D,
                   'fitted_covariance': PURPLE, 'positive_control': GREEN}
plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 7.5, 'axes.titlesize': 8.2,
    'axes.labelsize': 7.5, 'xtick.labelsize': 6.8, 'ytick.labelsize': 6.8,
    'legend.fontsize': 6.7, 'legend.title_fontsize': 7.0,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': .65, 'xtick.major.width': .6, 'ytick.major.width': .6,
    'xtick.major.size': 3, 'ytick.major.size': 3,
    'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK, 'ytick.color': INK, 'figure.facecolor': 'white',
    'axes.facecolor': 'white', 'savefig.facecolor': 'white',
    'svg.fonttype': 'none', 'svg.hashsalt': 'molmetab-r4-publication',
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'mathtext.default': 'regular',
    'figure.constrained_layout.use': True,
    'figure.constrained_layout.h_pad': .10, 'figure.constrained_layout.w_pad': .06,
    'figure.constrained_layout.hspace': .10, 'figure.constrained_layout.wspace': .08,
    'lines.linewidth': 1.2,
})


def clean(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(direction='out', pad=2.5)
    ax.set_axisbelow(True)
    return ax


def panel(ax, letter, title):
    clean(ax)
    ax.set_title(title, loc='left', pad=10, fontweight='normal')
    ax.text(-.16, 1.10, letter.lower(), transform=ax.transAxes,
            ha='left', va='bottom', fontweight='bold', fontsize=10, color=INK,
            clip_on=False)
    return ax


def forest(ax, df, labels, xlabel, colors=None):
    data = df.reset_index(drop=True)
    if len(data) != len(labels):
        raise ValueError('Forest labels and data rows differ')
    colors = colors if colors is not None else [CONTROL] * len(data)
    if isinstance(colors, str):
        colors = [colors] * len(data)
    for i, row in enumerate(data.itertuples()):
        if not np.isfinite([row.beta, row.ci_low, row.ci_high]).all():
            continue
        ax.plot([row.ci_low, row.ci_high], [i, i], color=colors[i], lw=1.3, solid_capstyle='round')
        ax.plot(row.beta, i, 'o', color=colors[i], ms=4, mec='white', mew=.4, zorder=4)
    ax.axvline(0, color=GRAY, lw=.75, ls=(0, (3, 3)), zorder=0)
    ax.set_yticks(range(len(data)), labels)
    ax.set_ylim(len(data)-.5, -.5)
    ax.set_xlabel(xlabel)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    clean(ax)
    return ax


def violin_points(ax, values, labels, colors):
    rng = np.random.default_rng(20261124)
    for i, (array, color) in enumerate(zip(values, colors)):
        array = np.asarray(array, float)
        array = array[np.isfinite(array)]
        if len(array) > 2 and np.ptp(array) > 0:
            violin = ax.violinplot([array], positions=[i], widths=.70, showextrema=False)
            for body in violin['bodies']:
                body.set_facecolor(color)
                body.set_edgecolor('none')
                body.set_alpha(.16)
        ax.scatter(i+rng.uniform(-.15,.15,len(array)), array, s=9, color=color,
                   alpha=.65, linewidths=.2, edgecolors='white', zorder=3)
        if len(array):
            low, med, high = np.quantile(array, [.25,.5,.75])
            ax.plot([i,i], [low,high], color=INK, lw=2.0, zorder=4)
            ax.plot([i-.11,i+.11], [med,med], color=INK, lw=1.1, zorder=5)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_xlim(-.55,len(labels)-.45)
    clean(ax)
    return ax


def finish(fig):
    fig.canvas.draw()
    return fig


@dataclass
class Context:
    results: Path
    source: Path
    out: Path

    def __post_init__(self):
        self.results, self.source, self.out = (Path(p).resolve() for p in [self.results,self.source,self.out])
        self.out.mkdir(parents=True, exist_ok=True)
        self.F = self.ev('donor_features_and_manifest.tsv').set_index('donor')
        self.J = self.F[self.F.primary_eligible].copy()
        if len(self.J) != 112 or self.J.group.eq('T2D').sum() != 43:
            raise ValueError('Unexpected frozen primary cohort')
        self._traces = {}
        self.records = []

    def read(self, path):
        path = Path(path)
        return pd.read_csv(path, sep='\t' if '.tsv' in path.name else ',')

    def table(self, name):
        return self.read(self.results/'retained_analyses/tables'/name)

    def ev(self, name):
        return self.read(self.results/'retained_analyses/evidence'/name)

    def ext(self, name):
        path=self.results/'analysis/humanislets'/name
        if path.suffix=='.csv':
            return pd.read_csv(path,keep_default_na=False,na_values=['NA',''])
        return self.read(path)

    def audit(self, name):
        return self.read(self.results/'audit'/name)

    def traces(self, hormone='glucagon', lab='Penn'):
        key = (hormone,lab)
        if key not in self._traces:
            frame = self.read(self.source/'code/data/processed/perifusion_long.tsv.gz')
            frame = frame[(frame.lab==lab)&(frame.hormone==hormone)]
            values = frame.pivot(index='donor', columns='fraction', values='value')
            if lab=='Penn':
                values = values.reindex(self.J.index)
                for first,last in [(1,12),(14,43),(45,63),(65,83),(85,103),(105,123),(125,140)]:
                    cols = list(range(first,last+1))
                    values[cols] = values[cols].interpolate(axis=1,limit_direction='both')
            self._traces[key] = values
        return self._traces[key].copy()

    def save(self, fig, name, panel_sources=None):
        finish(fig)
        outputs=[]
        for suffix in ['svg','pdf','png']:
            path=self.out/(name+'.'+suffix)
            options={'dpi':300} if suffix=='png' else {}
            fig.savefig(path, **options)
            outputs.append(dict(file=path.name,bytes=path.stat().st_size,
                                sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        letters=[t.get_text() for ax in fig.axes for t in ax.texts
                 if len(t.get_text())==1 and t.get_text() in 'abcdefghijkl' and t.get_fontweight()=='bold']
        self.records.append(dict(figure=name, panel_labels=letters, panels=panel_sources or {},outputs=outputs))
        print('Rendered '+name,flush=True)
        plt.close(fig)
