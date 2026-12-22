"""Nine-panel timing/sensitivity and controlled-benchmark figures.

All plotted estimates are read from the verified r4 results. This module does
not fit models, redefine windows, select donors or alter any analytical table.
"""
from .style import (np, pd, plt, CONTROL, T2D, GREEN, PURPLE, GRAY,
                    panel, clean, forest)
from matplotlib.ticker import MaxNLocator, PercentFormatter


def _one(frame, **values):
    mask = np.ones(len(frame), dtype=bool)
    for column, value in values.items():
        mask &= frame[column].eq(value).to_numpy()
    result = frame.loc[mask]
    if len(result) != 1:
        raise ValueError(f'Expected one frozen result: {values}, found {len(result)}')
    return result


def _phase_estimates(primary, imputed, sample):
    observed = _one(primary, analysis=sample,
                    outcome='log_early_minus_late_increment')
    rows = [observed]
    for seed in [17, 20261113, 20261114]:
        rows.append(_one(imputed, sample=sample, target='early_minus_late', seed=seed))
    return pd.concat(rows, ignore_index=True)


def _phase_forest(ax, data, labels, colors, xlim=None):
    forest(ax, data, labels, 'Slope per 10 mmol/mol HbA1c', colors=colors)
    if xlim is None:
        xlim = (min(-.02, data.ci_low.min()) - .015,
                max(.015, data.ci_high.max()) + .01)
    ax.set_xlim(*xlim)
    ax.xaxis.set_major_locator(MaxNLocator(3))
    ax.tick_params(axis='y', labelsize=6.7)


def figure4(ctx):
    """Observe the timing pattern and show uncertainty in direct contrasts."""
    primary = ctx.table('T02_primary_and_matched_sensitivities.tsv')
    imputed = ctx.table('T04_censoring_MI_seed_stability.tsv')
    timing = ctx.ev('timing_models.tsv')
    sensitivity = ctx.table('T03_offset_baseline_floor_sensitivities.tsv')
    flags = ctx.table('T03_censor_prevalence.tsv')
    curve = ctx.table('clinical_fraction_effect_curve.tsv')
    fig, axes = plt.subplots(3, 3, figsize=(7.4, 9.0), constrained_layout=True)
    a, b, c, d, e, f, g, h, i = axes.ravel()

    panel(a, 'a', 'Fixed response windows')
    a.broken_barh([(1, 12)], (2.05, .65), facecolors='#DCE2E7', edgecolors='white')
    a.broken_barh([(14, 30)], (2.05, .65), facecolors=CONTROL, alpha=.19, edgecolors='white')
    a.broken_barh([(14, 5)], (.95, .65), facecolors=CONTROL, edgecolors='white')
    a.broken_barh([(31, 13)], (.95, .65), facecolors=T2D, edgecolors='white')
    for x, y, label, color in [(7, 2.375, 'Basal\n1–12', '#253341'),
                                (29, 2.375, 'AA\n14–43', '#253341'),
                                (16.5, 1.83, 'Early\n14–18', '#253341'),
                                (37.5, 1.275, 'Late\n31–43', 'white')]:
        a.text(x, y, label, ha='center', va='center', fontsize=6.8, color=color)
    a.set(xlim=(0, 45), ylim=(.05, 3.2), xlabel='Collection fraction (1 min/fraction)')
    a.set_yticks([2.375, 1.275], ['AA effect', 'Timing'])
    a.set_xticks([1, 14, 31, 43])
    a.spines[['left', 'top', 'right']].set_visible(False)
    a.tick_params(axis='y', length=0)
    a.text(.02, .07, 'AA versus basal; early versus late', transform=a.transAxes,
           fontsize=6.5, color=GRAY)

    panel(b, 'b', 'Observed AA profiles')
    values = ctx.traces().loc[ctx.J.index, list(range(14, 44))]
    for group, color, label in [('control', CONTROL, 'Control'), ('T2D', T2D, 'T2D')]:
        subset = values.loc[ctx.J.index[ctx.J.group.eq(group)]]
        x = subset.columns.to_numpy(float)
        b.fill_between(x, subset.quantile(.25).to_numpy(), subset.quantile(.75).to_numpy(),
                       color=color, alpha=.13, linewidth=0)
        b.plot(x, subset.median().to_numpy(), color=color, lw=1.5,
               label=f'{label} (n = {len(subset)})')
    b.axvspan(14, 18, color=GRAY, alpha=.05, linewidth=0)
    b.axvspan(31, 43, color=GRAY, alpha=.05, linewidth=0)
    b.set(xlim=(14, 43), xlabel='Collection fraction',
          ylabel='Glucagon (pg/100 islets/min)')
    b.set_xticks([14, 20, 30, 43])
    b.set_ylim(bottom=0)
    b.yaxis.set_major_locator(MaxNLocator(4))
    b.legend(frameon=False, loc='upper right', fontsize=6.3, handlelength=1.2)

    panel(c, 'c', 'Clinical slope across AA')
    x = curve.fraction.to_numpy(float)
    c.fill_between(x, curve.simultaneous_low.to_numpy(), curve.simultaneous_high.to_numpy(),
                   color=CONTROL, alpha=.12, linewidth=0, label='Simultaneous 95% band')
    c.fill_between(x, curve.point_low.to_numpy(), curve.point_high.to_numpy(),
                   color=CONTROL, alpha=.28, linewidth=0, label='Pointwise 95% interval')
    c.plot(x, curve.beta.to_numpy(), color=CONTROL, lw=1.25)
    c.axhline(0, color=GRAY, lw=.75, ls=(0, (3, 3)))
    c.set(xlim=(14, 43), xlabel='Collection fraction',
          ylabel='HbA1c slope per 10 mmol/mol')
    c.set_xticks([14, 20, 30, 43])
    c.yaxis.set_major_locator(MaxNLocator(4))
    c.legend(frameon=False, loc='lower right', fontsize=6.0, handlelength=1.2)

    panel(d, 'd', 'Early and late estimates')
    phase_rows = pd.concat([_one(primary, analysis=sample, outcome=outcome)
                            for sample in ['all', 'T2D']
                            for outcome in ['log_early_increment', 'log_late_increment']],
                           ignore_index=True)
    _phase_forest(d, phase_rows, ['All · early', 'All · late', 'T2D · early', 'T2D · late'],
                  [CONTROL, CONTROL, T2D, T2D])
    d.axhline(1.5, color='#E5E9ED', lw=.7)

    panel(e, 'e', 'Direct phase contrast: all')
    phase_all = _phase_estimates(primary, imputed, 'all')
    _phase_forest(e, phase_all, ['Observed HC3', 'MI 17', 'MI 20261113', 'MI 20261114'],
                  [CONTROL, GRAY, GRAY, GRAY], xlim=(-.12, .028))
    e.text(.98, .94, 'n = 112', transform=e.transAxes, ha='right', va='top',
           color=GRAY, fontsize=6.5)

    panel(f, 'f', 'Direct phase contrast: T2D')
    phase_t2d = _phase_estimates(primary, imputed, 'T2D')
    _phase_forest(f, phase_t2d, ['Observed HC3', 'MI 17', 'MI 20261113', 'MI 20261114'],
                  [T2D, T2D, T2D, T2D], xlim=(-.16, .055))
    f.text(.98, .94, 'n = 43', transform=f.transAxes, ha='right', va='top',
           color=GRAY, fontsize=6.5)

    panel(g, 'g', 'Fixed phase boundaries')
    bounds = pd.concat([_one(timing, analysis=sample, outcome=outcome)
                        for sample in ['full clinical', 'T2D clinical']
                        for outcome in ['log_early_minus_late_increment',
                                        'log_early_minus_late_narrow_increment']], ignore_index=True)
    _phase_forest(g, bounds, ['All · primary', 'All · narrow', 'T2D · primary', 'T2D · narrow'],
                  [CONTROL, CONTROL, T2D, T2D])
    g.axhline(1.5, color='#E5E9ED', lw=.7)

    panel(h, 'h', 'Offset/basal sensitivity')
    offsets = sensitivity[sensitivity.analysis.eq('fixed offset/basal sensitivity')]
    for baseline, color, marker, linestyle, label in [
            ('basal1-12', CONTROL, 'o', '-', 'Basal 1–12'),
            ('basal8-12', PURPLE, 's', '--', 'Basal 8–12')]:
        subset = offsets[offsets.baseline.eq(baseline)].sort_values('offset')
        h.errorbar(subset.offset, subset.beta,
                   yerr=np.vstack([subset.beta-subset.ci_low, subset.ci_high-subset.beta]),
                   color=color, marker=marker, linestyle=linestyle, markersize=3,
                   linewidth=.9, elinewidth=.6, capsize=1.5, label=label)
    h.axhline(0, color=GRAY, lw=.75, ls=(0, (3, 3)))
    h.axvline(2, color=GRAY, lw=.6, alpha=.5, ls=':')
    h.set_xscale('log', base=2)
    h.set_xticks([.5, 1, 2, 4, 8], ['0.5', '1', '2', '4', '8'])
    h.set(xlabel='Fixed shifted-log offset', ylabel='AA slope per 10 mmol/mol',
          ylim=(-.115, .04))
    h.yaxis.set_major_locator(MaxNLocator(4))
    h.legend(frameon=False, loc='upper right', fontsize=6.3, handlelength=1.5)

    panel(i, 'i', 'Inferred floor markings')
    diagnosed = flags[flags.stratification.eq('diagnosis')]
    windows = ['basal', 'first3_retained_AA', 'AA']
    for position, (group, color, label) in enumerate([('control', CONTROL, 'Control'),
                                                     ('T2D', T2D, 'T2D')]):
        subset = diagnosed[diagnosed.stratum.eq(group)].set_index('window').loc[windows]
        x = np.arange(3) + (position-.5)*.32
        proportion = subset.donors_flagged.to_numpy()/subset.n_donors.to_numpy()
        i.bar(x, proportion, width=.29, color=color, alpha=.85, label=label)
        for xx, yy, count, n in zip(x, proportion, subset.donors_flagged, subset.n_donors):
            i.text(xx, yy+.012, f'{count}/{n}', ha='center', va='bottom', fontsize=5.9,
                   rotation=0)
    i.set_xticks(range(3), ['Basal', 'First 3\nAA', 'All AA'])
    i.set(ylabel='Donors flagged (%)', ylim=(0, .43))
    i.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    i.yaxis.set_major_locator(MaxNLocator(4))
    i.legend(frameon=False, loc='upper right', fontsize=6.3, handlelength=1.1)

    for ax in axes.ravel():
        clean(ax)
    ctx.save(fig, 'Figure4', panel_sources={
        'a': {'definition': 'Observed primary frozen collection windows',
              'basal': '1–12', 'AA': '14–43', 'early': '14–18', 'late': '31–43'},
        'b': {'source': 'code/data/processed/perifusion_long.tsv.gz',
              'selection': '112 frozen primary donors; Penn glucagon; fractions14–43',
              'display': 'Median and interquartile range by diagnosis; no fit'},
        'c': {'source': 'retained_analyses/tables/clinical_fraction_effect_curve.tsv',
              'display': 'Stored slopes, pointwise HC3 intervals and paired-bootstrap simultaneous95% band'},
        'd': {'source': 'retained_analyses/tables/T02_primary_and_matched_sensitivities.tsv',
              'selection': 'all and T2D; log_early_increment and log_late_increment'},
        'e': {'source': ['retained_analyses/tables/T02_primary_and_matched_sensitivities.tsv',
                        'retained_analyses/tables/T04_censoring_MI_seed_stability.tsv'],
              'selection': 'all; direct early_minus_late; observed HC3 and three frozen MI seeds'},
        'f': {'source': ['retained_analyses/tables/T02_primary_and_matched_sensitivities.tsv',
                        'retained_analyses/tables/T04_censoring_MI_seed_stability.tsv'],
              'selection': 'T2D; direct early_minus_late; observed HC3 and three frozen MI seeds'},
        'g': {'source': 'retained_analyses/evidence/timing_models.tsv',
              'selection': 'full and T2D clinical; primary14–18versus31–43 and narrow14–16versus38–43'},
        'h': {'source': 'retained_analyses/tables/T03_offset_baseline_floor_sensitivities.tsv',
              'selection': 'fixed offset/basal sensitivity; both basal definitions, all112donors'},
        'i': {'source': 'retained_analyses/tables/T03_censor_prevalence.tsv',
              'selection': 'Diagnosis stratification; basal, first3retainedAA andAA',
              'limit': 'Inferred markings, not laboratory-authenticated quantification limits'},
    })


def figure5(ctx):
    """Controlled calibration and temporal-test power, not universal ranking."""
    summary = ctx.ev('topic5_simulation_summary.tsv')
    if len(summary) != 48 or not summary.valid.eq(500).all() or not summary.failures.eq(0).all():
        raise ValueError('The complete frozen500-replicate benchmark is required')
    methods = ['observed_mean', 'floor_half', 'phase_GLS', 'marginal_Tobit_cluster']
    labels = ['Observed\nmean', 'Half\nfloor', 'Phase\nGLS', 'Censored\n+ donor SE']
    colors = [CONTROL, T2D, GREEN, PURPLE]
    markers = ['o', 's', 'D', '^']
    scenarios = [('uncensored', 'No censoring'), ('true_censored', 'True censoring'),
                 ('rounded_not_censored', 'Rounding only')]
    metrics = [dict(target='AA_mean', delta=0., column='coverage', mcse='coverage_MCSE',
                    ylabel='AA interval coverage (%)', ylim=(.8, 1.01), reference=.95),
               dict(target='early_minus_late', delta=0., column='rejection', mcse='rejection_MCSE',
                    ylabel='Temporal false positives (%)', ylim=(0, .12), reference=.05),
               dict(target='early_minus_late', delta=-.06, column='rejection', mcse='rejection_MCSE',
                    ylabel='Temporal power (%)', ylim=(0, 1.), reference=None)]
    fig, axes = plt.subplots(3, 3, figsize=(7.4, 8.7), sharey='row', constrained_layout=True)
    sources = {}
    for row, metric in enumerate(metrics):
        for col, (scenario, title) in enumerate(scenarios):
            ax = axes[row, col]
            letter = chr(ord('a') + row*3 + col)
            panel(ax, letter, title)
            values = summary[(summary.scenario.eq(scenario)) &
                             (summary.target.eq(metric['target'])) &
                             (summary.delta.eq(metric['delta']))].set_index('method').loc[methods]
            if len(values) != 4:
                raise ValueError('Incomplete benchmark panel')
            for x, method, color, marker in zip(range(4), methods, colors, markers):
                value = values.loc[method]
                ax.errorbar(x, value[metric['column']], yerr=1.96*value[metric['mcse']],
                            color=color, marker=marker, ms=5.3, capsize=2.4,
                            elinewidth=1.0, markeredgecolor='white', markeredgewidth=.5,
                            zorder=4)
            reference = metric['reference']
            if reference is not None:
                ax.axhline(reference, color=GRAY, lw=.8, ls=(0, (3, 3)), zorder=1)
            ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.set_yticks(([.80, .85, .90, .95, 1.0] if row == 0 else
                          [0, .05, .10] if row == 1 else [0, .25, .5, .75, 1.0]))
            ax.set(xlim=(-.5, 3.5), ylim=metric['ylim'])
            ax.set_xticks(range(4), labels if row == 2 else ['']*4)
            ax.tick_params(axis='x', length=0, labelsize=6.5, pad=5)
            ax.grid(axis='y', color='#E5E9ED', lw=.5)
            if col == 0:
                ax.set_ylabel(metric['ylabel'])
            if row == 0:
                ax.text(.98, .05, 'AA truth = −0.10', transform=ax.transAxes,
                        ha='right', va='bottom', fontsize=6.3, color=GRAY)
            elif row == 1:
                ax.text(.98, .94, 'Temporal truth = 0', transform=ax.transAxes,
                        ha='right', va='top', fontsize=6.3, color=GRAY)
            else:
                ax.text(.98, .05, 'Temporal truth = −0.06', transform=ax.transAxes,
                        ha='right', va='bottom', fontsize=6.3, color=GRAY)
            sources[letter] = {
                'source': 'retained_analyses/evidence/topic5_simulation_summary.tsv',
                'scenario': scenario, 'target': metric['target'], 'delta': metric['delta'],
                'measure': metric['column'], 'interval': 'Point estimate±1.96MonteCarloSE',
                'replicates_per_method': 500, 'AA_slope_truth': -.10,
                'temporal_slope_truth': metric['delta'],
                'limit': 'Conditional simulated measurement scenarios; not independent biological validation or universal estimator ranking',
            }
    ctx.save(fig, 'Figure5', panel_sources=sources)


def build(ctx):
    figure4(ctx)
    figure5(ctx)
