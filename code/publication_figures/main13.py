"""Data-backed construction-null and alternative-explanation figure panels.

All inferential estimates are read from the verified r4 output tables.  These
functions do not fit models or change eligibility, windows, or uncertainty.
"""
from .style import (np, pd, plt, PALETTE, CONTROL, T2D, SCENARIO_COLORS,
                    Context, panel, clean, forest, violin_points, finish)


SCENARIOS = [
    'A capacity only',
    'B capacity + independent window effects',
    'C fitted full model',
    'D positive control (glucose suppression SD 0.20)',
]
SCENARIO_KEYS = ['capacity_only', 'independent_windows', 'fitted_covariance', 'positive_control']
SCENARIO_LABELS = ['Capacity\nonly', 'Independent\nwindows', 'Fitted\ncovariance', 'Positive\ncontrol']
SLOPE_LABEL = 'HbA1c slope\n(per 10 mmol/mol)'


def _single(frame, analysis, outcome):
    subset = frame[(frame.analysis == analysis) & (frame.outcome == outcome)].copy()
    if len(subset) != 1:
        raise ValueError(f'Expected exactly one verified estimate: {analysis}, {outcome}; found {len(subset)}')
    if 'status' in subset and subset.iloc[0].status != 'ok':
        raise ValueError(f'Estimate is not available: {analysis}, {outcome}')
    return subset


def _rows(frame, pairs):
    return pd.concat([_single(frame, analysis, outcome) for analysis, outcome in pairs], ignore_index=True)


def _spec(files, description, **extra):
    return dict(files=files, description=description, **extra)


def _scenario_points(ax, draws, column, ylabel, colors):
    values = [draws.loc[draws.scenario == name, column].to_numpy(float) for name in SCENARIOS]
    violin_points(ax, values, SCENARIO_LABELS, colors)
    ax.set_ylabel(ylabel)
    ax.grid(axis='y', color='#E9ECEE', lw=.45)
    return ax


def _recovery(ax, draws, truth, estimate, xlabel, ylabel, colors, legend=False):
    maximum = max(draws[truth].max(), draws[estimate].max()) * 1.10
    ax.plot([0, maximum], [0, maximum], color='#AAB2B8', ls=(0, (3, 3)), lw=.8, zorder=0)
    for name, label, color in zip(SCENARIOS, ['Capacity only', 'Independent windows', 'Fitted covariance', 'Positive control'], colors):
        frame = draws[draws.scenario == name]
        ax.scatter(frame[truth], frame[estimate], s=16, color=color, alpha=.54,
                   linewidths=.25, edgecolors='white', zorder=2, label=label)
        ax.scatter(frame[truth].iloc[0], frame[estimate].median(), s=32, color=color,
                   marker='D', edgecolors='#253341', linewidths=.55, zorder=4)
    ax.set(xlim=(-.025*maximum, maximum), ylim=(-.025*maximum, maximum), xlabel=xlabel, ylabel=ylabel)
    ax.grid(color='#E9ECEE', lw=.45)
    if legend:
        ax.legend(frameon=False, loc='upper left', fontsize=6.0, handletextpad=.2,
                  labelspacing=.22, borderpad=.15, markerscale=.8)
    clean(ax)


def build_fig1(ctx: Context):
    draws = ctx.table('construction_null_draws.tsv')
    summary = ctx.table('construction_null_summary.tsv')
    reference = ctx.ev('archived_null_pankbase_axes.tsv')
    if set(draws.scenario) != set(SCENARIOS) or not draws.groupby('scenario').size().eq(20).all():
        raise ValueError('Unexpected construction-null scenario/replicate contract')
    if not draws.N.eq(400).all() or len(summary) != 4 or not draws.optimizers_success.all():
        raise ValueError('Unexpected construction-null donor count or fit completion')
    colors = [SCENARIO_COLORS.get(key, PALETTE[i]) for i, key in enumerate(SCENARIO_KEYS)]
    fig, grid = plt.subplots(4, 2, figsize=(7.4, 8.8), layout='constrained')
    axes = grid.ravel()

    ax = panel(axes[0], 'a', 'Simulation and comparison structure')
    ax.axis('off')
    ax.text(.5, .87, r'$y_{it}=\mu_t+c_i+s_{i,w(t)}+\epsilon_{it}$',
            ha='center', va='center', transform=ax.transAxes, fontsize=11.5)
    ax.text(.5, .67, 'Shared donor level + window-specific variation',
            ha='center', va='center', transform=ax.transAxes, fontsize=7.0)
    workflow = [(0.45, 'Four covariance scenarios'),
                (0.24, '20 replicates × 400 simulated donors'),
                (0.03, 'Conventional traits → axes → reference comparison')]
    for y, label in workflow:
        ax.text(.5, y, label, ha='center', va='center', transform=ax.transAxes, fontsize=7.0)
    for upper, lower in [(.59, .51), (.39, .30), (.18, .09)]:
        ax.annotate('', xy=(.5, lower), xytext=(.5, upper), xycoords='axes fraction',
                    arrowprops=dict(arrowstyle='->', color='#87949D', lw=.7))

    ax = panel(axes[1], 'b', 'Archived reference loadings')
    loading_columns = ['axis1', 'axis2', 'axis3']
    values = reference[loading_columns].to_numpy(float)
    image = ax.pcolormesh(np.arange(values.shape[1]+1)-.5, np.arange(values.shape[0]+1)-.5,
                         values, vmin=-1, vmax=1, cmap='RdBu_r', shading='flat',
                         edgecolors='none', rasterized=False)
    ax.set(xlim=(-.5, values.shape[1]-.5), ylim=(values.shape[0]-.5, -.5))
    ax.set_xticks(range(3), ['Axis 1', 'Axis 2', 'Axis 3'])
    ax.set_yticks(range(len(reference)), reference.iloc[:, 0].astype(str))
    ax.tick_params(axis='both', length=0, pad=3, labelsize=6.3)
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            ax.text(j, i, f'{values[i,j]:.2f}', ha='center', va='center',
                    fontsize=5.7, color='white' if abs(values[i,j]) > .55 else '#253341')
    ax.spines[['left', 'bottom']].set_visible(False)
    colorbar = fig.colorbar(image, ax=ax, fraction=.035, pad=.025, ticks=[-1, 0, 1])
    if colorbar.solids is not None:
        colorbar.solids.set_rasterized(False)
    colorbar.ax.tick_params(labelsize=6.1, length=2)
    colorbar.set_label('Loading', fontsize=6.4, labelpad=2)

    ax = panel(axes[2], 'c', 'First conventional-trait eigenvalue')
    _scenario_points(ax, draws, 'conv_first_eigenvalue', 'First eigenvalue', colors)

    ax = panel(axes[3], 'd', 'Conventional axes retained')
    categories = sorted(draws.conv_axes_retained.unique())
    bottoms = np.zeros(4)
    for value, color in zip(categories, ['#C6D0D4', '#526B75', '#263C4A']):
        counts = np.array([(draws.loc[draws.scenario == name, 'conv_axes_retained'] == value).mean()*100
                           for name in SCENARIOS])
        ax.bar(np.arange(4), counts, bottom=bottoms, width=.64, color=color,
               edgecolor='white', linewidth=.7, label=f'{int(value)} axes')
        for x, low, count in zip(range(4), bottoms, counts):
            if count >= 15:
                ax.text(x, low + count/2, f'{count:.0f}%', ha='center', va='center',
                        color='white' if color != '#C6D0D4' else '#253341', fontsize=6.6)
        bottoms += counts
    ax.set_xticks(range(4), SCENARIO_LABELS)
    ax.set(ylim=(0, 105), ylabel='Simulations (%)')
    ax.legend(frameon=False, fontsize=6.4, loc='upper right', bbox_to_anchor=(1.02, 1.13), ncol=2,
              columnspacing=.8, handlelength=1.0)

    ax = panel(axes[4], 'e', 'Similarity to reference axis 1')
    _scenario_points(ax, draws, 'congruence_pankbase_axis1', 'Tucker congruence', colors)
    ax.set_ylim(0, 1.03)

    ax = panel(axes[5], 'f', 'Similarity to reference axis 2')
    _scenario_points(ax, draws, 'congruence_pankbase_axis2', 'Tucker congruence', colors)
    ax.set_ylim(0, 1.03)

    ax = panel(axes[6], 'g', 'Window-specific variance recovery')
    _recovery(ax, draws, 'true_specific_share', 'model_specific_share',
              'True window-specific variance share', 'Recovered share', colors, legend=True)

    ax = panel(axes[7], 'h', 'Glucose-contrast SD recovery')
    _recovery(ax, draws, 'glucose_suppression_SD_true', 'glucose_suppression_SD_est',
              'True glucose-contrast SD', 'Recovered SD', colors)

    panel_sources = {
        'a': _spec(['code/retained/construction_null.py'], 'Model/workflow schematic; no fabricated observations.',
                   covariance_scenarios=4, simulations_per_scenario=20, simulated_donors_per_replicate=400),
        'b': _spec(['retained_analyses/evidence/archived_null_pankbase_axes.tsv'],
                   'Frozen nine-trait, three-axis reference loading matrix; original reference trait matrix unavailable.'),
        'c': _spec(['retained_analyses/tables/construction_null_draws.tsv'], 'All 80 first-eigenvalue draws; violin/points and median/IQR.'),
        'd': _spec(['retained_analyses/tables/construction_null_draws.tsv'], 'Exact frequencies of conventional axes retained in each scenario.'),
        'e': _spec(['retained_analyses/tables/construction_null_draws.tsv'], 'All 80 axis-1 congruence draws; violin/points and median/IQR.'),
        'f': _spec(['retained_analyses/tables/construction_null_draws.tsv'], 'All 80 axis-2 congruence draws; violin/points and median/IQR.'),
        'g': _spec(['retained_analyses/tables/construction_null_draws.tsv'], 'True versus recovered window-specific variance share; diamonds are scenario medians.'),
        'h': _spec(['retained_analyses/tables/construction_null_draws.tsv'], 'True versus recovered glucose-suppression contrast SD; diamonds are scenario medians.'),
    }
    ctx.save(fig, 'Figure1', panel_sources=panel_sources)


def build_fig3(ctx: Context):
    table = ctx.table('T02_primary_and_matched_sensitivities.tsv')
    severity = ctx.ev('content_and_severity_models.tsv')
    loadings = ctx.ev('topic1_component_loadings.tsv')
    late = ctx.ev('topic1_shared_output_models.tsv')
    cohort = ctx.J.copy()
    fig, grid = plt.subplots(3, 3, figsize=(7.4, 9.0), layout='constrained')
    axes = grid.ravel()

    ax = panel(axes[0], 'a', 'Samples supporting each comparison')
    analyses = ['all', 'all quality matched clinical', 'all alpha composition matched clinical', 'all content matched clinical']
    t2d_analyses = ['T2D', 'T2D quality matched clinical', 'T2D alpha composition matched clinical', 'T2D content matched clinical']
    total = np.array([int(_single(table, name, 'log_aa_increment').iloc[0].n) for name in analyses])
    diabetes = np.array([int(_single(table, name, 'log_aa_increment').iloc[0].n) for name in t2d_analyses])
    ypos = np.arange(4)
    ax.barh(ypos, total-diabetes, color=CONTROL, height=.54, label='Control')
    ax.barh(ypos, diabetes, left=total-diabetes, color=T2D, height=.54, label='T2D')
    for y, n in zip(ypos, total):
        ax.text(n+2.5, y, str(n), va='center', fontsize=6.6)
    ax.set_yticks(ypos, ['Clinical', 'Quality', 'α fraction', 'Content'])
    ax.set(ylim=(3.7, -.7), xlim=(0, 133), xlabel='Donors')
    ax.legend(frameon=False, fontsize=6.1, loc='lower right', ncol=1,
              handlelength=.9, borderpad=.1, labelspacing=.2)

    ax = panel(axes[1], 'b', 'Available residual glucagon stores')
    content = cohort[np.isfinite(cohort.ln_content) & (cohort.content > 0)].copy()
    if len(content) != 38:
        raise ValueError('Unexpected content-matched cohort')
    for group, color, label in [('control', CONTROL, 'Control'), ('T2D', T2D, 'T2D')]:
        subset = content[content.group == group]
        ax.scatter((subset.hba1c-2.15)*10.929, subset.content, s=17, color=color,
                   edgecolors='white', linewidths=.35, alpha=.85, label=f'{label} ({len(subset)})')
    ax.set(yscale='log', xlabel='HbA1c (mmol/mol)', ylabel='Residual content (pg/islet)')
    limits = ax.get_ylim()
    ax.set_yticks([300, 1000, 3000], ['300', '1,000', '3,000'])
    ax.set_ylim(limits)
    ax.legend(frameon=False, fontsize=6.0, loc='upper right', handletextpad=.2,
              labelspacing=.18, borderpad=.1)

    specifications = [
        ('c', 'Content: matched samples',
         [('all content matched clinical', 'log_aa_increment'), ('all content adjusted', 'log_aa_increment'),
          ('T2D content matched clinical', 'log_aa_increment'), ('T2D content adjusted', 'log_aa_increment')],
         ['All: clinical', 'All: + content', 'T2D: clinical', 'T2D: + content']),
        ('d', 'Preparation-quality adjustment',
         [('all quality matched clinical', 'log_aa_increment'), ('all quality adjusted', 'log_aa_increment'),
          ('T2D quality matched clinical', 'log_aa_increment'), ('T2D quality adjusted', 'log_aa_increment')],
         ['All: clinical', 'All: + quality', 'T2D: clinical', 'T2D: + quality']),
        ('e', 'α-cell composition adjustment',
         [('all alpha composition matched clinical', 'log_aa_increment'), ('all alpha composition adjusted', 'log_aa_increment'),
          ('T2D alpha composition matched clinical', 'log_aa_increment'), ('T2D alpha composition adjusted', 'log_aa_increment')],
         ['All: clinical', 'All: + α fraction', 'T2D: clinical', 'T2D: + α fraction']),
    ]
    panel_sources = {
        'a': _spec(['retained_analyses/tables/T02_primary_and_matched_sensitivities.tsv'],
                   'Model-specific full and T2D analysis n, stacked by diagnostic group; bars are overlapping samples, not a flow diagram.',
                   total_n=total.tolist(), t2d_n=diabetes.tolist()),
        'b': _spec(['retained_analyses/evidence/donor_features_and_manifest.tsv'],
                   'Descriptive scatter of post-perifusion residual stores versus HbA1c; logarithmic content axis; no fitted association line.',
                   n=len(content), t2d_n=int(content.group.eq('T2D').sum()), unit='pg/islet'),
    }
    for position, (letter, title, selections, labels) in zip([2, 3, 4], specifications):
        ax = panel(axes[position], letter, title)
        selected = _rows(table, selections)
        forest(ax, selected, labels, SLOPE_LABEL, colors=[CONTROL, CONTROL, T2D, T2D])
        ax.tick_params(axis='y', labelsize=6.3)

        full_n, t2d_n = int(selected.iloc[0].n), int(selected.iloc[2].n)
        ax.text(.02, .02, f'All n={full_n}; T2D n={t2d_n}', transform=ax.transAxes,
                va='bottom', ha='left', fontsize=5.9, color='#697582')
        panel_sources[letter] = _spec(['retained_analyses/tables/T02_primary_and_matched_sensitivities.tsv'],
                                      'Matched-sample clinical and additionally adjusted AA slopes; HC3 95% intervals.',
                                      rows=[dict(analysis=a, outcome=o) for a, o in selections],
                                      n=selected.n.astype(int).tolist(), interval='HC3 95% CI')

    ax = panel(axes[5], 'f', 'Disjoint late-output component')
    indicators = ['log_IBMX', 'log_wash', 'log_KCl']
    for shift, name, color, label in [(-.16, 'full', CONTROL, 'All'), (.16, 'T2D', T2D, 'T2D')]:
        subset = loadings[loadings['sample'] == name].set_index('indicator').loc[indicators]
        ax.bar(np.arange(3)+shift, subset.loading, width=.28, color=color,
               label=f'{label}: {100*subset.variance_fraction.iloc[0]:.1f}%', edgecolor='white', linewidth=.4)
    ax.set_xticks(range(3), ['IBMX', 'Wash', 'KCl'])
    ax.set(ylim=(0, .79), ylabel='Principal-component loading')
    ax.legend(frameon=False, fontsize=6.0, loc='upper right', labelspacing=.2,
              handlelength=.8, borderpad=.1, title='Variance explained')
    panel_sources['f'] = _spec(['retained_analyses/evidence/topic1_component_loadings.tsv'],
                               'Three disjoint late-output indicator loadings, separately estimated in full and T2D cohorts; legend reports captured indicator variance.')

    ax = panel(axes[6], 'g', 'Adjustment for disjoint late output')
    late_selections = [('full clinical', 'log_aa_increment'), ('full clinical + late output', 'log_aa_increment'),
                       ('T2D clinical', 'log_aa_increment'), ('T2D clinical + late output', 'log_aa_increment')]
    forest(ax, _rows(late, late_selections), ['All: clinical', 'All: + late', 'T2D: clinical', 'T2D: + late'],
           SLOPE_LABEL, colors=[CONTROL, CONTROL, T2D, T2D])
    ax.tick_params(axis='y', labelsize=6.3)
    panel_sources['g'] = _spec(['retained_analyses/evidence/topic1_shared_output_models.tsv'],
                               'AA HbA1c slope with and without the specified disjoint late-output component; conditional sensitivity, not a mediated fraction.',
                               rows=[dict(analysis=a, outcome=o) for a, o in late_selections], interval='HC3 95% CI')

    ax = panel(axes[7], 'h', 'Direct AA–KCl difference')
    specificity = [('full clinical', 'log_aa_minus_kcl'), ('T2D clinical', 'log_aa_minus_kcl')]
    selected = _rows(severity, specificity)
    forest(ax, selected, ['All (112)', 'T2D (43)'], SLOPE_LABEL, colors=[CONTROL, T2D])
    panel_sources['h'] = _spec(['retained_analyses/evidence/content_and_severity_models.tsv'],
                               'Direct paired AA-minus-KCl HbA1c slope; zero-crossing intervals do not establish nutrient specificity.',
                               rows=[dict(analysis=a, outcome=o) for a, o in specificity],
                               p_values=selected.p.astype(float).tolist(), interval='HC3 95% CI')

    ax = panel(axes[8], 'i', 'AA and KCl associations')
    associations = [('full clinical', 'log_aa_increment'), ('full clinical', 'log_kcl_increment'),
                    ('T2D clinical', 'log_aa_increment'), ('T2D clinical', 'log_kcl_increment')]
    forest(ax, _rows(severity, associations), ['All: AA', 'All: KCl', 'T2D: AA', 'T2D: KCl'],
           SLOPE_LABEL, colors=[CONTROL, CONTROL, T2D, T2D])
    ax.tick_params(axis='y', labelsize=6.3)
    panel_sources['i'] = _spec(['retained_analyses/evidence/content_and_severity_models.tsv'],
                               'Separate AA-minus-basal and KCl-minus-preceding-wash associations; their difference is tested directly in panel h.',
                               rows=[dict(analysis=a, outcome=o) for a, o in associations], interval='HC3 95% CI')
    ctx.save(fig, 'Figure3', panel_sources=panel_sources)


def build(ctx: Context):
    build_fig1(ctx)
    build_fig3(ctx)
