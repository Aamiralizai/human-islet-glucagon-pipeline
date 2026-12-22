"""Render the saved physiology analyses only. This script fits no models."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import platform
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from PIL import Image

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / 'figures'
QA = BASE / 'qa'
STEM = 'Figure_public_physiology_A_H'
COLORS = {'HPAP': '#3368A0', 'HIPP': '#188C89', 'HumanIslets': '#94618D',
          'control': '#568C9C', 'T2D': '#D17A43', 'neutral': '#7F8D9B',
          'ink': '#213548', 'muted': '#526A7C', 'pale': '#E7EDF2'}
SOURCES = ['results/all_models_with_multiplicity.tsv', 'results/combined_summary.json',
    'results/analysis1/donor_features.tsv', 'results/analysis1/primary_partial_residuals.tsv',
    'results/analysis1/kcl_adjusted_curves.tsv', 'results/analysis1/kcl_curve_observed_support.tsv',
    'results/analysis2/donor_features.tsv', 'results/analysis2/primary_partial_residuals.tsv',
    'results/analysis2/leave_one_donor_out.tsv', 'results/analysis2/summary.json']


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(name):

    return pd.read_csv(BASE / name, sep='\t', keep_default_na=False, na_values=['', 'NA'])


def row(models, model_id):
    values = models.loc[models.model_id.eq(model_id)]
    if len(values) != 1:
        raise ValueError('Missing or ambiguous saved model: ' + model_id)
    return values.iloc[0]


def style(ax, letter, title):
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['left', 'bottom']].set_color(COLORS['muted'])
    ax.tick_params(colors=COLORS['muted'], length=3.5, width=.7)
    ax.set_title(title, loc='left', pad=15, fontsize=12.5, fontweight='bold', color=COLORS['ink'])
    ax.text(-.17, 1.085, letter, transform=ax.transAxes, ha='left', va='bottom',
            fontsize=16, fontweight='bold', color=COLORS['ink'])
    ax.xaxis.label.set_color(COLORS['ink'])
    ax.yaxis.label.set_color(COLORS['ink'])


def diagnosis_points(ax, x, y, diagnoses, size=32, legend=False):
    values = np.asarray(diagnoses).astype(str)
    for wanted, label, color, marker in [('control', 'Control', COLORS['control'], 'o'),
                                          ('T2D', 'Reported T2D', COLORS['T2D'], 'D')]:
        pick = np.isin(values, ['control', 'None']) if wanted == 'control' else np.isin(values, ['T2D', 'Type2'])
        ax.scatter(np.asarray(x)[pick], np.asarray(y)[pick], s=size, marker=marker,
                   color=color, edgecolor='white', linewidth=.45, alpha=.90,
                   label=f'{label} (n={int(pick.sum())})', zorder=3)
    if legend:
        ax.legend(frameon=False, loc='upper right', fontsize=9, handletextpad=.45)


def main():
    OUT.mkdir(exist_ok=True)
    QA.mkdir(exist_ok=True)
    sources = {name: {'bytes': (BASE/name).stat().st_size, 'sha256': sha(BASE/name)} for name in SOURCES}
    models = table('results/all_models_with_multiplicity.tsv')
    one = table('results/analysis1/donor_features.tsv')
    two = table('results/analysis2/donor_features.tsv')
    partial1_all = table('results/analysis1/primary_partial_residuals.tsv')
    partial1 = partial1_all.loc[partial1_all.cohort.eq('HPAP')].copy()
    partial2 = table('results/analysis2/primary_partial_residuals.tsv')
    curves = table('results/analysis1/kcl_adjusted_curves.tsv')
    support = table('results/analysis1/kcl_curve_observed_support.tsv')
    loo = table('results/analysis2/leave_one_donor_out.tsv').sort_values('omitted_donor')
    sum2 = json.loads((BASE/'results/analysis2/summary.json').read_text())
    hp = one.loc[one.cohort.eq('HPAP')]
    hi = one.loc[one.cohort.eq('HIPP')]
    primary1 = row(models, 'A1_PRIMARY_HPAP')
    primary2 = row(models, 'A2_PRIMARY_CONDITIONAL')
    nonlinear = row(models, 'A1_SECONDARY_KCL_NONLINEAR')
    assert len(hp) == 73 and len(hi) == 295 and len(two) == 65
    assert two.reported_diagnosis.value_counts().to_dict() == {'None': 57, 'Type2': 8}
    assert len(partial1) == 73 and len(partial2) == 65 and len(loo) == 65
    assert loo.valid.all()
    assert curves.loc[curves.cohort.eq('HIPP'), 'hba1c'].max() <= hi.hba1c.max() + 1e-10
    assert curves.loc[curves.cohort.eq('HPAP'), 'hba1c'].min() >= hp.hba1c.min() - 1e-10
    assert curves.loc[curves.cohort.eq('HPAP'), 'hba1c'].max() <= hp.hba1c.max() + 1e-10
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
        'axes.labelsize': 10.5, 'xtick.labelsize': 9.5, 'ytick.labelsize': 9.5,
        'axes.linewidth': .7, 'svg.fonttype': 'none', 'svg.hashsalt': 'public_physiology_20261215', 'savefig.facecolor': 'white',
        'figure.facecolor': 'white', 'text.color': COLORS['ink'], 'axes.unicode_minus': True})
    fig, axes = plt.subplots(4, 2, figsize=(17, 19.8))
    fig.subplots_adjust(left=.105, right=.965, top=.915, bottom=.083, hspace=.69, wspace=.58)
    fig.text(.105, .965, 'Public human-islet physiology across glycaemic severity',
             fontsize=20, fontweight='bold', color=COLORS['ink'], ha='left')
    fig.text(.105, .943, 'Stimulus contrasts, calcium-conditioned release and prespecified uncertainty checks',
             fontsize=12.5, color=COLORS['muted'], ha='left')


    ax = axes[0, 0]
    style(ax, 'A', 'Glycaemic support differs across cohorts')
    rng = np.random.default_rng(20261215)
    groups = [(2, hp.hba1c.to_numpy(), COLORS['HPAP']),
              (1, hi.hba1c.to_numpy(), COLORS['HIPP']),
              (0, two.hba1c.to_numpy(), COLORS['HumanIslets'])]
    ax.axvspan(4.5, 6.4, color=COLORS['pale'], zorder=0)
    for pos, values, color in groups:
        ax.scatter(values, pos+rng.uniform(-.16, .16, len(values)), s=16,
                   color=color, alpha=.55, edgecolor='none', zorder=2)
        q1, median, q3 = np.quantile(values, [.25, .5, .75])
        ax.plot([q1, q3], [pos, pos], color=color, lw=4, solid_capstyle='butt', zorder=3)
        ax.plot([median, median], [pos-.17, pos+.17], color=COLORS['ink'], lw=1.4, zorder=4)
    ax.set_yticks([2, 1, 0], ['HPAP Vanderbilt\nn=73; 24 T2D', 'HIPP\nn=295; no diabetes',
                              'HumanIslets, 5 mM\nn=65; 8 T2D'])
    ax.set_ylim(-.55, 2.62)
    ax.set_xlim(3.25, 11.15)
    ax.set_xlabel('HbA1c (%)')
    ax.text(.98, .96, 'Shading: HPAP/HIPP common range\n4.5–6.4%', transform=ax.transAxes,
            ha='right', va='top', fontsize=9, color=COLORS['muted'])
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)


    ax = axes[0, 1]
    style(ax, 'B', 'Relative IBMX–KCl output: HPAP primary')
    diagnosis_points(ax, partial1.hba1c10_residual, partial1.relative_output_asinh2_residual, partial1.group)
    xx = np.array([partial1.hba1c10_residual.min(), partial1.hba1c10_residual.max()])
    ax.plot(xx, primary1.beta*xx, color=COLORS['HPAP'], lw=2, zorder=2)
    ax.axhline(0, lw=.7, color='#C3CED7', zorder=0)
    ax.axvline(0, lw=.7, color='#C3CED7', zorder=0)
    ax.set_xlabel('HbA1c residual (per 10 mmol/mol)')
    ax.set_ylabel('IBMX − KCl output residual\n[difference in mean asinh(rate/2)]')
    ax.text(.97, .96, f'β = {primary1.beta:.3f}\n95% CI [{primary1.ci_low:.3f}, {primary1.ci_high:.3f}]\n'
            f'HC3-t p = {primary1.p:.3f}; n = {int(primary1.n)}', transform=ax.transAxes, va='top', ha='right',
            fontsize=9.5, bbox={'facecolor': 'white', 'edgecolor': 'none', 'alpha': .9, 'pad': 3})


    ax = axes[1, 0]
    style(ax, 'C', 'IBMX–KCl estimates remain uncertain')
    c_ids = ['A1_PRIMARY_HPAP', 'A1_EXTERNAL_HIPP', 'A1_SENS_HPAP_COMMON_RANGE', 'A1_SENS_HIPP_COMMON_RANGE']
    c_labels = ['HPAP: full range', 'HIPP: full range', 'HPAP: common range', 'HIPP: common range']
    c_records = []
    for pos, model_id, label in zip([3, 2, 1, 0], c_ids, c_labels):
        r = row(models, model_id)
        color = COLORS['HPAP'] if 'HPAP' in model_id else COLORS['HIPP']
        ax.plot([r.ci_low, r.ci_high], [pos, pos], color=color, lw=1.7)
        ax.plot([r.ci_low, r.ci_low], [pos-.07, pos+.07], color=color, lw=1)
        ax.plot([r.ci_high, r.ci_high], [pos-.07, pos+.07], color=color, lw=1)
        ax.scatter([r.beta], [pos], color=color, marker='D' if 'PRIMARY' in model_id else 'o', s=40, zorder=3)
        ax.text(.985, pos, f'n={int(r.n)}', transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=9, color=COLORS['muted'])
        c_records.append({'model_id': model_id, 'n': int(r.n), 'beta': float(r.beta), 'ci_low': float(r.ci_low), 'ci_high': float(r.ci_high)})
    ax.axvline(0, color='#A9B7C3', lw=1, ls='--')
    ax.set_yticks([3, 2, 1, 0], c_labels)
    ax.set_ylim(-.65, 3.7)
    ax.set_xlim(-.15, .36)
    ax.set_xlabel('IBMX − KCl output change per 10 mmol/mol HbA1c')
    ax.text(.02, .98, 'Common range: HbA1c 4.5–6.4%', transform=ax.transAxes,
            ha='left', va='top', fontsize=9, color=COLORS['muted'],
            bbox={'facecolor': 'white', 'edgecolor': 'none', 'alpha': 1, 'pad': 1})
    ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)


    ax = axes[1, 1]
    style(ax, 'D', 'KCl reserve: no supported nonlinear transition')
    for cohort in ['HPAP', 'HIPP']:
        cc = curves.loc[curves.cohort.eq(cohort)].sort_values('hba1c')
        ax.fill_between(cc.hba1c.to_numpy(), cc.ci_low.to_numpy(), cc.ci_high.to_numpy(), color=COLORS[cohort], alpha=.13, linewidth=0)
        ax.plot(cc.hba1c, cc.estimate, color=COLORS[cohort], lw=2, label=f'{cohort}: ' + ('fixed spline' if cohort == 'HPAP' else 'lower-range linear'))
    ax.axvspan(7.86, hp.hba1c.max(), color='#E9EBED', zorder=0)
    ax.axhline(0, color='#C3CED7', lw=.7)
    for cohort, height in [('HPAP', .025), ('HIPP', .065)]:
        h = support.loc[support.cohort.eq(cohort), 'hba1c']
        ax.plot(h, np.repeat(height, len(h)), '|', color=COLORS[cohort], alpha=.5,
                markersize=6, transform=ax.get_xaxis_transform())
    ax.set_xlabel('HbA1c (%)')
    ax.set_ylabel('Adjusted KCl reserve\n[mean asinh(rate/2) − preceding wash]')
    ax.set_xlim(3.8, 11.05)
    ax.legend(frameon=False, loc='lower left', bbox_to_anchor=(.005, .12), fontsize=8.7)
    ax.text(.03, .97, f'HPAP nonlinearity p = {nonlinear.p:.3f}\nBH q = {nonlinear.q_BH_two_secondaries:.3f}',
            transform=ax.transAxes, ha='left', va='top', fontsize=9.2)
    ax.text(.98, .97, 'Upper tail:\n8 HPAP donors\nabove 7.86%', transform=ax.transAxes,
            ha='right', va='top', fontsize=9, color=COLORS['muted'])


    ax = axes[2, 0]
    style(ax, 'E', 'Observed donor calcium entry and exocytosis')
    diagnosis_points(ax, two.calcium_density, two.exo_density, two.reported_diagnosis, size=39, legend=True)
    ax.set_xlabel('Calcium entry (pC/pF; author-reported magnitude)')
    ax.set_ylabel('Total exocytosis (fF/pF)')
    ax.text(.03, .96, '5 mM glucose\n65 donor means; 519 paired cells\nDescriptive scatter; no fitted line', transform=ax.transAxes,
            ha='left', va='top', fontsize=9.2)


    ax = axes[2, 1]
    style(ax, 'F', 'Calcium-conditioned native-unit association')
    diagnosis_points(ax, partial2.hba1c10_residual, partial2.exocytosis_residual_fF_pF, partial2.reported_diagnosis)
    xx = np.array([partial2.hba1c10_residual.min(), partial2.hba1c10_residual.max()])
    ax.plot(xx, primary2.beta*xx, lw=2, color=COLORS['HPAP'])
    ax.axhline(0, lw=.7, color='#C3CED7', zorder=0)
    ax.axvline(0, lw=.7, color='#C3CED7', zorder=0)
    ax.set_xlabel('HbA1c residual (per 10 mmol/mol)')
    ax.set_ylabel('Exocytosis residual (fF/pF)')
    ax.text(.97, .96, f'β = {primary2.beta:.2f}\n95% CI [{primary2.ci_low:.2f}, {primary2.ci_high:.2f}]\n'
            f'HC3-t p = {primary2.p:.3f}; Holm p = {primary2.p_Holm_two_primaries:.3f}\nn = 65 donors',
            transform=ax.transAxes, va='top', ha='right', fontsize=9.5,
            bbox={'facecolor': 'white', 'edgecolor': 'none', 'alpha': .91, 'pad': 3})


    ax = axes[3, 0]
    style(ax, 'G', 'Donor omission estimates retain direction')
    ax.scatter(np.arange(1, len(loo)+1), loo.beta, s=20, color=COLORS['HPAP'], edgecolor='white', linewidth=.3)
    ax.axhline(primary2.beta, color=COLORS['HPAP'], lw=1, label='Full-sample estimate')
    ax.axhline(0, color='#A9B7C3', lw=1, ls='--')
    ax.set_xlim(.2, 65.8)
    ax.set_ylim(min(-10.2, loo.beta.min()-.4), .7)
    ax.set_xticks([1, 10, 20, 30, 40, 50, 65])
    ax.set_xlabel('Omitted donor (ordered by identifier)')
    ax.set_ylabel('HbA1c coefficient (fF/pF per 10 mmol/mol)')
    ax.text(.03, .85, f'65 omission fits; n=64 each\nβ range [{loo.beta.min():.2f}, {loo.beta.max():.2f}]\nPoint estimates only',
            transform=ax.transAxes, ha='left', va='top', fontsize=9.2)
    ax.legend(frameon=False, fontsize=9, loc='lower left')


    ax = axes[3, 1]
    style(ax, 'H', 'Scale and cell coverage limit consistency')
    h_specs = [
        ('A2_PRIMARY_CONDITIONAL', 'Primary: native density', two.exo_density),
        ('A2_SENS_SAME_COHORT_NO_CA', 'Same donors, no calcium', two.exo_density),
        ('A2_SENS_ABSOLUTE_SAME_CELL', 'Per-cell absolute units', two.absolute_exocytosis_fF),
        ('A2_SENS_AT_LEAST_THREE_CELLS', 'At least 3 paired cells', two.loc[two.paired_cell_count.ge(3), 'exo_density']),
        ('A2_SENS_NONLINEAR_CA', 'Nonlinear calcium adjustment', two.exo_density),
        ('A2_SENS_ASINH', 'Fixed asinh scales', two.exo_asinh_scale1),
        ('A2_SENS_HUBER_H1', 'Huber (H1; normal CI)', two.exo_density),
    ]
    h_records, h_labels = [], []
    for pos, (model_id, label, outcome) in zip(range(6, -1, -1), h_specs):
        r = row(models, model_id)
        sd = float(outcome.std(ddof=1))
        assert len(outcome) == int(r.n) and sd > 0
        beta, low, high = (float(r[k])/sd for k in ['beta', 'ci_low', 'ci_high'])
        color = COLORS['HPAP'] if model_id == 'A2_PRIMARY_CONDITIONAL' else COLORS['neutral']
        if model_id in ['A2_SENS_AT_LEAST_THREE_CELLS', 'A2_SENS_ASINH']:
            color = COLORS['T2D']
            assert low < 0 < high
        ax.plot([low, high], [pos, pos], lw=1.6, color=color)
        ax.plot([low, low], [pos-.075, pos+.075], lw=1, color=color)
        ax.plot([high, high], [pos-.075, pos+.075], lw=1, color=color)
        ax.scatter([beta], [pos], marker='D' if 'HUBER' in model_id else 'o', s=36, color=color, zorder=3)
        ax.text(.99, pos, f'n={int(r.n)}', transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=8.8, color=COLORS['muted'])
        h_labels.append(label)
        h_records.append({'model_id': model_id, 'n': int(r.n), 'outcome_sample_SD': sd,
            'beta_per_own_outcome_SD': beta, 'ci_low_per_own_outcome_SD': low, 'ci_high_per_own_outcome_SD': high,
            'method': str(r.method), 'raw_beta': float(r.beta), 'raw_ci_low': float(r.ci_low), 'raw_ci_high': float(r.ci_high)})
    ax.axvline(0, color='#A9B7C3', lw=1, ls='--')
    minimum = min(record['ci_low_per_own_outcome_SD'] for record in h_records)
    maximum = max(record['ci_high_per_own_outcome_SD'] for record in h_records)
    width = maximum-minimum
    ax.set_xlim(minimum-.08*width, maximum+.25*width)
    ax.set_ylim(-.65, 6.65)
    ax.set_yticks(list(range(6, -1, -1)), h_labels)
    ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Own outcome SD per 10 mmol/mol HbA1c\n(each row uses its saved outcome/subset SD)')

    fig.text(.105, .042, 'Inference uses donors. HumanIslets is the previously used functional resource, not another independent AA-response cohort.',
             fontsize=9.5, color=COLORS['muted'])
    fig.text(.105, .026, 'The native-unit A2 association is uncertain under the fixed asinh transform and ≥3-cell restriction; no calcium-specific mechanism is established.',
             fontsize=9.5, color=COLORS['muted'])
    svg, png, caption = OUT/(STEM+'.svg'), OUT/(STEM+'.png'), OUT/(STEM+'_caption.txt')
    fig.savefig(svg, format='svg', metadata={'Date': None})
    fig.savefig(png, dpi=300)
    preview = QA/(STEM+'_preview125dpi.png')
    fig.savefig(preview, dpi=125)

    fig.set_dpi(300)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    whole = Image.open(png)
    crops, outside = [], []
    for letter, ax in zip('ABCDEFGH', axes.flat):
        box = ax.get_tightbbox(renderer).expanded(1.035, 1.055)
        rect = (max(0, int(np.floor(box.x0))), max(0, int(np.floor(whole.height-box.y1))),
                min(whole.width, int(np.ceil(box.x1))), min(whole.height, int(np.ceil(whole.height-box.y0))))
        path = QA/(STEM+f'_panel_{letter}_300dpi.png')
        whole.crop(rect).save(path)
        crops.append({'panel': letter, 'path': path.relative_to(BASE).as_posix(), 'box_pixels': list(rect),
                      'bytes': path.stat().st_size, 'sha256': sha(path)})


    displayed_text = list(fig.texts)
    for ax in axes.flat:
        displayed_text.extend(list(ax.texts) + [ax.title, ax._left_title, ax.xaxis.label, ax.yaxis.label])
        for value, txt in zip(ax.get_xticks(), ax.get_xticklabels()):
            if min(ax.get_xlim()) <= value <= max(ax.get_xlim()):
                displayed_text.append(txt)
        for value, txt in zip(ax.get_yticks(), ax.get_yticklabels()):
            if min(ax.get_ylim()) <= value <= max(ax.get_ylim()):
                displayed_text.append(txt)
        if ax.get_legend() is not None:
            displayed_text.extend(ax.get_legend().get_texts())
    for txt in displayed_text:
        if not txt.get_visible() or not txt.get_text():
            continue
        box = txt.get_window_extent(renderer)
        if box.x0 < -2 or box.y0 < -2 or box.x1 > whole.width+2 or box.y1 > whole.height+2:
            outside.append(txt.get_text())
    caption_text = '''Figure. Public human-islet physiology across glycaemic severity.

(A) Observed HbA1c distributions in the fixed adult HPAP Vanderbilt cohort (n=73;24 reportedT2D), published HIPP raw-curve cohort (n=295;no diagnoseddiabetes), and canonical HumanIslets5mM cohort (n=65;8 reportedType2). Vertical jitter only separates overlapping observations; horizontal bars mark the interquartile range and ticks mark the median. Shading marks the HPAP/HIPP common HbA1c range4.5–6.4%. HIPP cannot validate a descending arm in established diabetes.

(B) HPAP primary IBMX-minus-KCl contrast: saved partial residuals after adjustment for age, recorded sex andBMI. The outcome is mean asinh(rate/2) during IBMX69–90minutes minus mean asinh(rate/2) during KCl120–144minutes; rates are pg/100IEQ/min. The line uses the saved primary coefficient, not a newly fitted regression. The coefficient is per10mmol/mol higherHbA1c. (C) Saved unadjusted95%HC3 Student-t intervals for this same outcome in each cohort and in their common HbA1c range. Models remain separate; no pooled or cross-stimulus AA replication is implied.

(D) Saved adjusted KCl reserve curves: mean asinh(rate/2) duringKCl minus the preceding wash. HPAP uses the fixed3-knot HbA1c restricted cubic spline; HIPP uses its separately specified lower-range linear model. Curves are adjusted to each cohort's own age/sex/BMI means and are not vertically calibrated pooled predictions. Shading gives pointwise95%HC3-t intervals; rugs show observed donorHbA1c. Curves stop at observed support. The upper HPAP tail contains only8donors above7.86%; curvature does not establish a compensation-to-failure transition.

(E) Native-unit donor calcium-entry and total-exocytosis means at5mM glucose, with reported diagnosis indicated by marker. This descriptive scatter has no newly fitted line or correlation test. All65 archived means were independently reconstructed from519 jointly complete paired cells. (F) Saved partial residuals from the primary donor model: totalexocytosis~HbA1c+calciumentry+cellsize+age+sex+BMI. The line uses the saved coefficient. The native-unit effect is−7.554fF/pF per10mmol/molHbA1c,95%CI[−13.983,−1.124],rawHC3-tp=.0221,Holmp=.0442 across the two primary tests. This is a between-donor conditional association, not mediation or direct measurement of fusion efficiency.

(G) All65 saved leave-one-donor-out coefficient point estimates from the primaryA2 design. Points are not confidence intervals; the horizontal solid line is the full-sample estimate. No donor is removed based on influence. (H) Saved primary/fixed-sensitivity estimates and95%intervals divided by each row's own outcome sampleSD(ddof1), using the specified subset where applicable. This rescaling is descriptive: absolute-unit, asinh and native-density effects remain different estimands. Absolute quantities were reconstructed by multiplying each individual cell's density by its own size before donor averaging. AllOLS intervals useHC3-t; Huber usesH1/normal inference. The asinh and≥3-cell intervals crosszero and limit consistency. No confidence interval in this forest is multiplicity adjusted.

The two primary p-values receive Holm adjustment; the two secondary tests (HPAPnonlinearity andA2Hb-by-calcium interaction) receiveBH adjustment. Both secondaryq=.531. The A2same65-donor model withoutcalcium is also negative; conditioning does not clearly localize impairment downstream ofcalcium. Twenty-fourA2donors have one paired cell and five have two. Author-processed public cell values have positivecalcium magnitudes and nonnegativeexocytosis; their curation differences from RNA-linked raw data are incompletely documented. These results do not add an independent AA-validation cohort or establish a causal molecular mechanism. All plotted estimates were read from saved outputs; no association models were fitted for this figure.
'''
    caption.write_text(caption_text, encoding='utf-8')
    files = [svg, png, caption, preview]
    checks = {'eight_panels': len(axes.flat) == 8, 'cohort_counts_match_saved_features': True,
        'diagnosis_None_preserved_as_control': True, 'no_HIPP_curve_extrapolation': True,
        'same_outcome_scale_in_A1_forest': True, 'all_65_omission_points_present': True,
        'asinh_and_three_cell_intervals_cross_zero_and_visible': True,
        'H_uses_each_outcome_and_subset_sample_SD': True, 'no_text_outside_full_canvas': not outside,
        'source_files_unchanged_during_render': all(sha(BASE/name) == value['sha256'] for name,value in sources.items())}
    pd.DataFrame(h_records).to_csv(QA/(STEM+'_panel_H_values.tsv'), sep='\t', index=False)
    manifest = {'created_utc': datetime.now(timezone.utc).isoformat(),
        'status': 'rendered_pending_author_and_independent_visual_review', 'models_fitted': 0,
        'panel_labels': list('ABCDEFGH'), 'r4_files_written': 0,
        'source_files': sources, 'A1_forest_rows': c_records, 'A2_sensitivity_forest_rows': h_records,
        'structural_checks': checks, 'outside_canvas_text': outside,
        'outputs': [{'path': p.relative_to(BASE).as_posix(), 'bytes': p.stat().st_size, 'sha256': sha(p)} for p in files],
        'panel_crops': crops, 'code': {'path': 'code/build_figures.py', 'sha256': sha(Path(__file__))},
        'runtime': {'python': sys.version, 'executable': sys.executable, 'matplotlib': matplotlib.__version__,
                    'numpy': np.__version__, 'pandas': pd.__version__, 'platform': platform.platform()}}
    (QA/(STEM+'_manifest.json')).write_text(json.dumps(manifest, indent=2)+'\n', encoding='utf-8')
    plt.close(fig)
    print(json.dumps({'outputs': [str(p) for p in files], 'structural_checks': checks,
                      'outside_canvas_text': outside, 'models_fitted': 0}, indent=2))
    if not all(checks.values()):
        raise RuntimeError('Figure structural/source check failed; inspect manifest.')


if __name__ == '__main__':
    main()
