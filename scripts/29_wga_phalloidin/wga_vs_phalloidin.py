"""Ask how much of the JUMP-CP AGP-channel response is WGA rather than phalloidin, using PERISCOPE, where the two
are imaged in separate channels (user, 2026-12-30: "再解析で", after reviewers raised that the JUMP-CP AGP channel
cannot separate WGA from phalloidin).

Input: fetch_periscope.py output (~/research/glyco_cell_painting/data/periscope/<cell>_<plate>.parquet) and the
JUMP-CP knockout effects (17_channel_specificity/CRISPR_main_effects.csv). Conditions as in 24_periscope/
periscope_channels.py: A549 (CP186A-H, N), HeLa DMEM (CP257A, B, D, F, H), HeLa HPLM (CP257J, K, L, N).
Gene value = median over the plates of the condition (nontargeting dropped).

Three questions, in order:
  1. Are WGA and phalloidin separable at all? Spearman and Pearson correlation across all genes, on the raw gene
     medians and on residuals adjusted for cell area, nucleus area, DAPI and Mito (so each lectin channel is NOT
     adjusted for the other). A high correlation would mean the JUMP-CP AGP sum carries little WGA-specific signal.
  2. Do glycogenes move WGA beyond phalloidin? Share of glycogenes whose |z| exceeds the other genes' 95th
     percentile, for WGA without the phalloidin adjustment, for WGA with it, and for phalloidin itself; exact
     binomial test against 5% with Clopper-Pearson 95% CI, as in Figure 1A.
  3. Does the JUMP-CP AGP effect follow PERISCOPE WGA or PERISCOPE phalloidin? For the glycogenes in both datasets:
     2x2 table of sign(JUMP AGP delta) x sign(PERISCOPE z), Fisher exact test, run once against WGA and once
     against phalloidin; plus the Spearman correlation of the same pairs for a threshold-free view.

Outputs: <out_dir>/channel_correlation.csv, glycogene_enrichment.csv, jump_sign_concordance.csv,
gene_effects_<condition>.csv (raw medians and both z versions per gene).
Usage: python wga_vs_phalloidin.py <out_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

D = Path.home() / 'research/glyco_cell_painting/data/periscope'
R = Path.home() / 'research/glyco_cell_painting/results'
COND = {'A549': ('A549', ['CP186A', 'CP186B', 'CP186C', 'CP186D', 'CP186E', 'CP186F', 'CP186G', 'CP186H', 'CP186N']),
        'HeLa_DMEM': ('HeLa', ['CP257A', 'CP257B', 'CP257D', 'CP257F', 'CP257H']),
        'HeLa_HPLM': ('HeLa', ['CP257J', 'CP257K', 'CP257L', 'CP257N'])}
F = {'ConA': 'Cells_Intensity_MeanIntensity_ConA', 'WGA': 'Cells_Intensity_MeanIntensity_WGA',
     'Phalloidin': 'Cells_Intensity_MeanIntensity_Phalloidin', 'DAPI': 'Cells_Intensity_MeanIntensity_DAPI_Painting',
     'Mito': 'Cells_Intensity_MeanIntensity_Mito', 'area': 'Cells_AreaShape_Area', 'nuc_area': 'Nuclei_AreaShape_Area'}
# "base": neither lectin channel adjusted for the other, so WGA and phalloidin can be compared on equal terms.
# "cross": the model of 24_periscope/periscope_channels.py, where WGA is additionally adjusted for phalloidin.
BASE = ['area', 'nuc_area', 'DAPI', 'Mito']
CROSS = {'WGA': BASE + ['Phalloidin'], 'Phalloidin': BASE + ['WGA']}


def resid_z(g, ch, cov):
    X = np.column_stack([np.ones(len(g)), g[cov].to_numpy()])
    beta, *_ = np.linalg.lstsq(X, g[ch].to_numpy(), rcond=None)
    r = g[ch].to_numpy() - X @ beta
    return (r - r.mean()) / r.std(ddof=0)


def gene_effects(cell, plates):
    x = pd.concat([pd.read_parquet(D / f'{cell}_{p}.parquet') for p in plates])
    x = x.rename(columns={'Metadata_Foci_Barcode_MatchedTo_GeneCode': 'gene'})
    x = x[x.gene != 'nontargeting']
    g = x.groupby('gene')[list(F.values())].median().rename(columns={v: k for k, v in F.items()}).dropna()
    out = pd.DataFrame(index=g.index)
    out['WGA_raw'], out['Phalloidin_raw'] = g['WGA'], g['Phalloidin']
    for ch in ['WGA', 'Phalloidin']:
        out[f'{ch}_z_base'] = resid_z(g, ch, BASE)
        out[f'{ch}_z_cross'] = resid_z(g, ch, CROSS[ch])
    return out


def share_above(e, col):
    xg, xo = e.loc[e.glycogene, col].abs(), e.loc[~e.glycogene, col].abs()
    k, n = int((xg > np.percentile(xo, 95)).sum()), len(xg)
    bt = stats.binomtest(k, n, 0.05)
    ci = bt.proportion_ci(confidence_level=0.95, method='exact')
    return dict(n_glyco=n, n_other=len(xo), n_above=k, share_above=k / n, ci_lo=ci.low, ci_hi=ci.high,
                binom_p=bt.pvalue)


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    glyco = set(pd.read_csv(R / '13_jump/nominal_enrichment_infection_filtered/glycoenzonto_term2gene.tsv',
                            sep='\t').gene)
    jump = pd.read_csv(R / '17_channel_specificity/CRISPR_main_effects.csv').set_index('gene')
    corr, enr, conc = [], [], []
    for cond, (cell, plates) in COND.items():
        e = gene_effects(cell, plates)
        e['glycogene'] = e.index.isin(glyco)
        e.to_csv(out / f'gene_effects_{cond}.csv')

        # 1. are the two channels separable?
        for label, a, b in [('raw', 'WGA_raw', 'Phalloidin_raw'), ('adjusted', 'WGA_z_base', 'Phalloidin_z_base')]:
            rho, pr = stats.spearmanr(e[a], e[b])
            r, pp = stats.pearsonr(e[a], e[b])
            corr.append(dict(condition=cond, values=label, n_genes=len(e), spearman_rho=rho, spearman_p=pr,
                             pearson_r=r, pearson_p=pp))

        # 2. do glycogenes move WGA beyond phalloidin?
        for col, lab in [('WGA_z_base', 'WGA (phalloidin not adjusted)'), ('WGA_z_cross', 'WGA (phalloidin adjusted)'),
                         ('Phalloidin_z_base', 'Phalloidin')]:
            enr.append(dict(condition=cond, channel=lab, **share_above(e, col)))

        # 3. does the JUMP-CP AGP effect follow WGA or phalloidin?
        both = e[e.glycogene].join(jump[['WGA_delta', 'WGA_p']], how='inner')
        for col, lab in [('WGA_z_base', 'WGA'), ('Phalloidin_z_base', 'Phalloidin')]:
            t = pd.crosstab(both.WGA_delta > 0, both[col] > 0)
            t = t.reindex(index=[False, True], columns=[False, True], fill_value=0).to_numpy()
            odds, pf = stats.fisher_exact(t)
            rho, pr = stats.spearmanr(both.WGA_delta, both[col])
            conc.append(dict(condition=cond, jump='AGP (WGA+phalloidin)', periscope=lab, n=len(both),
                             both_down=t[0, 0], jump_down_peri_up=t[0, 1], jump_up_peri_down=t[1, 0], both_up=t[1, 1],
                             agree=(t[0, 0] + t[1, 1]) / t.sum(), odds_ratio=odds, fisher_p=pf, spearman_rho=rho,
                             spearman_p=pr))
    corr, enr, conc = pd.DataFrame(corr), pd.DataFrame(enr), pd.DataFrame(conc)
    corr.to_csv(out / 'channel_correlation.csv', index=False)
    enr.to_csv(out / 'glycogene_enrichment.csv', index=False)
    conc.to_csv(out / 'jump_sign_concordance.csv', index=False)
    pd.set_option('display.width', 250)
    print('1. WGA vs phalloidin, all genes\n', corr.round(3).to_string(index=False), sep='')
    print('\n2. glycogenes above the other genes 95th percentile\n', enr.round(3).to_string(index=False), sep='')
    print('\n3. JUMP-CP AGP sign vs PERISCOPE sign, glycogenes in both\n', conc.round(3).to_string(index=False),
          sep='')


if __name__ == '__main__':
    main(sys.argv[1])
