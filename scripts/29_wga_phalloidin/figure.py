"""Supplementary figure for the WGA / phalloidin separation in PERISCOPE (user, 2026-12-30: "再解析で").

Input: wga_vs_phalloidin.py outputs in <out_dir> (gene_effects_<condition>.csv, glycogene_enrichment.csv,
jump_sign_concordance.csv).
Panels: (A) WGA vs phalloidin per gene, each adjusted for cell area, nucleus area, DAPI and Mito but not for each
other, one plot per condition, glycogenes marked; (B) share of glycogenes above the other genes' 95th percentile for
WGA without and with the phalloidin adjustment and for phalloidin itself; (C) Spearman correlation between the
JUMP-CP AGP effect and the PERISCOPE WGA and phalloidin effects, with 95% confidence intervals from the Fisher z
transform.
Output: <out_dir>/FigureS13_wga_phalloidin.{png,pdf}
Usage: python figure.py <out_dir>
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from figure_style import GRID, INK, INK2, LW_EDGE, LW_ERR, LW_GRID, LW_REF, WIDTH, apply, despine, letter, save

COND = ['A549', 'HeLa_DMEM', 'HeLa_HPLM']
LAB = {'A549': 'A549 (DMEM)', 'HeLa_DMEM': 'HeLa (DMEM)', 'HeLa_HPLM': 'HeLa (HPLM)'}
BLUE, ORANGE = '#2c6fa8', '#d1762a'


def ci_rho(rho, n):
    z, se = np.arctanh(rho), 1 / np.sqrt(n - 3)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)


def main(d):
    d = Path(d)
    apply()
    fig = plt.figure(figsize=(WIDTH, 5.6))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.25, 1.0, 1.0], hspace=0.75, wspace=0.42,
                          left=0.085, right=0.985, top=0.945, bottom=0.085)

    # A: WGA vs phalloidin, every gene
    for i, c in enumerate(COND):
        ax = fig.add_subplot(gs[0, i])
        e = pd.read_csv(d / f'gene_effects_{c}.csv', index_col=0)
        o, g = e[~e.glycogene], e[e.glycogene]
        ax.scatter(o.Phalloidin_z_base, o.WGA_z_base, s=1.0, c=GRID, lw=0, rasterized=True)
        ax.scatter(g.Phalloidin_z_base, g.WGA_z_base, s=3.5, c=BLUE, lw=0)
        rho = e.WGA_z_base.corr(e.Phalloidin_z_base, method='spearman')
        ax.text(0.04, 0.96, f'{LAB[c]}\nρ = {rho:.2f}', transform=ax.transAxes, va='top', ha='left', fontsize=6)
        ax.axhline(0, color=INK2, lw=LW_REF, ls=':')
        ax.axvline(0, color=INK2, lw=LW_REF, ls=':')
        ax.set_xlim(-6, 6)
        ax.set_ylim(-6, 6)
        ax.set_aspect('equal')
        ax.set_xlabel('Phalloidin (z)')
        if i == 0:
            ax.set_ylabel('WGA (z)')
        despine(ax)
    fig.legend(handles=[Line2D([], [], marker='o', ls='', ms=2.6, mfc=BLUE, mec='none', label='Glycogene'),
                        Line2D([], [], marker='o', ls='', ms=2.6, mfc=GRID, mec='none', label='Other gene')],
               loc='upper right', bbox_to_anchor=(0.985, 1.005), frameon=False, ncol=2, handletextpad=0.3,
               columnspacing=1.0)

    # B: enrichment of glycogenes, per channel version
    enr = pd.read_csv(d / 'glycogene_enrichment.csv')
    ax = fig.add_subplot(gs[1, :])
    chans = ['WGA (phalloidin not adjusted)', 'WGA (phalloidin adjusted)', 'Phalloidin']
    cols = [BLUE, BLUE, ORANGE]
    w = 0.26
    for j, (ch, col) in enumerate(zip(chans, cols)):
        s = enr[enr.channel == ch].set_index('condition').loc[COND]
        x = np.arange(len(COND)) + (j - 1) * w
        face = [col if p < 0.05 else 'white' for p in s.binom_p]
        ax.bar(x, s.share_above * 100, w * 0.9, color=face, edgecolor=col, lw=LW_EDGE,
               label=ch.replace('phalloidin', 'phall.'))
        ax.errorbar(x, s.share_above * 100, yerr=[(s.share_above - s.ci_lo) * 100, (s.ci_hi - s.share_above) * 100],
                    fmt='none', ecolor=INK, elinewidth=LW_ERR, capsize=1.5, capthick=LW_ERR)
    ax.axhline(5, color=INK2, lw=LW_REF, ls=':')
    ax.set_xticks(np.arange(len(COND)))
    ax.set_xticklabels([LAB[c] for c in COND])
    ax.set_ylabel('Glycogenes above the other\ngenes’ 95th percentile (%)')
    ax.set_ylim(0, 18)
    ax.yaxis.grid(True, color=GRID, lw=LW_GRID)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc='upper left', handlelength=1.2, handletextpad=0.4)
    despine(ax)

    # C: does the JUMP-CP AGP effect follow WGA or phalloidin?
    conc = pd.read_csv(d / 'jump_sign_concordance.csv')
    ax = fig.add_subplot(gs[2, :])
    for j, (peri, col) in enumerate([('WGA', BLUE), ('Phalloidin', ORANGE)]):
        s = conc[conc.periscope == peri].set_index('condition').loc[COND]
        x = np.arange(len(COND)) + (j - 0.5) * 0.22
        lo, hi = zip(*[ci_rho(r, n) for r, n in zip(s.spearman_rho, s.n)])
        ax.errorbar(x, s.spearman_rho, yerr=[s.spearman_rho - np.array(lo), np.array(hi) - s.spearman_rho],
                    fmt='o', ms=3.2, color=col, ecolor=col, elinewidth=LW_ERR, capsize=1.5, capthick=LW_ERR,
                    mfc=[col if p < 0.05 else 'white' for p in s.spearman_p][0], mec=col, mew=LW_EDGE, label=peri)
        for xi, r, p in zip(x, s.spearman_rho, s.spearman_p):
            ax.plot(xi, r, 'o', ms=3.2, mfc=col if p < 0.05 else 'white', mec=col, mew=LW_EDGE)
    ax.axhline(0, color=INK2, lw=LW_REF, ls=':')
    ax.set_xticks(np.arange(len(COND)))
    ax.set_xticklabels([LAB[c] for c in COND])
    ax.set_xlim(-0.5, len(COND) - 0.5)
    ax.set_ylabel('Spearman ρ with the\nJUMP-CP AGP effect')
    ax.yaxis.grid(True, color=GRID, lw=LW_GRID)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc='upper right', handlelength=1.0, handletextpad=0.3, ncol=2, columnspacing=1.0)
    despine(ax)

    letter(fig, 0.005, 0.995, 'A')
    letter(fig, 0.005, 0.625, 'B')
    letter(fig, 0.005, 0.325, 'C')
    save(fig, str(d / 'FigureS13_wga_phalloidin'))
    print('wrote', d / 'FigureS13_wga_phalloidin.png')


if __name__ == '__main__':
    main(sys.argv[1])
