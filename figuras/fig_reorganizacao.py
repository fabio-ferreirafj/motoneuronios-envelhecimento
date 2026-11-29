# -*- coding: utf-8 -*-
"""Figura de Resultados: grau de reorganização da entrada (expoente p) com perda de PIC de 20%.
Efeito pareado (idoso − jovem; média ± EP de 10 sementes) no pico (A), no ΔF (B) e no limiar (C).
Linha cheia: corte de 5% MVC; linhas finas: cortes de 0% e 8%. Losango: dose de Guo (PIC −14%) com p = 0,5.
Faixa cinza: Guo et al. (2024).  Uso: python fig_reorganizacao.py [efeitos_todos_cortes.csv]"""
import matplotlib.pyplot as plt
from comum import *

D = dados()
PS = [(0.30, 'so_PIC_0.8_p0.30'), (0.40, 'PIC_0.8_p0.40'), (0.50, 'PIC_0.8_p0.50'), (0.60, 'PIC_0.8_p0.60'),
      (0.75, 'PIC_0.8_p0.75_ajustado')]
GUOC = 'PIC_0.86_p0.50'
GUO = dict(pico=(-0.28, 0.12), dF=(-1.25, 0.07), RT=(0.15, 0.06))
x = [p for p, _ in PS]

fig, axs = plt.subplots(1, 3, figsize=(LARG, 3.0), layout='constrained')
for ax, k, tit, L in ((axs[0], 'pico', 'Pico (pps)', 'A'), (axs[1], 'dF', r'$\Delta F$ (pps)', 'B'),
                      (axs[2], 'RT', 'Limiar (% MVC)', 'C')):
    g, hw = GUO[k]
    ax.axhspan(g - hw, g + hw, color=CINZA, alpha=0.45, lw=0, label='Guo (idosos − jovens)')
    ax.axhline(0, color=TINTA, lw=0.6)
    for corte, ls in ((0, ':'), (8, '--')):
        ax.plot(x, [float(D[(c, corte)][f'd_{k}']) for _, c in PS], ls, color=AZUL, alpha=0.7, lw=1.0,
                label=f'corte {corte}%')
    ax.errorbar(x, [float(D[(c, 5)][f'd_{k}']) for _, c in PS], yerr=[float(D[(c, 5)][f'ep_{k}']) for _, c in PS],
                color=AZUL, lw=2, marker='o', ms=4.5, capsize=2, label='corte 5% (principal)')
    ax.errorbar([0.5], [float(D[(GUOC, 5)][f'd_{k}'])], yerr=[float(D[(GUOC, 5)][f'ep_{k}'])], color=LARANJA,
                marker='D', ms=5.5, capsize=2, ls='none', label=r'dose de Guo (PIC −14%), $p$ = 0,5')
    ax.set_xticks(x); ax.set_xticklabels(['0,3', '0,4', '0,5', '0,6', '0,75'])
    ax.set_xlabel('Expoente $p$'); ax.set_title(tit)
    virgula(ax)
    letra(ax, L, x=-0.3)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='outside lower center', ncol=3, frameon=False, columnspacing=1.2, handlelength=1.8)
salvar(fig, 'fig_reorganizacao')
print('ok')
