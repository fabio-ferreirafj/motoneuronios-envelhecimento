# -*- coding: utf-8 -*-
"""Figura de Resultados: perda de PIC sem reorganização (p = 0,30).
Efeito pareado (idoso − jovem; média ± EP de 10 sementes) no ΔF (A) e no pico (B) em função da perda de PIC.
Linha cheia: corte de 5% MVC; linhas finas: cortes de 0% e 8%. Quadrado: controle (p = 0,75, PIC intacta).
Faixa cinza: Guo et al. (2024). Números em A: força máxima (% MVC).
Uso: python fig_dose.py [efeitos_todos_cortes.csv]"""
import matplotlib.pyplot as plt
from comum import *

D = dados()
DOSES = [(10, 'so_PIC_0.9_p0.30'), (14, 'mapa_PIC_0.86_p0.3'), (20, 'so_PIC_0.8_p0.30'), (30, 'so_PIC_0.7_p0.30')]
CTRL = 'controle_reorg_p0.75_sem_PIC'
GUO = dict(dF=(-1.25, 0.11), pico=(-0.28, 0.12))      # meia-largura da faixa só visual (como na versão anterior)
x = [-d for d, _ in DOSES]

fig, axs = plt.subplots(1, 2, figsize=(LARG, 3.3), layout='constrained')
for ax, k, tit, L in ((axs[0], 'dF', r'$\Delta F$ (pps): idoso − jovem', 'A'),
                      (axs[1], 'pico', 'Pico (pps): idoso − jovem', 'B')):
    g, hw = GUO[k]
    ax.axhspan(g - hw, g + hw, color=CINZA, alpha=0.45, lw=0, label='Guo (idosos − jovens)')
    ax.axhline(0, color=TINTA, lw=0.6)
    for corte, ls in ((0, ':'), (8, '--')):
        ax.plot(x, [float(D[(c, corte)][f'd_{k}']) for _, c in DOSES], ls, color=AZUL, alpha=0.7, lw=1.0,
                label=f'corte {corte}%')
    y = [float(D[(c, 5)][f'd_{k}']) for _, c in DOSES]
    e = [float(D[(c, 5)][f'ep_{k}']) for _, c in DOSES]
    ax.errorbar(x, y, yerr=e, color=AZUL, lw=2, marker='o', ms=5, capsize=2, label='corte 5% (principal)')
    ax.errorbar([0], [float(D[(CTRL, 5)][f'd_{k}'])], yerr=[float(D[(CTRL, 5)][f'ep_{k}'])], color=LARANJA,
                marker='s', ms=6, capsize=2, ls='none', label='controle: reorganização\nsem perda de PIC')
    if k == 'dF':
        for xi, yi, (_, c) in zip(x, y, DOSES):
            ax.annotate(f"{float(D[(c, 5)]['forca_pico']):.0f}%", (xi, yi), xytext=(4, 6),
                        textcoords='offset points', fontsize=FS, color='#6b7280')
    ax.set_xticks([0] + x); ax.set_xticklabels(['0', '10', '14', '20', '30'])
    ax.set_xlim(2, -33); ax.set_xlabel('Perda de PIC (%)'); ax.set_title(tit)
    virgula(ax)
    letra(ax, L, x=-0.2)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='outside lower center', ncol=3, frameon=False, columnspacing=1.2, handlelength=1.8)
salvar(fig, 'fig_dose')
print('ok')
