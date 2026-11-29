# -*- coding: utf-8 -*-
"""Figura de Resultados: mapa perda de PIC × reorganização (p).
A: ΔF; B: pico — efeito pareado (condição − jovem), média de 10 sementes, unidades com limiar >= 5% MVC.
Valores da tabela de resumo (resultados_v2/RESUMO_POOL20.md, "Mapa PIC × reorganização"); o número entre
parênteses é a força máxima (% MVC); * = força fora de 19–22% MVC.  Uso: python fig_mapa.py
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker

AQUI = Path(__file__).resolve().parent
DOSES = ['−10%', '−14%', '−20%', '−30%']
PS = ['0,30', '0,50', '0,60']
DF = np.array([[-0.92, -0.63, -0.41], [-1.71, -1.12, -0.94], [-1.86, -1.66, -1.49], [-3.07, -2.25, -2.04]])
PICO = np.array([[-1.47, -0.16, 1.17], [-0.86, -0.62, 0.65], [-2.47, -0.34, 0.30], [-2.01, -1.35, -0.24]])
FORCA = np.array([[18.5, 20.9, 21.3], [25.0, 20.4, 22.2], [20.4, 22.3, 21.5], [26.0, 20.6, 21.7]])
GUO = dict(dF=-1.25, pico=-0.28)

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'mathtext.fontset': 'dejavusans'})
fig, axs = plt.subplots(1, 2, figsize=(6.3, 3.6), layout='constrained')
for ax, M, k, tit, letra in ((axs[0], DF, 'dF', r'$\Delta F$ (pps): idoso − jovem', 'A'),
                             (axs[1], PICO, 'pico', 'Pico (pps): idoso − jovem', 'B')):
    lim = np.abs(M).max()
    im = ax.imshow(M, cmap='RdBu', vmin=-lim, vmax=lim, aspect='auto')
    for i in range(4):
        for j in range(3):
            fora = not (19 <= FORCA[i, j] <= 22.5)
            cor = 'white' if abs(M[i, j]) > 0.6 * lim else '#1f2933'
            ax.text(j, i - 0.15, f'{M[i, j]:+.2f}'.replace('.', ',').replace('-', '−'), ha='center', va='center', fontsize=10,
                    fontweight='bold', color=cor)
            ax.text(j, i + 0.2, f'({FORCA[i, j]:.0f}%{"*" if fora else ""})', ha='center', va='center',
                    fontsize=9, color=cor)
    ax.set_xticks(range(3)); ax.set_xticklabels(PS); ax.set_xlabel('Expoente $p$')
    ax.set_yticks(range(4)); ax.set_yticklabels(DOSES); ax.set_ylabel('Perda de PIC')
    ax.set_title(f'{tit}\nGuo: {GUO[k]:+.2f}'.replace('.', ',').replace('-', '−'), fontsize=9)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.ax.tick_params(labelsize=9); cb.ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'.replace('.', ',').replace('-', '−')))
    ax.text(-0.32, 1.06, letra, transform=ax.transAxes, fontweight='bold', fontsize=11, va='bottom')
for ext in ('pdf', 'png'):
    fig.savefig(AQUI / f'fig_mapa.{ext}', dpi=300)
r = lambda M, ax: np.ptp(M, axis=ax).mean()
print('ΔF: amplitude média ao variar a dose %.2f | ao variar p %.2f' % (r(DF, 0), r(DF, 1)))
print('pico: amplitude média ao variar a dose %.2f | ao variar p %.2f' % (r(PICO, 0), r(PICO, 1)))
