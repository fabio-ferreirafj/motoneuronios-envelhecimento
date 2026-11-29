# -*- coding: utf-8 -*-
"""Figura de Resultados: mecanismos alternativos isolados (PIC intacta) × perda de PIC com reorganização parcial.
Efeito pareado (condição − jovem, média ± EP de 10 sementes) no ΔF (A), no pico (B) e no limiar (C).
Barra: corte de 5% MVC (principal); marcadores: cortes de 0% (○) e 8% (△). Linha cinza: Guo et al. (2024).
Lê resultados_v2/efeitos_todos_cortes.csv (gerado por tabela_efeitos.py).
Uso: python fig_alternativas.py <caminho do efeitos_todos_cortes.csv>
"""
from pathlib import Path
import csv, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker

AQUI = Path(__file__).resolve().parent
CSV = Path(sys.argv[1]) if len(sys.argv) > 1 else AQUI.parent / 'resultados_v2' / 'efeitos_todos_cortes.csv'
COND = [('PIC_0.86_p0.50', 'PIC −14%\n+ reorg. (p 0,5)'), ('vl20__H3_1', 'H3: inibição\nβ 0,75→1,0'),
        ('vl20__H2b_1.25', 'H2b: AHP\n×1,25'), ('vl20__H2a_1.5', 'H2a: K lenta\n×1,5'),
        ('vl20__C_0.5', 'C: entrada\ncomum ×0,5')]
GUO = dict(dF=-1.25, pico=-0.28, RT=0.15)
D = {}
for r in csv.DictReader(open(CSV, encoding='utf-8')):
    D[(r['condicao'], int(float(r['corte_pctMVC'])))] = r
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'mathtext.fontset': 'dejavusans', 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.linewidth': 0.7})
AZUL, LARANJA, CINZA, TINTA = '#2a78d6', '#d9622b', '#9aa5b1', '#1f2933'
fig, axs = plt.subplots(1, 3, figsize=(6.3, 3.6), sharey=True, layout='constrained')
rot = dict(dF=r'$\Delta F$ (pps)', pico='Pico (pps)', RT='Limiar (% MVC)')
ys = list(range(len(COND)))[::-1]
for ax, k, letra in zip(axs, ('dF', 'pico', 'RT'), 'ABC'):
    ax.axvline(0, color=TINTA, lw=0.6)
    ax.axvline(GUO[k], color=CINZA, lw=5, alpha=0.5, label='Guo (idosos − jovens)')
    for y, (c, _) in zip(ys, COND):
        r = D[(c, 5)]; cor = LARANJA if c.startswith('PIC') else AZUL
        ax.barh(y, float(r[f'd_{k}']), xerr=float(r[f'ep_{k}']), color=cor, height=0.6,
                error_kw=dict(lw=0.8, capsize=2))
        for L, m in ((0, 'o'), (8, '^')):
            ax.plot(float(D[(c, L)][f'd_{k}']), y, m, mfc='white', mec=TINTA, ms=4.5, mew=0.7,
                    label=f'corte {L}%' if y == ys[0] else None)
    ax.set_title(rot[k], fontsize=9); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'.replace('.', ',').replace('-', '−'))); ax.tick_params(labelsize=9)
    ax.text(-0.08 if k != 'dF' else -0.9, 1.04, letra, transform=ax.transAxes, fontweight='bold', fontsize=11)
axs[0].set_yticks(ys); axs[0].set_yticklabels([n for _, n in COND], fontsize=9)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='outside lower center', ncol=3, frameon=False, fontsize=9)
for ext in ('pdf', 'png'):
    fig.savefig(AQUI / f'fig_alternativas.{ext}', dpi=300)
print('ok')
