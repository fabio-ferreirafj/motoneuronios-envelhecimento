# -*- coding: utf-8 -*-
"""Estilo comum das figuras de resultados: 6,3 in de largura (largura do texto), letras >= 9 pt, 300 dpi."""
from pathlib import Path
import csv, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

AQUI = Path(__file__).resolve().parent
LARG = 6.3
FS = 9
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': FS, 'axes.titlesize': FS, 'axes.labelsize': FS,
                     'xtick.labelsize': FS, 'ytick.labelsize': FS, 'legend.fontsize': FS,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.7,
                     'mathtext.fontset': 'dejavusans'})
AZUL, LARANJA, CINZA, TINTA = '#2a78d6', '#d9622b', '#9aa5b1', '#1f2933'
CSV = Path(sys.argv[1]) if len(sys.argv) > 1 else \
    AQUI.parent / 'resultados_v2' / 'efeitos_todos_cortes.csv'


def dados():
    D = {}
    for r in csv.DictReader(open(CSV, encoding='utf-8')):
        D[(r['condicao'], int(float(r['corte_pctMVC'])))] = r
    return D


def letra(ax, s, x=-0.16, y=1.06):
    ax.text(x, y, s, transform=ax.transAxes, fontweight='bold', fontsize=FS + 2, va='bottom')


def virgula(ax, eixo='y', fmt='{:g}'):
    from matplotlib.ticker import FuncFormatter
    f = FuncFormatter(lambda v, _: fmt.format(v).replace('.', ',').replace('-', '−'))
    (ax.yaxis if eixo == 'y' else ax.xaxis).set_major_formatter(f)


def salvar(fig, nome):
    for ext in ('pdf', 'png'):
        fig.savefig(AQUI / f'{nome}.{ext}', dpi=300)
