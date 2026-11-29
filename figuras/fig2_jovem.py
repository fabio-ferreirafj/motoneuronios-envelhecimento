# -*- coding: utf-8 -*-
"""Figura 2 do artigo: o modelo jovem na tarefa de Guo et al. (2024).

A: força-alvo (triângulo de 20% MVC), força suavizada de uma semente e média das 10 sementes; comando c(t) embaixo.
B: taxa instantânea (1/ISI) das 20 células numa semente, com o ajuste por polinômio de grau 5 (método de Guo).
C: ΔF, pico e limiar do modelo (unidades com limiar >= 5% MVC; média ± DP entre sementes) ao lado de Guo (média ± DP).

Os trens de disparo da semente mostrada vêm do cache das simulações (mesmos parâmetros e comando do jovem);
se não estiverem no cache, são simulados de novo (precisa do NEURON e do código de Powers & Heckman).

Uso: MJ_POOL=20 python figuras/fig2_jovem.py --powers <pasta do modelo> --cache <pasta com cache/> [--semente 1]
"""
from pathlib import Path
import argparse, json, os, sys
import numpy as np
from numpy.polynomial import Polynomial

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
sys.path.insert(0, str(RAIZ))
os.environ.setdefault('MJ_POOL', '20')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import referencia as rf
import protocolos as pr
from efeitos_selecao_v2 import metricas
from motoneuronio import Simulador

RES = RAIZ / 'resultados_v2' / 'jovem' / 'resultados_referencias.json'
VER = RAIZ / 'resultados_v2' / 'verificacao_v2.json'
GUO = dict(dF=(3.11, 0.77), pico=(9.63, 2.20), RT=(10.60, 3.37))
L_MIN = 5.0

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9, 'mathtext.fontset': 'dejavusans', 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.linewidth': 0.7})
TINTA, CINZA, AZUL, VERDE, LARANJA = '#1f2933', '#9aa5b1', '#2a78d6', '#2f8f5b', '#d9622b'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--powers', type=Path, required=True)
    ap.add_argument('--cache', type=Path, required=True, help='pasta que contém cache/ das simulações do jovem')
    ap.add_argument('--semente', type=int, default=1)
    ap.add_argument('--processos', type=int, default=max(1, (os.cpu_count() or 2) // 2))
    a = ap.parse_args()

    d = json.load(open(RES))['referencias']['vl20']
    knots, avs = d['knots'], d['avaliacoes']
    sim = Simulador(a.powers.resolve(), a.cache, a.processos)
    tr, P = pr.simular_pool(sim, 'vl20', a.semente, protocol='perfil', ramp_s=10., plateau_s=0., knots=knots)
    t, F = pr.forca(tr, P); Fs = pr.suavizar(F); T = pr.alvo_triangulo(t, 20.)

    fig = plt.figure(figsize=(6.3, 7.4), layout='constrained')
    g = fig.add_gridspec(4, 1, height_ratios=[1.0, 0.5, 1.35, 1.25])

    # ---- A: força e comando
    axA = fig.add_subplot(g[0, :])
    tm = np.array(avs[0]['_t']); Fm = np.mean([np.interp(tm, av['_t'], av['_F']) for av in avs], axis=0)
    axA.plot(t, T, color=CINZA, lw=2.2, label='alvo')
    axA.plot(t, Fs, color=VERDE, lw=0.8, alpha=0.8, label=f'semente {a.semente}')
    axA.plot(tm, Fm, color=TINTA, lw=1.1, ls='--', label='média de 10 sementes')
    axA.set_ylabel('Força (% MVC)'); axA.set_xlim(0, 21); axA.set_ylim(0, 25)
    axA.legend(frameon=False, ncol=3, loc='upper right', fontsize=9, bbox_to_anchor=(1, 1.22))
    axA.text(-0.1, 1.05, 'A', transform=axA.transAxes, fontweight='bold', fontsize=11)
    axC = fig.add_subplot(g[1, 0], sharex=axA)
    kt, kv = np.array(knots).T
    axC.plot(kt, kv, color=AZUL, lw=1.2); axC.set_ylabel('Comando\n$c(t)$')
    axC.set_xlabel('Tempo (s)')

    # ---- B: taxas instantâneas e ajuste polinomial
    axB = fig.add_subplot(g[2, 0])
    cmap = plt.get_cmap('viridis')
    validas = next(av for av in avs if av['seed'] == a.semente)['DeltaF_guo']
    for i, c in enumerate(rf.CELULAS):
        s = tr[c]
        if len(s) < 10: continue
        x = (s[1:] + s[:-1]) / 2; y = 1 / np.diff(s)
        cor = cmap(i / (len(rf.CELULAS) - 1))
        axB.plot(x, y, '.', ms=1.2, color=cor, alpha=0.35)
        if str(c) in validas or c < min(int(k) for k in validas):   # só células com pares válidos
            p = Polynomial.fit(x, y, 5); gx = np.linspace(x[0], x[-1], 300)
            axB.plot(gx, p(gx), color=cor, lw=1.1)
    axB.set_xlim(0, 21); axB.set_ylim(0, 25)
    axB.set_xlabel('Tempo (s)'); axB.set_ylabel('Taxa de disparo (pps)')
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, len(rf.CELULAS) - 1))
    cb = fig.colorbar(sm, ax=axB, fraction=0.04, pad=0.02); cb.set_label('Célula', fontsize=9)
    axB.text(-0.1, 1.03, 'B', transform=axB.transAxes, fontweight='bold', fontsize=11)

    # ---- C: comparação com Guo;  D: validação (taxa no platô por faixa de limiar)
    sub = g[3, 0].subgridspec(1, 4, width_ratios=[1, 1, 1, 2.5], wspace=0.15)
    ms = [metricas(av, L_MIN) for av in avs]
    rot = dict(dF=r'$\Delta F$ (pps)', pico='Pico (pps)', RT='Limiar (% MVC)')
    for j, k in enumerate(('dF', 'pico', 'RT')):
        ax = fig.add_subplot(sub[j])
        v = np.array([m[k] for m in ms]); v = v[np.isfinite(v)]
        ax.bar([0], [v.mean()], yerr=[v.std(ddof=1)], color=AZUL, width=0.6, error_kw=dict(lw=0.8, capsize=2))
        ax.bar([1], [GUO[k][0]], yerr=[GUO[k][1]], color=CINZA, width=0.6, error_kw=dict(lw=0.8, capsize=2))
        ax.set_xticks([0, 1]); ax.set_xticklabels(['Modelo', 'Guo'])
        ax.set_title(rot[k], pad=3)
        if j == 0: ax.text(-0.55, 1.08, 'C', transform=ax.transAxes, fontweight='bold', fontsize=11)
    axD = fig.add_subplot(sub[3])
    tl = json.load(open(VER))['taxa_por_limiar']
    xs = np.arange(len(tl))
    axD.bar(xs - 0.2, [b['humano'] for b in tl], 0.4, color=CINZA, label='humanos')
    axD.bar(xs + 0.2, [b['modelo'] for b in tl], 0.4, color=AZUL, label='modelo')
    axD.set_xticks(xs); axD.set_xticklabels([b['faixa'].replace('-', '–') for b in tl])
    axD.set_xlabel('Faixa de limiar (% MVC)'); axD.set_ylabel('Taxa no platô (pps)')
    axD.legend(frameon=False, ncol=2, loc='upper center', bbox_to_anchor=(0.5, 1.22), handlelength=1.2, columnspacing=1)
    axD.text(-0.3, 1.08, 'D', transform=axD.transAxes, fontweight='bold', fontsize=11)

    from matplotlib.ticker import FuncFormatter
    vf = FuncFormatter(lambda v, _: f'{v:g}'.replace('.', ','))
    for ax in (axA, axC, axB):
        ax.xaxis.set_major_formatter(vf)
    axC.yaxis.set_major_formatter(vf)
    for ext in ('pdf', 'png'):
        fig.savefig(AQUI / f'fig2_jovem.{ext}', dpi=300)
    print('ok; força de pico (semente) %.1f%%' % Fs.max())


if __name__ == '__main__':
    main()
