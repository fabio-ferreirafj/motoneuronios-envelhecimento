# -*- coding: utf-8 -*-
"""Fig. 1 do artigo: esquema do modelo (comando -> ganhos -> entrada sináptica -> 20 motoneurônios ->
músculo -> força), com o laço de controle iterativo do comando.
Versão para 6,3 in de largura (largura do texto), letras >= 9 pt. Gera fig1_esquema.pdf e .png (300 dpi)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle

AQUI = Path(__file__).resolve().parent
FS = 9
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': FS, 'mathtext.fontset': 'dejavusans'})

TINTA = '#1f2933'; CINZA = '#6b7280'; LINHA = '#9aa5b1'
AZUL = '#2a78d6'; AZUL_CL = '#e8f1fb'; LARANJA = '#d9622b'; VERDE = '#2f8f5b'

fig = plt.figure(figsize=(6.3, 4.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 63); ax.axis('off')


def caixa(x, y, w, h, titulo):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.2', fc='white', ec=LINHA, lw=0.9))
    ax.text(x + w / 2, y + h - 1.8, titulo, ha='center', va='top', fontsize=FS + 0.5, fontweight='bold', color=TINTA,
            linespacing=1.1)


def seta(x0, y0, x1, y1, cor=TINTA, ls='-'):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=9, color=cor, lw=1.0,
                                 linestyle=ls, shrinkA=0, shrinkB=0))


def txt(x, y, s, cor=TINTA, **kw):
    kw.setdefault('ha', 'center'); kw.setdefault('va', 'center')
    ax.text(x, y, s, fontsize=FS, color=cor, linespacing=1.15, **kw)


Y0, H = 12, 43
YM = Y0 + H / 2
G = 1.6
W = [13, 13.5, 25, 16.5, 12, 11.5]
X = np.r_[0.4, 0.4 + np.cumsum(np.array(W[:-1]) + G)]

# 1) comando descendente
x, w = X[0], W[0]; caixa(x, Y0, w, H, 'Comando\ndescen-\ndente')
t = np.linspace(0, 1, 50); cx, cw = x + 2, w - 4
ax.plot(cx + cw * t, Y0 + 9 + 11 * np.where(t < .5, 2 * t, 2 - 2 * t), color=AZUL, lw=1.4)
ax.plot([cx, cx + cw], [Y0 + 9, Y0 + 9], color=LINHA, lw=0.6)
txt(x + w / 2, Y0 + 4, r'$c(t)$')

# 2) ganho por neurônio
x, w = X[1], W[1]; caixa(x, Y0, w, H, 'Ganho por\nneurônio')
gk = 1.0 + 0.45 * (1 - np.exp(-np.arange(20) / 5.0))
for i, g in enumerate(gk):
    ax.add_patch(plt.Rectangle((x + 1.4 + i * 0.53, Y0 + 16), 0.38, 8 * (g - 0.85), color=AZUL, lw=0))
txt(x + w / 2, Y0 + 11.5, r'$g_k =$')
txt(x + w / 2, Y0 + 4.5, r'$\dfrac{\theta_k}{\theta_0}\left(\dfrac{\mathrm{RT}_0}{\mathrm{RT}_k}\right)^{p}$')
txt(x + w / 2, Y0 + 26, 'reorga-\nnização: $p$', cor=LARANJA, style='italic')

# 3) entrada sináptica
x, w = X[2], W[2]; caixa(x, Y0, w, H, 'Entrada sináptica\n(soma e dendritos)')
itens = [('excitação', r'$G_e = c\,g_k\,[1+x(t)]\,\bar g_e$', AZUL),
         ('inibição balanceada', r'$G_i = \beta\,c\,g_k\,\bar g_i$', TINTA),
         ('ruído independente', r'$\eta(t)$', TINTA),
         ('entrada comum', r'$x(t)$', TINTA)]
for j, (nome, eq, c) in enumerate(itens):
    yy = Y0 + 32 - j * 6.6
    txt(x + 1.3, yy, nome, cor=c, ha='left')
    txt(x + 1.3, yy - 3.1, eq, cor=c, ha='left')
txt(x + w / 2, Y0 + 3.4, r'$c(t)$ e $x(t)$ iguais' + '\npara todo o pool', cor=CINZA)

# 4) 20 motoneurônios
x, w = X[3], W[3]; caixa(x, Y0, w, H, '20 moto-\nneurônios')
for i in range(20):
    col, lin = i % 5, i // 5
    r = 0.6 + 0.055 * i
    ax.add_patch(Circle((x + 2.8 + col * 2.85, Y0 + 27 - lin * 4.4), r, fc=AZUL_CL, ec=AZUL, lw=0.7))
txt(x + w / 2, Y0 + 4, 'PIC (Ca tipo L)\n' + r'$\times\, f_{\mathrm{PIC}}$', cor=LARANJA, style='italic')

# 5) músculo
x, w = X[4], W[4]; caixa(x, Y0, w, H, 'Músculo')
tt = np.linspace(0, 3, 60)
for k, (amp, T) in enumerate([(0.25, 0.9), (0.55, 0.7), (1.0, 0.5)]):
    y = amp * (tt / T) * np.exp(1 - tt / T)
    ax.plot(x + 1.5 + (w - 3) * tt / 3, Y0 + 12 + 11 * y, color=AZUL, lw=0.9, alpha=0.45 + 0.25 * k)
txt(x + w / 2, Y0 + 4.5, 'calibrado\nno VL', cor=CINZA)

# 6) força
x, w = X[5], W[5]; caixa(x, Y0, w, H, 'Força')
fx = x + 1.5 + (w - 3) * t; fy = Y0 + 11 + 12 * np.where(t < .5, 2 * t, 2 - 2 * t)
ax.plot(fx, fy, color=LINHA, lw=1.6, ls='--')
rng = np.random.default_rng(3)
ax.plot(fx, fy + rng.normal(0, 0.3, t.size), color=VERDE, lw=1.0)
txt(x + w / 2, Y0 + 4.5, 'alvo e\nsimulada\n(% MVC)', cor=CINZA)

for i in range(5):
    seta(X[i] + W[i], YM, X[i + 1], YM)

# laço de controle iterativo
xf, xc = X[5] + W[5] / 2, X[0] + W[0] / 2
yl = 7.5
ax.plot([xf, xf], [Y0, yl], color=VERDE, lw=1.0, ls=(0, (3, 2)))
ax.plot([xf, xc], [yl, yl], color=VERDE, lw=1.0, ls=(0, (3, 2)))
seta(xc, yl, xc, Y0, cor=VERDE, ls=(0, (3, 2)))
txt(50, 3.3, 'controle iterativo: corrige $c(t)$ até a força média de 3 repetições seguir o alvo', cor=VERDE)

# manipulações de envelhecimento
ax.text(0.6, 59.5, 'Envelhecimento:', ha='left', va='center', fontsize=FS, color=LARANJA, fontweight='bold')
ax.text(21, 59.5, r'redução da PIC ($f_{\mathrm{PIC}} < 1$) e reorganização da entrada ($p$)',
        ha='left', va='center', fontsize=FS, color=LARANJA)

for ext in ('pdf', 'png'):
    fig.savefig(AQUI / f'fig1_esquema.{ext}', dpi=300)
print('ok')
