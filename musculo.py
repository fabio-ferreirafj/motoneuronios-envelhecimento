# -*- coding: utf-8 -*-
"""Modelo muscular simples (forma de Fuglevand, Winter & Patla 1993, J Neurophysiol 70:2470) aplicado
aos trens de disparo do modelo de motoneurônio. Só numpy; não altera a simulação neural.

Cada uma das N células simuladas representa um ESTRATO do pool com o mesmo número de unidades motoras
(peso w = n_unidades / N). As unidades de um estrato são tratadas como idênticas: a força média é
adequada; a flutuação de força fica superestimada (disparos em fase dentro do estrato).

Por unidade (posição i = 0..N-1 na ordem de recrutamento):
  força de pico do abalo     P_i = exp(ln(R_P) * i/(N-1))                  (faixa R_P, padrão 100)
  tempo de contração         T_i = T_L * (1/P_i)^(1/c), c = ln(R_P)/ln(R_T) (T_L 90 ms, faixa R_T 3)
  abalo                      f(t) = g * P_i * (t/T_i) * exp(1 - t/T_i)
  ganho de fusão (saturação) r = T_i / ISI;  g = 1 se r <= 0,4;
                             g = [(1 - exp(-2 r^3)) / r] / [(1 - exp(-2 0,4^3)) / 0,4] caso contrário
MVC: força média quando todas as unidades disparam regularmente a TAXA_MVC (padrão 50 pps).
Conferido com o texto completo do artigo (eq. 11–18; R_P 100, T_L 90 ms, R_T 3; razão abalo/tétano 0,11): idêntico.
Diferença: 10 estratos com P de 1 a 100 (o artigo usa 120 unidades, P_i = e^(b·i), b = ln R_P / n).
Os valores são os genéricos do artigo, não medidos no TA; a MVC a 50 pps é uma hipótese do modelo.
"""
import numpy as np

R_P, T_L_MS, R_T = 100., 90., 3.
TAXA_MVC = 50.
FS = 1000.     # Hz da força


def parametros_unidades(n, R_P=R_P, T_L_ms=T_L_MS, R_T=R_T):
    i = np.arange(n)
    P = np.exp(np.log(R_P) * i / max(n - 1, 1))
    c = np.log(R_P) / np.log(R_T)
    T = T_L_ms * (1. / P) ** (1. / c)
    return P, T / 1000.          # T em s


def ganho(T_s, isi_s):
    r = T_s / np.maximum(isi_s, 1e-6)
    g0 = (1 - np.exp(-2 * 0.4 ** 3)) / 0.4
    g = np.where(r <= 0.4, 1.0, ((1 - np.exp(-2 * r ** 3)) / np.maximum(r, 1e-9)) / g0)
    return g


def forca_unidade(spk_s, P, T_s, t):
    """Soma dos abalos de um trem (s) na grade t (s)."""
    F = np.zeros_like(t)
    if spk_s is None or len(spk_s) == 0: return F
    spk = np.asarray(spk_s, float)
    isi = np.r_[np.inf, np.diff(spk)]                 # primeiro disparo: ganho 1
    g = ganho(T_s, isi)
    L = int(np.ceil(10 * T_s * FS))                   # abalo truncado em 10 T
    tau = np.arange(L) / FS
    kern = (tau / T_s) * np.exp(1 - tau / T_s)
    idx = np.round((spk - t[0]) * FS).astype(int)
    imp = np.zeros(len(t) + L)
    ok = (idx >= 0) & (idx < len(t))
    np.add.at(imp, idx[ok], g[ok])
    return P * np.convolve(imp, kern)[:len(t)]


def forca_pool(trens, ordem, n_unidades, t, **kw):
    """trens: {célula: spikes em s}; ordem: lista das células na ordem de recrutamento (estratos)."""
    n = len(ordem); P, T = parametros_unidades(n, **kw); w = n_unidades / n
    por = {c: w * forca_unidade(trens.get(c), P[k], T[k], t) for k, c in enumerate(ordem)}
    return sum(por.values()), por


def mvc(n_estratos, n_unidades, taxa=TAXA_MVC, dur_s=3., **kw):
    """taxa: um número (todas as unidades) ou uma lista com a taxa de cada estrato."""
    t = np.arange(0, dur_s, 1 / FS); P, T = parametros_unidades(n_estratos, **kw)
    w = n_unidades / n_estratos
    tx = np.broadcast_to(np.asarray(taxa, float), (n_estratos,))
    F = sum(w * forca_unidade(np.arange(0.05, dur_s, 1 / tx[k]), P[k], T[k], t) for k in range(n_estratos))
    return float(F[t > dur_s - 1].mean())


if __name__ == '__main__':
    # testes de sanidade
    P, T = parametros_unidades(20)
    print('P (1ª, última):', P[0].round(2), P[-1].round(1), '| T ms (1ª, última):', (T[0] * 1000).round(1), (T[-1] * 1000).round(1))
    t = np.arange(0, 3, 1 / FS)
    for taxa in (5, 10, 20, 30, 50, 80):
        tr = np.arange(0.05, 3, 1 / taxa)
        f0 = forca_unidade(tr, P[0], T[0], t)[t > 2].mean(); f1 = forca_unidade(tr, P[-1], T[-1], t)[t > 2].mean()
        print(f'taxa {taxa:3d} pps: força média unidade 1 = {f0:7.3f}  (por P: {f0 / P[0]:.3f}); unidade 20 = {f1:8.2f} (por P: {f1 / P[-1]:.3f})')
    print('MVC (20 estratos, 200 unidades):', round(mvc(20, 200), 1))
