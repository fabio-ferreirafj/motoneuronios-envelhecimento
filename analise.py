# -*- coding: utf-8 -*-
"""Métricas de disparo e ΔF por pares — o MESMO código aplicado aos dados humanos (analisar_avrillon.py).
  hann_rate     taxa em degrau (1/ISI entre disparos) suavizada por janela de Hann normalizada (Hassan et al. 2020)
  metrics       taxa/CV no platô (sem 2 s das bordas; ISI >= 400 ms excluídos), queda no platô, taxa nos 3
                primeiros/últimos ISIs
  deltaF_pairs  ΔF = taxa do controle no recrutamento do teste − no desrecrutamento; válido se recrutamento
                >= 1 s e desrecrutamento >= 1,5 s (Hassan et al. 2020) e eventos do teste nas rampas
  deltaF_guo    variante de Guo et al. 2024: polinômio de grau 5, r >= 0,7, recrutamento >= 1 s, modulação >= 0,5 pps
  pico_poly5    maior valor da taxa suavizada por polinômio de grau 5 (definição de pico de Guo et al. 2024)
"""
import csv
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial
from motoneuronio import params, phases_s


def hann_rate(s, win=2., fs=1000.):
    t = np.arange(s[0], s[-1], 1 / fs)
    if len(t) < 3: return lambda q: np.nan
    r = 1 / np.diff(s)[np.clip(np.searchsorted(s, t, side='right') - 1, 0, len(s) - 2)]
    w = np.hanning(int(win * fs)); sm = np.convolve(r, w, 'same') / np.convolve(np.ones_like(r), w, 'same')
    return lambda q: float(np.interp(q, t, sm, left=np.nan, right=np.nan))


def metrics(spk_ms, P):
    s = np.asarray(spk_ms) / 1000; up0, pl0, pl1, dn1 = phases_s(params(**P))
    out = dict(n=len(s), plateau_rate=np.nan, CV=np.nan, drop=np.nan, rec_rate=np.nan, des_rate=np.nan,
               rec_s=np.nan, des_s=np.nan, rec_phase='', des_phase='')
    if len(s) < 10: return out
    isi = np.diff(s); mid = (s[1:] + s[:-1]) / 2
    m = (mid > pl0 + 2) & (mid < pl1 - 2); ip = isi[m]; ok = ip[ip < .4]; h = hann_rate(s)
    out.update(rec_rate=1 / isi[:3].mean(), des_rate=1 / isi[-3:].mean(), rec_s=s[0], des_s=s[-1],
               rec_phase='subida' if s[0] < pl0 else ('plato' if s[0] <= pl1 else 'descida'),
               des_phase='descida' if s[-1] > pl1 else ('plato' if s[-1] >= pl0 else 'subida'))
    if len(ok) > 10: out.update(plateau_rate=1 / ok.mean(), CV=ok.std() / ok.mean())
    if s[0] < pl0 - 1 and s[-1] > pl1 + 1: out['drop'] = h(pl0 + 1) - h(pl1 - 1)
    return out


def deltaF_pairs(trains, P, gap_rec=1., gap_des=1.5):
    """ΔF (Hann 2 s) para pares controle->teste, critérios de Hassan et al. 2020, eventos do teste nas rampas."""
    up0, pl0, pl1, dn1 = phases_s(params(**P)); rows = []
    tr = {c: np.asarray(s) / 1000 for c, s in trains.items() if s is not None and len(s) >= 10}
    for c, sc in tr.items():
        hc = hann_rate(sc)
        for t, st in tr.items():
            if c == t or not (sc[0] < st[0] and sc[-1] > st[-1]): continue
            gr, gd = st[0] - sc[0], sc[-1] - st[-1]
            ok = gr >= gap_rec and gd >= gap_des and st[0] < pl0 and st[-1] > pl1
            rows.append(dict(control=c, test=t, gap_rec_s=gr, gap_des_s=gd, valid=ok, DeltaF_pps=hc(st[0]) - hc(st[-1])))
    return rows




def pico_poly5(spk_ms):
    s = np.asarray(spk_ms) / 1000
    if len(s) < 10: return np.nan
    x = (s[1:] + s[:-1]) / 2; y = 1 / np.diff(s); p = Polynomial.fit(x, y, 5)
    g = np.linspace(x[0], x[-1], 2000); return float(p(g).max())


def deltaF_guo(trains, P, gap_rec=1., r_min=.7, mod_min=.5):
    """Critérios de Guo et al. (2024): suavização por polinômio de grau 5; r >= 0,7 entre as taxas suavizadas;
    teste recrutado >= 1 s após o controle; modulação do controle >= 0,5 pps; teste desrecrutado antes do controle."""
    rows = []; tr = {c: np.asarray(s) / 1000 for c, s in trains.items() if s is not None and len(s) >= 10}
    fit = {c: Polynomial.fit((s[1:] + s[:-1]) / 2, 1 / np.diff(s), 5) for c, s in tr.items()}
    for c, sc in tr.items():
        for t, st in tr.items():
            if c == t or not (sc[0] < st[0] and sc[-1] > st[-1]): continue
            g = np.linspace(st[0], st[-1], 500); a, b = fit[c](g), fit[t](g)
            r = float(np.corrcoef(a, b)[0, 1]) if a.std() > 1e-9 and b.std() > 1e-9 else np.nan
            ok = (st[0] - sc[0] >= gap_rec) and np.isfinite(r) and r >= r_min and np.ptp(a) >= mod_min
            rows.append(dict(control=c, test=t, gap_rec_s=st[0] - sc[0], gap_des_s=sc[-1] - st[-1], r=r,
                             valid=bool(ok), DeltaF_pps=float(fit[c](st[0]) - fit[c](st[-1]))))
    return rows


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r)) or ['status']
    with Path(path).open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
