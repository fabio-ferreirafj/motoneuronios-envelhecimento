# -*- coding: utf-8 -*-
"""Tabela de todos os efeitos pareados (condição − jovem, mesma semente) do pool v2, nos cortes de limiar
0, 5 e 8% MVC, com o efeito padronizado δ = efeito / DP combinado de Guo et al. (2024).
Saída: resultados_v2/efeitos_todos_cortes.csv.  Uso: python tabela_efeitos.py"""
from pathlib import Path
import csv, glob, json
import numpy as np
from efeitos_selecao_v2 import efeitos, metricas

R = Path(__file__).resolve().parent / 'resultados_v2'
DP_GUO = dict(dF=0.71, pico=2.07, RT=3.46)   # sqrt((DP_jovem^2 + DP_idoso^2)/2), Guo et al. 2024
ref = json.load(open(R / 'jovem' / 'resultados_referencias.json'))['referencias']['vl20']['avaliacoes']
arqs = sorted(glob.glob(str(R / 'envelhecimento' / '*.json'))) + sorted(glob.glob(str(R / 'hipoteses' / 'vl20*.json')))
linhas = []
for L in (0, 5, 8):
    m = [metricas(a, L) for a in ref]
    linhas.append(dict(condicao='jovem (valores absolutos)', corte_pctMVC=L,
                       dF=np.nanmean([x['dF'] for x in m]), pico=np.nanmean([x['pico'] for x in m]),
                       RT=np.nanmean([x['RT'] for x in m]), forca_pico=np.mean([a['pico_forca'] for a in ref]),
                       unidades_por_semente=np.mean([x['n'] for x in m]), testes=sum(x['nt'] for x in m)))
    for f in arqs:
        e = efeitos(ref, json.load(open(f))['avaliacoes'], L)
        r = dict(condicao=Path(f).stem, corte_pctMVC=L, forca_pico=e['forca'],
                 unidades_por_semente=e['unid_cond'], testes=e['testes_cond'])
        for k in ('dF', 'pico', 'RT'):
            r[f'd_{k}'] = e[f'd_{k}']; r[f'ep_{k}'] = e[f'ep_{k}']
            r[f'delta_{k}'] = e[f'd_{k}'] / DP_GUO[k] if e[f'd_{k}'] is not None else None
        linhas.append(r)
cols = sorted({k for r in linhas for k in r}, key=lambda k: (k not in ('condicao', 'corte_pctMVC'), k))
with open(R / 'efeitos_todos_cortes.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
    for r in linhas: w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
print('ok:', R / 'efeitos_todos_cortes.csv', len(linhas), 'linhas')
