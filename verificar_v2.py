# -*- coding: utf-8 -*-
"""Pool v2 (β = 0,75): verificação das propriedades de unidade única e da taxa por faixa de limiar.
No pool v2 os parâmetros do neurônio vêm da interpolação geométrica (interp_theta) entre as calibrações
preliminares do VL em β ≈ 0 e β = 1, e não de uma calibração multinível feita em β = 0,75. Este script mede,
na célula 0, as mesmas métricas da calibração (taxa no platô, CV, queda no platô, taxa ao recrutar e ao
desrecrutar) a 10, 20 e 30% MVC, com o mesmo procedimento (nível ajustado pela taxa no platô; 2 sementes;
dt 0,0125 ms), e compara com os alvos de Avrillon. Também tabula a taxa no platô por faixa de limiar no pool
inteiro (trapézio de 20% MVC, 5 sementes; resultado da triagem de β, triagem_beta_v2.json).
Uso: MJ_POOL=20 python verificar_v2.py --powers ... --avrillon ... --triagem <triagem_beta_v2.json> --saida <pasta>"""
from pathlib import Path
import argparse, json, os
assert os.environ.get('MJ_POOL') == '20'
import numpy as np
import calibrar_vl as cv
import motoneuronio as mn

BETA = 0.75


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, required=True); ap.add_argument('--avrillon', type=Path, required=True)
    ap.add_argument('--triagem', type=Path, required=True); ap.add_argument('--saida', type=Path, required=True)
    ap.add_argument('--processos', type=int, default=2); a = ap.parse_args()
    out = a.saida.resolve(); out.mkdir(parents=True, exist_ok=True)
    T, X = cv.alvos_vl(a.avrillon)
    A, B = cv.rf.REFERENCIAS['vl_b0'], cv.rf.REFERENCIAS['vl_b1']; w = BETA   # = interp_theta (sem os ganhos, que têm 10 estratos)
    th = {k: float(A[k] ** (1 - w) * B[k] ** w) for k in ('ahp_gk_scale', 'km_scale', 'std_e', 'common_sd')}; th['ahp_tau_scale'] = 1.0
    L = float(A['nivel_calibracao_20'] ** (1 - w) * B['nivel_calibracao_20'] ** w)
    sim = mn.Simulador(a.powers.resolve(), out, a.processos)
    L0 = {l: L * (l / 20.) ** 0.5 for l in cv.NIVEIS}
    res = cv.avaliar_celula(sim, th, BETA, T, cv.NIVEIS, L0, cv.SEM_CAL, cv.DT_CAL)
    P, z = cv.perda(res, T)
    f = lambda v, d=2: '—' if v is None or (isinstance(v, float) and not np.isfinite(v)) else f'{v:.{d}f}'
    linhas = ['# Pool v2 (β = 0,75): verificação de unidade única', '',
              'Parâmetros do neurônio (interpolados entre as calibrações preliminares, β = 0,75): ' + ', '.join(f'{k} = {v:.4g}' for k, v in th.items()),
              f'Perda (mesma da calibração): {P:.2f} (modelo antigo, β = 0,26: 9,57)', '',
              '| Nível | Métrica | Humanos (VL) [IQR] | Modelo v2 | Dentro do IQR |', '|---|---|---|---|---|']
    tab = []
    for l in cv.NIVEIS:
        for k in ('plateau_rate', 'CV', 'drop', 'rec_rate', 'des_rate'):
            if k not in T[l]: continue
            m = res[l]['media'].get(k); q25, q75 = T[l][k]['q25'], T[l][k]['q75']
            ok = '(nível)' if k == 'plateau_rate' else ('—' if m is None else ('sim' if q25 <= m <= q75 else 'não'))
            linhas.append(f"| {l}% | {k} | {f(T[l][k]['median'], 3)} [{f(q25, 3)}–{f(q75, 3)}] | {f(m, 3)} | {ok} |")
            tab.append(dict(nivel=l, metrica=k, humano=T[l][k]['median'], q25=q25, q75=q75, modelo=m))
    tri = json.loads(a.triagem.read_text())['0.75']['taxa_por_limiar']
    linhas += ['', '## Taxa no platô por faixa de limiar (pool inteiro, trapézio de 20% MVC, 5 sementes) — validação', '',
               '| Faixa de limiar (% MVC) | Humanos (mediana) | Modelo v2 (mediana) | n modelo |', '|---|---|---|---|']
    faixas = []
    for b in X['taxa_por_limiar']:
        lo, hi = [float(x) for x in b['faixa'].split('-')]
        v = [r for rt, r in tri if rt is not None and r is not None and lo <= rt < (hi if hi < 20 else 99) and np.isfinite(r)]
        md = float(np.median(v)) if v else None
        linhas.append(f"| {b['faixa']} | {f(b['mediana'])} | {f(md)} | {len(v)} |")
        faixas.append(dict(faixa=b['faixa'], humano=b['mediana'], modelo=md, n=len(v)))
    (out / 'VERIFICACAO_V2.md').write_text('\n'.join(linhas) + '\n', encoding='utf-8')
    (out / 'verificacao_v2.json').write_text(json.dumps(dict(theta=th, beta=BETA, perda=P, z=z, metricas=tab, niveis=res, taxa_por_limiar=faixas), indent=1, default=float))
    print('\n'.join(linhas))


if __name__ == '__main__':
    main()
