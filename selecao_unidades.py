# -*- coding: utf-8 -*-
"""Seleção de unidades: o HDsEMG (Guo et al. 2024) identifica sobretudo unidades grandes, de limiar mais alto;
o modelo inclui o pool inteiro. Aqui recalculamos pico, limiar e ΔF do modelo usando só as unidades com limiar
de recrutamento ≥ L% MVC (L = 0, 5, 8), no jovem e na condição PIC 20% menor + reorganização, e o efeito
pareado por semente. Nada é simulado de novo: lê as saídas de caracterizar_referencias.py e consolidar.py.
Uso: python selecao_unidades.py [--referencia resultados_vl/referencia] [--consolidacao resultados_vl/consolidacao]"""
from pathlib import Path
import argparse, json
import numpy as np

AQUI = Path(__file__).resolve().parent
LIMIARES = (0., 5., 8.)
GUO = dict(jovem=dict(pico=9.63, RT=10.60, DeltaF=3.11), efeito=dict(pico=-0.28, RT=0.15, DeltaF=-1.25))


def medidas(av, L):
    U = [u for u in av['unidades'] if u.get('RT_pctMVC') is not None and u['RT_pctMVC'] >= L]
    cel = {str(u['cell']) for u in U}
    df = [v for c, v in av['DeltaF_guo'].items() if c in cel and v is not None]
    return dict(pico=np.mean([u['pico_poly5_pps'] for u in U]) if U else np.nan,
                RT=np.median([u['RT_pctMVC'] for u in U]) if U else np.nan,
                DeltaF=np.mean(df) if df else np.nan, n_unid=len(U), n_df=len(df))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--referencia', type=Path, default=AQUI / 'resultados_vl' / 'referencia')
    ap.add_argument('--consolidacao', type=Path, default=AQUI / 'resultados_vl' / 'consolidacao')
    ap.add_argument('--dose', default='0.8'); a = ap.parse_args()
    ref = {av['seed']: av for av in json.loads((a.referencia / 'resultados_referencias.json').read_text(encoding='utf-8'))['referencias']['vl_final']['avaliacoes']}
    cond = {av['seed']: av for av in json.loads((a.consolidacao / 'condicoes' / f'vl_final__H1c_{a.dose}.json').read_text(encoding='utf-8'))['avaliacoes']}
    sem = sorted(set(ref) & set(cond)); linhas = []
    for L in LIMIARES:
        J = [medidas(ref[s], L) for s in sem]; C = [medidas(cond[s], L) for s in sem]
        row = dict(limiar_min=L)
        for k in ('pico', 'RT', 'DeltaF'):
            j = np.array([x[k] for x in J]); c = np.array([x[k] for x in C]); d = c - j; d = d[~np.isnan(d)]
            row[f'jovem_{k}'] = float(np.nanmean(j)); row[f'efeito_{k}'] = float(d.mean()) if len(d) else np.nan
            row[f'ep_{k}'] = float(d.std(ddof=1) / np.sqrt(len(d))) if len(d) > 1 else np.nan; row[f'n_{k}'] = len(d)
        row['unidades_por_semente'] = float(np.mean([x['n_unid'] for x in J])); row['testes_jovem'] = int(sum(x['n_df'] for x in J))
        linhas.append(row)
    out = ['# Seleção de unidades: só as de limiar ≥ L% MVC', '',
           f'Jovem e PIC {int(round(100 * (1 - float(a.dose))))}% menor + reorganização; {len(sem)} sementes pareadas. Efeito = condição − jovem (média ± EP).', '',
           '| Limiar mínimo | unidades/semente | Pico jovem | RT mediana jovem | ΔF jovem (testes) | Efeito pico | Efeito RT | Efeito ΔF |', '|---|---|---|---|---|---|---|---|']
    f = lambda v, e=None: '—' if v != v else (f'{v:+.2f} ± {e:.2f}' if e is not None and e == e else f'{v:.2f}')
    for r in linhas:
        out.append(f"| {r['limiar_min']:g}% | {r['unidades_por_semente']:.1f} | {f(r['jovem_pico'])} | {f(r['jovem_RT'])} | {f(r['jovem_DeltaF'])} ({r['testes_jovem']}) | "
                   f"{f(r['efeito_pico'], r['ep_pico'])} | {f(r['efeito_RT'], r['ep_RT'])} | {f(r['efeito_DeltaF'], r['ep_DeltaF'])} |")
    out.append(f"| **Guo** | — | {GUO['jovem']['pico']} | {GUO['jovem']['RT']} | {GUO['jovem']['DeltaF']} | {GUO['efeito']['pico']} (n.s.) | +{GUO['efeito']['RT']} (n.s.) | {GUO['efeito']['DeltaF']} |")
    txt = '\n'.join(out); print(txt)
    (a.consolidacao / 'SELECAO_UNIDADES.md').write_text(txt + '\n', encoding='utf-8')
    (a.consolidacao / 'selecao_unidades.json').write_text(json.dumps(linhas, indent=1), encoding='utf-8')


if __name__ == '__main__':
    main()
