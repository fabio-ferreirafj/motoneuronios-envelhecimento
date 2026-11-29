# -*- coding: utf-8 -*-
"""Pool v2: efeito pareado (condição − jovem, mesma semente) por limiar mínimo das unidades.
ΔF de Guo por unidade teste, pico poly5 e limiar médio; só unidades com limiar ≥ L% MVC (L = 0, 5, 8).
Uso: python efeitos_selecao_v2.py <resultados_referencias.json do jovem> <json da condição> [...]"""
import json, sys
import numpy as np

LIMIARES = (0, 5, 8)


def metricas(av, L):
    uu = [u for u in av['unidades'] if 'RT_pctMVC' in u and u['RT_pctMVC'] >= L]
    ok = {str(u['cell']) for u in uu}
    d = [v for k, v in av['DeltaF_guo'].items() if k in ok]
    return dict(dF=np.mean(d) if d else np.nan, pico=np.mean([u['pico_poly5_pps'] for u in uu]) if uu else np.nan,
                RT=np.mean([u['RT_pctMVC'] for u in uu]) if uu else np.nan, n=len(uu), nt=len(d))


def efeitos(ref_avs, cond_avs, L):
    R = {a['seed']: a for a in ref_avs}
    rows = [(metricas(R[c['seed']], L), metricas(c, L)) for c in cond_avs if c['seed'] in R]
    out = dict(L=L, forca=float(np.mean([c['pico_forca'] for c in cond_avs])))
    for k in ('dF', 'pico', 'RT'):
        d = np.array([b[k] - a[k] for a, b in rows]); d = d[~np.isnan(d)]
        out[f'jovem_{k}'] = float(np.nanmean([a[k] for a, _ in rows])); out[f'cond_{k}'] = float(np.nanmean([b[k] for _, b in rows]))
        out[f'd_{k}'] = float(d.mean()) if len(d) else None
        out[f'ep_{k}'] = float(d.std(ddof=1) / np.sqrt(len(d))) if len(d) > 1 else None
    out['unid_jovem'] = float(np.mean([a['n'] for a, _ in rows])); out['unid_cond'] = float(np.mean([b['n'] for _, b in rows]))
    out['testes_jovem'] = sum(a['nt'] for a, _ in rows); out['testes_cond'] = sum(b['nt'] for _, b in rows)
    return out


if __name__ == '__main__':
    ref = json.load(open(sys.argv[1]))['referencias']['vl20']['avaliacoes']
    for fn in sys.argv[2:]:
        print('##', fn)
        for L in LIMIARES:
            e = efeitos(ref, json.load(open(fn))['avaliacoes'], L)
            print(f"≥{L}%: " + '  '.join(f"{k} {e[f'jovem_{k}']:.2f}→{e[f'cond_{k}']:.2f} ({e[f'd_{k}']:+.2f}±{e[f'ep_{k}']:.2f})" for k in ('dF', 'pico', 'RT'))
                  + f"  unid {e['unid_jovem']:.1f}→{e['unid_cond']:.1f}; testes {e['testes_jovem']}→{e['testes_cond']}; força {e['forca']:.1f}")
