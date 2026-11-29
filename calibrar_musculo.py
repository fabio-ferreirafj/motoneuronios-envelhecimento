# -*- coding: utf-8 -*-
"""Calibração do modelo muscular (forma de Fuglevand 1993) com os dados do vasto lateral de Avrillon et al. 2024.

Ideia (autoconsistência força–recrutamento–taxa): num músculo real, as unidades recrutadas abaixo de L% MVC,
disparando nas taxas medidas, produzem exatamente L% MVC. Dos dados do VL (trapézios de 10 a 80% MVC) tiramos:
  • a regra de codificação por taxa: taxa no platô f = a + b·(L − RT) (regressão nas unidades recrutadas na subida);
  • a faixa de recrutamento: limiares de ~RT_min (percentil 1) até RT_max (o maior limiar observado a 80% MVC).
Para um pool de n unidades com limiares exponenciais entre RT_min e RT_max (Fuglevand 1993), a força no platô
de nível L é Σ_{RT_i < L} F_i(f(L, RT_i)) / MVC, com F_i a força média de um trem regular (abalo de Fuglevand e
ganho de fusão) e MVC = Σ F_i(f(100, RT_i)) (cada unidade na sua taxa extrapolada para 100% MVC, em vez de
todas a 50 pps). Procuramos R_P (razão de força entre a maior e a menor unidade), R_T (razão de tempo de
contração) e RT_max tais que essa força iguale L em 10…80% MVC.
Uso: python calibrar_musculo.py --avrillon <analise_avrillon> [--saida resultados_vl/musculo]"""
from pathlib import Path
import argparse, csv, json
import numpy as np
import musculo as mm

AQUI = Path(__file__).resolve().parent
NIVEIS = np.arange(10, 81, 10)


def dados(pasta):
    R = [r for r in csv.DictReader(open(Path(pasta) / 'unidades.csv', encoding='utf-8-sig'))
         if r['task'] == 'KE' and r['rec_phase'] == 'subida' and r['RT_pctMVC'] and r['plateau_rate_pps']]
    L = np.array([float(r['level_pctMVC']) for r in R]); RT = np.array([float(r['RT_pctMVC']) for r in R])
    f = np.array([float(r['plateau_rate_pps']) for r in R])
    X = np.c_[np.ones_like(L), L - RT]; (a, b), *_ = np.linalg.lstsq(X, f, rcond=None)
    res = f - X @ [a, b]
    return dict(a=float(a), b=float(b), R2=float(1 - res.var() / f.var()), n=len(R),
                RT_min=float(np.percentile(RT, 1)), RT_max_obs=float(RT[L == 80].max()), RT_p99_80=float(np.percentile(RT[L == 80], 99)))


def forca_media(P, T, taxa):
    """Força média de um trem regular: g · P · T · e · taxa (área do abalo = P·T·e)."""
    taxa = np.maximum(taxa, 1e-9)
    return mm.ganho(T, 1. / taxa) * P * T * np.e * taxa


def curva(R_P, R_T, RT_max, D, n=200, T_L_ms=90.):
    P, T = mm.parametros_unidades(n, R_P=R_P, T_L_ms=T_L_ms, R_T=R_T)
    RT = D['RT_min'] * (RT_max / D['RT_min']) ** (np.arange(n) / (n - 1))
    taxa = lambda L: D['a'] + D['b'] * (L - RT)
    mvc = forca_media(P, T, taxa(100.)).sum()
    F = np.array([forca_media(P, T, taxa(L))[RT < L].sum() / mvc * 100 for L in NIVEIS])
    return F, RT


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--avrillon', type=Path, default=Path('../dados_avrillon_derivados'))
    ap.add_argument('--saida', type=Path, default=AQUI / 'resultados_vl' / 'musculo'); a = ap.parse_args()
    D = dados(a.avrillon); out = a.saida; out.mkdir(parents=True, exist_ok=True)
    print(f"taxa no platô = {D['a']:.2f} + {D['b']:.3f}·(L − RT)  (R² {D['R2']:.2f}, {D['n']} unidades); RT_min {D['RT_min']:.2f}%, "
          f"maior limiar a 80% MVC {D['RT_max_obs']:.1f}%")
    grade = []
    for R_P in (5, 7.5, 10, 15, 20, 30, 50, 100):
        for R_T in (1.0001, 1.5, 2, 3):
            for RT_max in (70, 75, 80, 85, 90):
                F, _ = curva(R_P, R_T, RT_max, D)
                grade.append(dict(R_P=R_P, R_T=R_T, RT_max=RT_max, erro_rms=float(np.sqrt(np.mean((F - NIVEIS) ** 2))), F=F.tolist()))
    grade.sort(key=lambda g: g['erro_rms'])
    atual = curva(100., 3., D['RT_max_obs'], D)[0]
    for g in grade[:8]:
        print(f"R_P {g['R_P']:5g}  R_T {g['R_T']:.2g}  RT_max {g['RT_max']}  erro RMS {g['erro_rms']:.2f}% MVC  força: " + ' '.join(f'{v:.0f}' for v in g['F']))
    print('Fuglevand genérico (R_P 100, R_T 3): força ' + ' '.join(f'{v:.0f}' for v in atual) + f"  (alvo {' '.join(str(int(v)) for v in NIVEIS)})")
    (out / 'calibracao_musculo.json').write_text(json.dumps(dict(dados=D, melhores=grade[:20], generico=atual.tolist(), niveis=NIVEIS.tolist()), indent=1), encoding='utf-8')


if __name__ == '__main__':
    main()
