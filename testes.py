# -*- coding: utf-8 -*-
"""Testes do pacote. Uso: python testes.py --powers <pasta do ModelDB 183949 com MOD compilados> [--rapido]
1. Modelo muscular: saturação da força com a taxa (força tetânica ≈ 9× a força de pico do abalo), monotonicidade,
   tempos de contração 90 → 30 ms.                                                     (sem NEURON)
2. Núcleo de simulação reproduz BIT A BIT três trens salvos em dados_teste/:
   a) registro do projeto original (CaL1_ar1, célula 6, dt 0,0125 ms, triângulo 0→10→0);
   b) ponto calibrado da referência β = 1 (célula 0, trapézio de 20% MVC, semente 1);
   c) célula 18 do pool da referência β = 1 com o ganho de entrada fixado em referencia.py.
   (--rapido pula 2a, que leva ~1–2 min.)
Cada simulação roda num processo novo; nada é gravado fora de uma pasta temporária.
"""
import argparse, json, sys, tempfile
from pathlib import Path
import numpy as np
import musculo as mm
import motoneuronio as mn


def teste_musculo():
    P, T = mm.parametros_unidades(10)
    assert abs(P[0] - 1) < 1e-12 and abs(P[-1] - 100) < 1e-9, 'faixa de força de pico'
    assert abs(T[0] - 0.09) < 1e-12 and abs(T[-1] - 0.03) < 1e-9, 'tempos de contração'
    t = np.arange(0, 3, 1 / mm.FS); f = []
    for taxa in (5, 10, 20, 40, 80):
        f.append(mm.forca_unidade(np.arange(0.05, 3, 1 / taxa), P[0], T[0], t)[t > 2].mean())
    assert all(np.diff(f) >= -1e-3 * max(f)), 'força deve crescer com a taxa (até saturar; tolerância 0,1% pela discretização)'
    assert 8.5 < f[-1] / P[0] < 9.5, f'força tetânica/abalo = {f[-1] / P[0]:.2f}'
    print('  músculo: ok (força/abalo a 80 pps = %.2f)' % (f[-1] / P[0]))


def teste_simulacao(src, rapido):
    casos = sorted(Path(__file__).resolve().parent.glob('dados_teste/*.npz'))
    if rapido: casos = [c for c in casos if 'original' not in c.name]
    with tempfile.TemporaryDirectory() as tmp:
        sim = mn.Simulador(src, tmp, 2)
        Ps = []; ref = []
        for c in casos:
            with np.load(c) as z: Ps.append(json.loads(str(z['params']))); ref.append(z['spikes_ms'])
        S = sim.run(Ps)
    ok = True
    for c, s, r in zip(casos, S, ref):
        same = len(s) == len(r) and np.array_equal(s, r)
        ok &= same
        print(f'  {c.stem}: {"IDÊNTICO" if same else "DIFERENTE"} ({len(s)} vs {len(r)} disparos'
              + ('' if same or len(s) != len(r) else f', máx |Δ| {np.abs(s - r).max():.3g} ms') + ')')
    return ok


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, required=True); ap.add_argument('--rapido', action='store_true')
    a = ap.parse_args()
    print('[1] modelo muscular'); teste_musculo()
    print('[2] reprodução bit a bit'); ok = teste_simulacao(a.powers.resolve(), a.rapido)
    sys.exit(0 if ok else 1)
