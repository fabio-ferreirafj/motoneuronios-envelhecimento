# -*- coding: utf-8 -*-
"""Pool v2: "PIC p% menor + reorganização", com a reorganização definida pela MESMA regra de um parâmetro que construiu
o jovem (construir_pool20.py):  g_k = (θ_k/θ_0)·(RT_0/RT_k)^p.
No idoso (cal_factor = dose), p é reajustado para que os estratos recrutem nos limiares MEDIDOS no jovem
(estratos com limiar jovem entre 3 e 20% MVC; mediana de log(RT_idoso/RT_jovem) = 0), na tarefa de Guo, com o comando
seguindo a força média de 3 sementes. Motivo: a correção célula a célula (compensar.corrigir_ganhos) não converge
no pool de 20 — os erros de recrutamento de uma semente ficam no nível do ruído (≈ 1 s ≈ 2% MVC).
Depois: 10 sementes pareadas com o jovem. Saída no formato de consolidar.py (condicoes/<base>__H1c_<dose>.json), para
que controle_reorganizacao.py funcione igual.
Uso: MJ_POOL=20 python reorganizar_p.py --powers ... --referencia <pasta do jovem> --saida <pasta> [--dose 0.8]"""
from pathlib import Path
import argparse, copy, json, os, time
assert os.environ.get('MJ_POOL') == '20'
import numpy as np
import referencia as rf
import protocolos as pr
from motoneuronio import Simulador
from caracterizar_referencias import avaliar, PICO_PCT
from consolidar import metricas_semente, SEMENTES, SEMENTES_CONTROLE
import envelhecer as ev
import construir_pool20 as cp20
import compensar as cmp

FAIXA = (3., 20.); MAX_AVAL = 4; ALVO = lambda t: pr.alvo_triangulo(t, PICO_PCT)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, required=True); ap.add_argument('--referencia', type=Path, required=True)
    ap.add_argument('--saida', type=Path, required=True); ap.add_argument('--base', default='vl20')
    ap.add_argument('--dose', type=float, default=0.8); ap.add_argument('--processos', type=int, default=2)
    ap.add_argument('--th', type=Path, default=Path(__file__).resolve().parent / 'resultados_v2' / 'referencia_vl20.json')
    ap.add_argument('--partida', type=Path, default=None, help='json de consolidar (knots iniciais já pré-escalados)')
    ap.add_argument('--max-it', type=int, default=3)
    ap.add_argument('--p-fixo', type=float, default=None, help='sem ajuste: usa este p (0,30 = só perda de PIC; intermediário = reorganização parcial)')
    ap.add_argument('--sementes', type=int, nargs='+', default=list(SEMENTES)); a = ap.parse_args()
    global MAX_AVAL
    if a.p_fixo is not None: MAX_AVAL = 1
    log = lambda s: print(s, flush=True); t0 = time.perf_counter()
    out = a.saida.resolve(); (out / 'condicoes').mkdir(parents=True, exist_ok=True)
    REF = json.loads((a.referencia / 'resultados_referencias.json').read_text(encoding='utf-8'))
    sim = Simulador(a.powers.resolve(), a.referencia.resolve(), a.processos)
    J = json.loads(a.th.read_text()); th = {int(k): v for k, v in J['th'].items()}; p0 = float(J.get('p', 0.30))
    RT_j = cmp.rt_referencia(REF, a.base)
    sel = [c for c in rf.CELULAS if c in RT_j and FAIXA[0] <= RT_j[c] < FAIXA[1]]
    log(f'estratos do ajuste (limiar jovem 3–20% MVC): ' + ' '.join(f'{c}:{RT_j[c]:.1f}' for c in sel))
    nome = f'{a.base}__H1c_{a.dose:g}'
    R = copy.deepcopy(rf.REFERENCIAS[a.base]); R['cal_factor'] = a.dose
    R['descricao'] = f'{a.base} com cal_factor = {a.dose:g} e ganhos reorganizados (regra de um parâmetro)'; rf.REFERENCIAS[nome] = R
    est_f = out / f'{nome}_p.json'; est = json.loads(est_f.read_text()) if est_f.is_file() else dict(aval=[])
    if a.partida and 'knots' not in est:
        est['knots'] = json.loads(a.partida.read_text())['knots']
    if 'knots' in est:
        knots = est['knots']
    else:
        kb = np.array(REF['referencias'][a.base]['knots']); tk, vk = kb[:, 0], kb[:, 1]
        vk, _ = ev.pre_escala(sim, nome, tk, vk, log); knots = [[float(x), float(v)] for x, v in zip(tk, vk)]
    p = a.p_fixo if a.p_fixo is not None else est.get('p_prox', p0)
    while len(est['aval']) < MAX_AVAL:
        R['ganhos'] = cp20.ganhos_de(p, th)
        kb = np.array(knots); tk, vk = kb[:, 0], kb[:, 1]
        knots, hist = pr.seguir_forca(sim, nome, ALVO, 10., 0., lambda t: np.interp(t, tk, vk), seed=SEMENTES_CONTROLE,
                                      max_it=a.max_it, paciencia=2, monotono=True, log=log)
        P0 = dict(protocol='perfil', ramp_s=10., plateau_s=0., knots=knots); trs, Fs = [], []
        for sd in SEMENTES_CONTROLE:
            tr, P = pr.simular_pool(sim, nome, sd, **P0); t, F = pr.forca(tr, P); trs.append(tr); Fs.append(F)
        Fm = pr.suavizar(np.mean(Fs, axis=0)); ip = int(np.argmax(Fm)); rt = {}
        for c in rf.CELULAS:
            ts = [tr[c][0] for tr in trs if len(tr[c]) >= 3 and tr[c][0] < t[ip]]
            if len(ts) >= 2: rt[c] = float(np.interp(np.mean(ts), t[:ip + 1], Fm[:ip + 1]))
        d = [np.log(rt[c] / RT_j[c]) if c in rt else np.log(PICO_PCT * 1.5 / RT_j[c]) for c in sel]
        vies = float(np.median(d)); extra = [c for c in rt if c not in RT_j]
        log(f'  p = {p:.3f}: viés mediano log(RT/RT jovem) {vies:+.3f} (|d| mediano {np.median(np.abs(d)):.3f}); '
            f'recrutadas a mais que no jovem: {extra}; RT ' + ' '.join(f"{c}:{rt.get(c, float('nan')):.1f}/{RT_j.get(c, float('nan')):.1f}" for c in rf.CELULAS))
        est['aval'].append(dict(p=p, vies=vies, rt=rt, knots=knots, extra=extra, rms=min(h['rms'] for h in hist)))
        if abs(vies) < 0.06: break
        A = sorted(est['aval'], key=lambda e: e['p'])
        neg = [e for e in A if e['vies'] < 0]; pos = [e for e in A if e['vies'] > 0]
        if neg and pos:        # secante entre o par que cerca o zero
            e1 = max(neg, key=lambda e: e['vies']); e2 = min(pos, key=lambda e: e['vies'])
            p = e1['p'] + (0 - e1['vies']) * (e2['p'] - e1['p']) / (e2['vies'] - e1['vies'])
        else:                  # recrutamento cedo (viés < 0) → p maior (estratos grandes com ganho menor)
            p = p + (0.15 if vies < 0 else -0.15)
        est.update(p_prox=p, knots=knots); est_f.write_text(json.dumps(est, default=float))
    m = min(est['aval'], key=lambda e: abs(e['vies'])); R['ganhos'] = cp20.ganhos_de(m['p'], th); knots = m['knots']
    log(f"escolhido p = {m['p']:.3f} (viés {m['vies']:+.3f}; jovem p = {p0:.3f})")
    avs = []
    for sd in a.sementes:
        av = avaliar(sim, nome, knots, sd); avs.append(av); mm = metricas_semente(av)
        log(f"    semente {sd}: força pico {av['pico_forca']:.1f}%; ΔF Guo {mm['DeltaF_guo']}, Hassan {mm['DeltaF_hassan']}")
    res = dict(ganhos=R['ganhos'], knots=knots, p=m['p'], vies=m['vies'], avaliacoes_p=est['aval'], avaliacoes=avs)
    (out / 'condicoes' / f'{nome}.json').write_text(json.dumps(res, default=float), encoding='utf-8')
    log(f'Concluído em {(time.perf_counter() - t0) / 60:.0f} min')


if __name__ == '__main__':
    main()
