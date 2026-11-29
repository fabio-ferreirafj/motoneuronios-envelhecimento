# -*- coding: utf-8 -*-
"""Pool v2: re-escolha de β pelo ΔF do VL de Avrillon (trapézio de 20% MVC; alvo 2,81 pps), como no estágio 1
de calibrar_vl.py, agora no pool de 20 células (o β anterior foi escolhido no pool de 10 estratos, que recrutava o
músculo inteiro antes de 20% MVC). Para cada β: parâmetros do neurônio interpolados entre as calibrações
preliminares do VL (interp_theta, como na triagem original), ganhos pela regra de um parâmetro (p fixo),
controle pela força média de 3 sementes no trapézio e ΔF (Hassan) em 5 sementes.
Uso: MJ_POOL=20 python triagem_beta_v2.py --powers ... --saida <pasta> [--betas 0.26 0.5 0.75] [--p 0.30]"""
from pathlib import Path
import argparse, json, os, time
assert os.environ.get('MJ_POOL') == '20'
import numpy as np
import referencia as rf
import protocolos as pr
from motoneuronio import Simulador
import calibrar_vl as cv
import construir_pool20 as cp

ALVO = lambda t: pr.alvo_trapezio(t, 20., 4., 20.)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, required=True); ap.add_argument('--saida', type=Path, required=True)
    ap.add_argument('--th', type=Path, required=True, help='referencia_vl20.json (limiares de comando θ)')
    ap.add_argument('--betas', type=float, nargs='+', default=[0.26, 0.5, 0.75]); ap.add_argument('--p', type=float, default=0.30)
    ap.add_argument('--processos', type=int, default=2); a = ap.parse_args()
    out = a.saida.resolve(); out.mkdir(parents=True, exist_ok=True); log = lambda s: print(s, flush=True)
    sim = Simulador(a.powers.resolve(), out, a.processos); cv.OUT = out
    th = {int(k): v for k, v in json.loads(a.th.read_text())['th'].items()}
    ef = out / 'triagem_beta_v2.json'; res = json.loads(ef.read_text()) if ef.is_file() else {}
    for beta in a.betas:
        k = f'{beta:g}'
        if k in res: log(f'[β = {k}] já feita: ΔF {res[k]["DeltaF"]}'); continue
        t0 = time.perf_counter(); nome = f'v2b_{k}'
        A, B = rf.REFERENCIAS['vl_b0'], rf.REFERENCIAS['vl_b1']; w = float(np.clip(beta, 0, 1))     # interpolação geométrica (como interp_theta)
        theta = {q: float(A[q] ** (1 - w) * B[q] ** w) for q in ('ahp_gk_scale', 'km_scale', 'std_e', 'common_sd')}; theta['ahp_tau_scale'] = 1.0
        L = float(A['nivel_calibracao_20'] ** (1 - w) * B['nivel_calibracao_20'] ** w)
        cv.registrar(nome, theta, beta, cp.ganhos_de(a.p, th), L)
        dur = 1 + 2 * 4 + 20 + 1; tk = np.round(np.arange(0, dur + 1e-9, pr.PASSO_NO_S), 4)
        vk = 1.7 * L * ALVO(tk) / 20.
        s, lo, hi = 1., None, None        # pré-escala no platô (semente 1)
        for i in range(6):
            tr, P = pr.simular_pool(sim, nome, 1, protocol='perfil', ramp_s=4., plateau_s=20., knots=[[float(x), float(v * s)] for x, v in zip(tk, vk)])
            t, F = pr.forca(tr, P); fp = float(pr.suavizar(F)[(t > 7) & (t < 19)].mean()); log(f'  β {k} pré-escala {i}: ×{s:.3f} → platô {fp:.1f}%')
            if abs(fp - 20) < 2.5: break
            if fp < 20: lo = s
            else: hi = s
            s = (lo + hi) / 2 if lo and hi else (s * 1.6 if fp < 0.5 else s * float(np.clip((20 / fp) ** 0.8, 0.6, 1.6)))
        vk = vk * s
        knots, _ = pr.seguir_forca(sim, nome, ALVO, 4., 20., lambda t: np.interp(t, tk, vk), seed=(1, 2, 3), max_it=3, paciencia=2, monotono=True, log=log)
        av = cv.avaliar_trap(sim, nome, knots, cv.SEM_DF)
        d = [x['DeltaF'] for x in av if x['DeltaF'] is not None]
        res[k] = dict(beta=beta, DeltaF=float(np.mean(d)) if d else None, DeltaF_dp=float(np.std(d, ddof=1)) if len(d) > 1 else None,
                      n_testes=sum(x['n_testes'] for x in av), forca_plato=float(np.mean([x['forca_plato'] for x in av])),
                      taxa_por_limiar=[(u['RT'], u['plateau_rate']) for x in av for u in x['unidades']], knots=knots)
        ef.write_text(json.dumps(res, default=float))
        log(f"[β = {k}] ΔF = {res[k]['DeltaF']} ± {res[k]['DeltaF_dp']} ({res[k]['n_testes']} testes); platô {res[k]['forca_plato']:.1f}%; "
            f"{(time.perf_counter() - t0) / 60:.0f} min")
    log('Concluído.')


if __name__ == '__main__':
    main()
