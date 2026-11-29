# -*- coding: utf-8 -*-
"""Pool v2 (MJ_POOL=20): 20 células da população 'standard', músculo calibrado no VL (calibrar_musculo.py) e
ganhos de entrada que distribuem o recrutamento como no VL de Avrillon (limiares de 0,39 a 78,7% MVC).

Os ganhos têm UMA forma com UM parâmetro p (em vez de 19 ganhos livres):
    limiar de comando do estrato k:  C_k = C_0 · (RT_k / RT_0)^p        →   g_k = (θ_k / θ_0) · (RT_0 / RT_k)^p
onde θ_k é o comando em que a célula k dispara com ganho 1 (medido) e RT_k o limiar-alvo (% MVC).
p é ajustado (bisseção) para que os estratos de alvo entre 3 e 20% MVC sejam recrutados, na tarefa de Guo
(triângulo de 20% MVC, força média de 3 sementes), no limiar-alvo: mediana de log(RT/alvo) = 0.
Motivo (teste): ajustar cada ganho separadamente não converge — os alvos abaixo de ~3% MVC diferem entre si menos
que a flutuação da força, e o recrutamento desses estratos fica dominado pelo ruído.
Os neurônios são os da calibração do VL (vl_final); só os ganhos mudam.
Uso: MJ_POOL=20 python construir_pool20.py --powers ... --saida <pasta> [--processos N]"""
from pathlib import Path
import argparse, copy, json, os, time
assert os.environ.get('MJ_POOL') == '20', 'rode com MJ_POOL=20'
import numpy as np
import referencia as rf
import protocolos as pr
from motoneuronio import Simulador
import envelhecer as ev

SEM_CTRL = (1, 2, 3); PICO = 20.; MAX_AVAL = 3
ALVO = lambda t: pr.alvo_triangulo(t, PICO)
FAIXA = (3., 20.)       # estratos usados no ajuste de p (alvo entre 3 e 20% MVC)


def registrar(ganhos, base='vl_final'):
    R = copy.deepcopy(rf.REFERENCIAS[base]); R['ganhos'] = {int(c): float(v) for c, v in ganhos.items()}
    R['descricao'] = 'pool v2: 20 células, músculo calibrado no VL, limiares exponenciais 0,39–78,7% MVC'
    rf.REFERENCIAS['vl20'] = R


def limiares_comando(sim, fator=3.):
    """Comando em que cada célula (ganho 1) é recrutada numa rampa lenta até fator × nível de calibração (semente 1)."""
    registrar({c: 1. for c in rf.CELULAS})
    L = fator * rf.REFERENCIAS['vl_final']['nivel_calibracao_20']
    tr, P = pr.simular_pool(sim, 'vl20', 1, protocol='perfil', ramp_s=10., plateau_s=0., knots=[[0, 0], [1, 0], [11, L], [21, 0], [22, 0]])
    return {c: (L * (tr[c][0] - 1) / 10 if len(tr[c]) else None) for c in rf.CELULAS}


def ganhos_de(p, th):
    a = rf.RT_ALVO; c0 = rf.CELULAS[0]
    return {c: (th[c] / th[c0]) * (a[c0] / a[c]) ** p for c in rf.CELULAS}


def rt_estratos(sim, knots):
    P0 = dict(protocol='perfil', ramp_s=10., plateau_s=0., knots=knots)
    trs, Fs = [], []
    for sd in SEM_CTRL:
        tr, P = pr.simular_pool(sim, 'vl20', sd, **P0); t, F = pr.forca(tr, P); trs.append(tr); Fs.append(F)
    Fm = pr.suavizar(np.mean(Fs, axis=0)); ip = int(np.argmax(Fm)); rt = {}
    for c in rf.CELULAS:
        ts = [tr[c][0] for tr in trs if len(tr[c]) >= 3 and tr[c][0] < t[ip]]
        if len(ts) >= 2: rt[c] = float(np.interp(np.mean(ts), t[:ip + 1], Fm[:ip + 1]))
    return rt


def avaliar_p(sim, p, th, knots, log):
    registrar(ganhos_de(p, th))
    kb = np.array(knots); tk, vk = kb[:, 0], kb[:, 1]
    vk, _ = ev.pre_escala(sim, 'vl20', tk, vk, log)
    knots, hist = pr.seguir_forca(sim, 'vl20', ALVO, 10., 0., lambda t: np.interp(t, tk, vk), seed=SEM_CTRL, max_it=3, paciencia=2, monotono=True, log=log)
    rt = rt_estratos(sim, knots); a = rf.RT_ALVO
    sel = [c for c in rf.CELULAS if FAIXA[0] <= a[c] < FAIXA[1]]
    d = [np.log(rt[c] / a[c]) if c in rt else np.log(PICO * 1.5 / a[c]) for c in sel]   # não recrutado conta como tarde
    acima = [c for c in rf.CELULAS if a[c] >= PICO and c in rt]
    return float(np.median(d)), float(np.median(np.abs(d))), rt, knots, acima, min(h['rms'] for h in hist)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, required=True); ap.add_argument('--saida', type=Path, required=True)
    ap.add_argument('--processos', type=int, default=2); a = ap.parse_args()
    out = a.saida.resolve(); out.mkdir(parents=True, exist_ok=True); log = lambda s: print(s, flush=True)
    sim = Simulador(a.powers.resolve(), out, a.processos); t0 = time.perf_counter()
    est_f = out / 'pool20_p.json'; est = json.loads(est_f.read_text()) if est_f.is_file() else {}
    if 'th' not in est:
        th = limiares_comando(sim, 3.); falt = [c for c in rf.CELULAS if th[c] is None]
        if falt:   # células grandes: rampa mais alta
            th2 = limiares_comando(sim, 12.); th.update({c: th2[c] for c in falt})
        est['th'] = th; est['aval'] = []; est_f.write_text(json.dumps(est))
    th = {int(c): v for c, v in est['th'].items()}
    log('  limiar de comando (ganho 1): ' + ' '.join(f'{c}:{v:.2f}' for c, v in th.items()))
    knots = est.get('knots') or [[float(x), float(v)] for x, v in zip(np.arange(0, 22.01, pr.PASSO_NO_S),
                                  pr.alvo_triangulo(np.arange(0, 22.01, pr.PASSO_NO_S), 1.7 * rf.REFERENCIAS['vl_final']['nivel_calibracao_20']))]
    lo, hi = est.get('lo'), est.get('hi'); p = est.get('p_prox', 0.3)
    while len(est['aval']) < MAX_AVAL:
        vies, erro, rt, knots, acima, rms = avaliar_p(sim, p, th, knots, log)
        log(f'  p = {p:.3f}: viés mediano log(RT/alvo) {vies:+.3f}; erro |log| {erro:.3f}; força RMS {rms:.2f}; recrutados acima de 20%: {acima}; RT ' +
            ' '.join(f"{c}:{rt.get(c, float('nan')):.1f}/{rf.RT_ALVO[c]:.1f}" for c in rf.CELULAS))
        est['aval'].append(dict(p=p, vies=vies, erro=erro, rt=rt, knots=knots, acima=acima, rms=rms))
        if vies > 0: hi = p          # estratos tarde → p menor (limiares de comando mais próximos)
        else: lo = p
        p = (lo + hi) / 2 if (lo is not None and hi is not None) else (p * 0.7 if vies > 0 else p * 1.4)
        est.update(lo=lo, hi=hi, p_prox=p, knots=knots); est_f.write_text(json.dumps(est, default=float))
        if abs(vies) < 0.08: break
    m = min(est['aval'], key=lambda e: abs(e['vies']))
    g = ganhos_de(m['p'], th)
    log(f"escolhido p = {m['p']:.3f} (viés {m['vies']:+.3f}, erro {m['erro']:.3f}); ganhos " + ' '.join(f'{c}:{v:.3f}' for c, v in g.items()))
    (out / 'referencia_vl20.json').write_text(json.dumps(dict(ganhos=g, p=m['p'], knots=m['knots'], rt=m['rt'], vies=m['vies'], erro=m['erro'],
                                                               th=th, RT_alvo=rf.RT_ALVO), indent=1, default=float))
    log(f'Concluído em {(time.perf_counter() - t0) / 60:.0f} min')


if __name__ == '__main__':
    main()
