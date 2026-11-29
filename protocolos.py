# -*- coding: utf-8 -*-
"""Protocolos: simulação do pool, força (% MVC) e controle iterativo do comando para seguir um alvo de força.

Controle iterativo (iterative learning control, [EXT]): o comando é um perfil linear por nós (a cada 0,5 s).
A cada tentativa, cada nó é multiplicado por 1 + κ·(alvo − força suavizada 0,15 s depois)/max(alvo, 2),
limitado a ×[0,75; 1,35]; devolve a tentativa de menor erro RMS da força suavizada (0,5 s). Imita o
feedback visual das tarefas experimentais (a força segue o alvo); não é um controlador fisiológico.
"""
import functools
import numpy as np
import referencia as rf
import musculo as mm
from motoneuronio import duration_ms, phases_s

PASSO_NO_S, KAPPA, LIM, ATRASO_S = 0.5, 0.8, (0.75, 1.35), 0.15


def simular_pool(sim, ref, seed, **protocolo):
    Ps = {c: rf.parametros(ref, c, seed, **protocolo) for c in rf.CELULAS}
    S = dict(zip(Ps, sim.run(list(Ps.values()))))
    return {c: (S[c] / 1000 if S[c] is not None else np.array([])) for c in rf.CELULAS}, Ps[rf.CELULAS[0]]


def forca_media(sim, ref, seeds, **protocolo):
    """Força (% MVC) média sobre várias sementes, numa única chamada paralela. Devolve (t, F_media)."""
    Ps = {(sd, c): rf.parametros(ref, c, sd, **protocolo) for sd in seeds for c in rf.CELULAS}
    S = dict(zip(Ps, sim.run(list(Ps.values()))))
    Fs = []
    for sd in seeds:
        tr = {c: (S[(sd, c)] / 1000 if S[(sd, c)] is not None else np.array([])) for c in rf.CELULAS}
        t, F = forca(tr, Ps[(sd, rf.CELULAS[0])]); Fs.append(F)
    return t, np.mean(Fs, axis=0)


@functools.lru_cache(maxsize=1)
def mvc():
    m = rf.MUSCULO
    taxa = m['taxa_MVC'] if m.get('taxa_MVC') else [m['mvc_a'] + m['mvc_b'] * (100. - rf.RT_ALVO[c]) for c in rf.CELULAS]
    return mm.mvc(len(rf.CELULAS), rf.N_UNIDADES, taxa=taxa, R_P=m['R_P'], T_L_ms=m['T_L_ms'], R_T=m['R_T'])


def forca(trens, P):
    m = rf.MUSCULO; t = np.arange(0, duration_ms(P) / 1000, 1 / mm.FS)
    F, _ = mm.forca_pool(trens, list(rf.CELULAS), rf.N_UNIDADES, t, R_P=m['R_P'], T_L_ms=m['T_L_ms'], R_T=m['R_T'])
    return t, 100 * F / mvc()


def suavizar(F, janela_s=0.5):
    k = int(janela_s * mm.FS); return np.convolve(F, np.ones(k) / k, 'same')


def alvo_triangulo(t, pico, subida_s=10.):
    """Triângulo de Guo et al. 2024: repouso 1 s, subida e descida de 'subida_s' até 'pico' % MVC."""
    return np.interp(t, [0, 1, 1 + subida_s, 1 + 2 * subida_s, 1e9], [0, 0, pico, 0, 0])


def alvo_trapezio(t, nivel, rampa_s, plato_s=20.):
    """Trapézio de Avrillon et al. 2024 (rampa 5% MVC/s, platô 20 s)."""
    return np.interp(t, [0, 1, 1 + rampa_s, 1 + rampa_s + plato_s, 1 + 2 * rampa_s + plato_s, 1e9], [0, 0, nivel, nivel, 0, 0])


def isotonica(y, crescente=True):
    """Regressão isotônica (pool adjacent violators): a sequência monótona mais próxima de y (mínimos quadrados)."""
    y = np.asarray(y, float) if crescente else -np.asarray(y, float)
    blocos = []                                   # [soma, n]
    for v in y:
        blocos.append([v, 1])
        while len(blocos) > 1 and blocos[-2][0] / blocos[-2][1] > blocos[-1][0] / blocos[-1][1]:
            s2, n2 = blocos.pop(); blocos[-1][0] += s2; blocos[-1][1] += n2
    out = np.concatenate([[s_ / n_] * n_ for s_, n_ in blocos])
    return out if crescente else -out


def monotonizar(vk, Tk):
    """Comando que só sobe enquanto o alvo sobe e só desce enquanto o alvo desce (tarefa de seguir um
    triângulo/trapézio). Evita o 'pico' inicial que recrutava quase todo o pool de uma vez."""
    vk = np.array(vk, float); ip = int(np.argmax(Tk)); ip2 = len(Tk) - 1 - int(np.argmax(Tk[::-1]))   # início/fim do topo
    vk[:ip + 1] = isotonica(vk[:ip + 1], True)
    vk[ip2:] = isotonica(vk[ip2:], False)
    return np.maximum(vk, 0)


def seguir_forca(sim, ref, alvo, rampa_s, plato_s, comando_ini, seed=1, max_it=6, tol=1.0, log=print, paciencia=None,
                 monotono=False):
    """alvo(t) em % MVC; comando_ini(t) em multex (palpite inicial). Devolve (nós, histórico).
    paciencia: para se o erro não melhorar nas últimas 'paciencia' iterações (None = sempre vai até max_it).
    seed: um inteiro (segue a força dessa semente) ou uma tupla de sementes (segue a força MÉDIA delas: o comando
    passa a controlar a força esperada, sem 'aprender' a flutuação de uma realização do ruído)."""
    P0 = dict(protocol='perfil', ramp_s=rampa_s, plateau_s=plato_s)
    dur = duration_ms(dict(protocol='perfil', ramp_s=rampa_s, plateau_s=plato_s)) / 1000
    tk = np.round(np.arange(0, dur + 1e-9, PASSO_NO_S), 4); Tk = alvo(tk); vk = comando_ini(tk)
    if monotono: vk = monotonizar(vk, Tk)
    hist = []
    for it in range(max_it + 1):
        knots = [[float(x), float(v)] for x, v in zip(tk, vk)]
        if isinstance(seed, (tuple, list)):
            t, F = forca_media(sim, ref, seed, knots=knots, **P0)
        else:
            tr, P = simular_pool(sim, ref, seed, knots=knots, **P0); t, F = forca(tr, P)
        Fs = suavizar(F); T = alvo(t); m = T > 0.5
        rms = float(np.sqrt(np.mean((Fs[m] - T[m]) ** 2)))
        hist.append(dict(it=it, rms=rms, knots=knots, pico=float(Fs.max())))
        log(f'    {ref} iteração {it}: erro RMS (força suavizada, alvo > 0,5%) {rms:.2f}% MVC; pico {Fs.max():.1f}%')
        if rms < tol or it == max_it: break
        if paciencia and it >= paciencia and min(h['rms'] for h in hist[-paciencia:]) >= min(h['rms'] for h in hist[:-paciencia]):
            log(f'    sem melhora em {paciencia} iterações: parando'); break
        Fk = np.interp(tk + ATRASO_S, t, Fs); act = Tk > 0.5; corr = np.ones_like(vk)
        corr[act] = np.clip(1 + KAPPA * (Tk[act] - Fk[act]) / np.maximum(Tk[act], 2.), *LIM)
        vk = vk * corr
        if monotono: vk = monotonizar(vk, Tk)
    best = min(hist, key=lambda h: h['rms']); log(f'    melhor iteração {best["it"]} (RMS {best["rms"]:.2f})')
    return best['knots'], hist


def fases(P):
    return phases_s(P)
