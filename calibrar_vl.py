# -*- coding: utf-8 -*-
"""Modelo jovem do VASTO LATERAL (Avrillon et al. 2024, tarefa 'KE'): uma única referência, com cada escolha
justificada por dados.

ESTÁGIO 1 — triagem de β (razão inibição/excitação, que os alvos de unidade única não determinam):
  para cada β em BETAS, parâmetros intrínsecos interpolados (média geométrica) entre as calibrações vl_b0 e vl_b1;
  ganhos de entrada por célula que espalham o recrutamento ao longo da rampa (espalhar_trap; alvos tirados dos
  limiares das unidades identificadas pelo HDsEMG mostraram-se inviáveis, porque os 10 estratos representam o pool
  inteiro e o HDsEMG amostra sobretudo as unidades maiores); força seguida no trapézio de 20% MVC (rampa 4 s, platô 20 s);
  ΔF por pares (Hassan 2020, mesmo código dos dados) com 3 sementes. β* = interpolação de ΔF(β) no alvo humano
  (mediana entre participantes, VL 20% MVC). O ΔF de Guo NÃO é usado: continua sendo teste independente.
ESTÁGIO 2 — calibração da célula 0 com β*: busca por coordenadas sobre AHP (gk e τ), corrente lenta de K, ruído e
  entrada comum; perda = soma dos z² de CV, queda no platô, taxa no recrutamento e (peso ½) taxa no desrecrutamento,
  em 10, 20 e 30% MVC AO MESMO TEMPO (média de 2 sementes, dt 0,0125); o nível de cada contração é ajustado pela
  taxa no platô.
ESTÁGIO 3 — ganhos finais (como no estágio 1) com os parâmetros calibrados; verificação do ΔF (3 sementes) e da
  relação taxa no platô × limiar (humanos: cai de ~13 para ~9 pps entre limiares 0–5% e 15–20% MVC).
Saída: PASTA_SAIDA/estado.json (retomável: as simulações ficam em cache), referencia_vl_final.json,
RELATORIO_CALIBRACAO_VL.md, figura_calibracao_vl.png.
Uso: python calibrar_vl.py --powers <ModelDB 183949 compilado> --avrillon <saída de analisar_avrillon.py> [--estagio 1|2|3|tudo]
"""
from pathlib import Path
import argparse, csv, json, os, sys, time
import numpy as np

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI)); sys.path.insert(1, str(AQUI / 'proveniencia' / 'scripts_calibracao'))
import referencia as rf                    # noqa: E402
import protocolos as pr                    # noqa: E402
import analise as an                       # noqa: E402
import motoneuronio as mn                  # noqa: E402
import calibrar_modelo as cm               # noqa: E402  (só para os alvos de Avrillon)

# ===================== CONFIGURAÇÃO =====================
PASTA_POWERS = Path('CAMINHO/PARA/Discharge_hysteresis')
PASTA_AVRILLON = Path('../dados_avrillon_derivados')
PASTA_SAIDA = AQUI / 'resultados_calibracao_vl'
N_PROCESSOS = max(1, (os.cpu_count() or 2) // 2)
BETAS = (1e-4, 0.25, 0.5, 0.75, 1.0)
NIVEIS = (10, 20, 30)
SEM_CAL, DT_CAL = (1, 2), 0.0125
SEM_DF = (1, 2, 3, 4, 5)
CICLOS_GANHO = 4
PESOS = dict(CV=1., drop=1., rec_rate=1., des_rate=0.5)
# =========================================================
log = lambda s: print(s, flush=True)
_n = lambda v: '—' if v is None or not np.isfinite(v) else f'{v:.3g}'


# ---------------------------------------------------------------- alvos
def alvos_vl(pasta):
    T = cm.alvos(pasta, 'KE')
    U = list(csv.DictReader(open(Path(pasta) / 'unidades.csv', encoding='utf-8-sig')))
    excl = {r['file'] for r in csv.DictReader(open(Path(pasta) / 'resumo_por_arquivo.csv', encoding='utf-8-sig'))
            if 'signal.Dischargetimes' in r.get('source_field', '')}
    U = [u for u in U if u['task'] == 'KE' and int(float(u['level_pctMVC'])) == 20 and u['file'] not in excl and u['rec_phase'] == 'subida']
    rt = np.array([float(u['RT_pctMVC']) for u in U])
    q = np.percentile(rt, [100 * (k + 0.5) / len(rf.CELULAS) for k in range(len(rf.CELULAS))])
    bins = [(0, 5), (5, 10), (10, 15), (15, 21)]
    tx = []
    for lo, hi in bins:
        v = [float(u['plateau_rate_pps']) for u in U if lo <= float(u['RT_pctMVC']) < hi and u['plateau_rate_pps'] not in ('', 'nan', 'None')]
        tx.append(dict(faixa=f'{lo}-{min(hi, 20)}', n=len(v), mediana=float(np.median(v)) if v else None))
    return T, dict(RT_alvo={c: float(v) for c, v in zip(rf.CELULAS, q)}, n_unidades=len(rt), taxa_por_limiar=tx)


# ---------------------------------------------------------------- célula 0 (calibração)
def base_cel(th, beta):
    return dict(km_scale=th['km_scale'], ahp_gk_scale=th['ahp_gk_scale'], ahp_tau_scale=th.get('ahp_tau_scale', 1.),
                std_e=th['std_e'], common_sd=th['common_sd'], inib_ratio=beta, tau_e=20., common_tau=20.)


def avaliar_celula(sim, th, beta, T, niveis, L0, seeds, dt, tol=0.2, maxit=5):
    """Ajusta, em paralelo (lockstep), o nível de cada contração pela taxa no platô (média das sementes)."""
    b = base_cel(th, beta); L = dict(L0); hist = {l: [] for l in niveis}; feito = {l: False for l in niveis}; res = {}
    for it in range(maxit + 1):
        ls = [l for l in niveis if not feito[l]]
        if not ls: break
        Ps = [(l, mn.params(**b, protocol='trapezio', level=L[l], ramp_s=l / 5., plateau_s=20., seed=sd, dt=dt)) for l in ls for sd in seeds]
        S = sim.run([P for _, P in Ps])
        for l in ls:
            ms = [an.metrics(s, P) for (ll, P), s in zip(Ps, S) if ll == l]
            r = float(np.nanmean([m['plateau_rate'] for m in ms])) if any(np.isfinite(m['plateau_rate']) for m in ms) else np.nan
            hist[l].append((L[l], r, ms)); alvo = T[l]['plateau_rate']['median']
            if (np.isfinite(r) and abs(r - alvo) <= tol) or it == maxit: feito[l] = True; continue
            hh = [h for h in hist[l] if np.isfinite(h[1])]
            if len(hh) >= 2 and hh[-1][1] != hh[-2][1]:
                (L1, r1, _), (L2, r2, _) = hh[-2], hh[-1]; Ln = L2 + (alvo - r2) * (L2 - L1) / (r2 - r1)
            elif hh: Ln = hh[-1][0] * (1 + 0.25 * np.sign(alvo - hh[-1][1]))
            else: Ln = L[l] * 1.3
            L[l] = float(round(np.clip(Ln, 0.6 * L[l], 1.6 * L[l]), 4))
    for l in niveis:
        best = min(hist[l], key=lambda h: abs(h[1] - T[l]['plateau_rate']['median']) if np.isfinite(h[1]) else 1e9)
        ms = best[2]
        res[l] = dict(level=best[0], media={k: float(np.nanmean([m[k] for m in ms])) if any(np.isfinite(m[k]) for m in ms) else None
                                            for k in ('plateau_rate', 'CV', 'drop', 'rec_rate', 'des_rate')})
    return res


def perda(res, T):
    tot, z = 0., {}
    for l, r in res.items():
        for k, w in PESOS.items():
            if k not in T[l] or r['media'].get(k) is None: continue
            zz = (r['media'][k] - T[l][k]['median']) / T[l][k]['scale']; z[f'{k}_{l}'] = zz; tot += w * zz * zz
    return float(tot), z


def calibrar(sim, T, beta, x0, L0, est):
    x = dict(x0); x.setdefault('ahp_tau_scale', 1.0)
    passos = [dict(ahp_gk_scale=1.08, ahp_tau_scale=1.2, km_scale=1.2, common_sd=1.25, std_e=1.15),
              dict(ahp_gk_scale=1.04, ahp_tau_scale=1.1, km_scale=1.1, common_sd=1.12, std_e=1.07)]
    hist = []
    def ev(xx, Ls):
        r = avaliar_celula(sim, xx, beta, T, NIVEIS, Ls, SEM_CAL, DT_CAL); P, z = perda(r, T)
        hist.append(dict(theta=xx, perda=P, z=z, niveis=r))
        log(f"    perda {P:7.3f}  " + ' '.join(f'{k}={v:.3g}' for k, v in xx.items()) + ' | ' +
            ' '.join(f"{l}%: " + ' '.join(f"{k} {_n(r[l]['media'].get(k))}" for k in ('rec_rate', 'CV', 'drop', 'des_rate')) for l in NIVEIS))
        return P, {l: r[l]['level'] for l in NIVEIS}, r
    best, Lb, rb = ev(x, L0)
    for pp in passos:
        for par, f in pp.items():
            for c in (x[par] / f, x[par] * f):
                xx = dict(x); xx[par] = float(round(c, 6)); P, Lc, rc = ev(xx, Lb)
                if P < best: best, x, Lb, rb = P, xx, Lc, rc; break
            log(f'  {par:13s} -> {x[par]:.4g}   perda {best:.3f}')
        est['calibracao'] = dict(beta=beta, theta=x, perda=best, niveis=rb, historico=hist)
    return x, best, Lb, rb


# ---------------------------------------------------------------- pool (trapézio de 20% MVC)
ALVO = lambda t: pr.alvo_trapezio(t, 20., 4., 20.)


def registrar(nome, th, beta, ganhos, L20):
    rf.REFERENCIAS[nome] = dict(descricao=nome, inib_ratio=beta, ahp_gk_scale=th['ahp_gk_scale'],
                                ahp_tau_scale=th.get('ahp_tau_scale', 1.), km_scale=th['km_scale'], std_e=th['std_e'],
                                common_sd=th['common_sd'], ganhos={int(c): float(v) for c, v in ganhos.items()},
                                ganho_linear_ref=0.0, nivel_calibracao_20=L20)


def pre_escala(sim, nome, tk, vk, passos=6):
    s, lo, hi = 1.0, None, None
    for i in range(passos):
        knots = [[float(a), float(v * s)] for a, v in zip(tk, vk)]
        tr, P = pr.simular_pool(sim, nome, 1, protocol='perfil', ramp_s=4., plateau_s=20., knots=knots)
        t, F = pr.forca(tr, P); Fs = pr.suavizar(F); fp = float(Fs[(t > 7) & (t < 19)].mean())
        log(f'      pré-escala {i}: ×{s:.3f} → força no platô {fp:.1f}% MVC')
        if abs(fp - 20) < 2.5: break
        if fp < 20: lo = s
        else: hi = s
        s = (lo + hi) / 2 if lo and hi else (s * 1.6 if fp < 0.5 else s * float(np.clip((20 / fp) ** 0.8, 0.6, 1.6)))
    return vk * s


def ajustar_ganhos(sim, nome, RT_alvo, knots):
    R = rf.REFERENCIAS[nome]; melhor = None; hist = []
    for ciclo in range(CICLOS_GANHO + 1):
        tk = np.array([k[0] for k in knots]); vk = np.array([k[1] for k in knots])
        knots, _ = pr.seguir_forca(sim, nome, ALVO, 4., 20., lambda t: np.interp(t, tk, vk), seed=1, max_it=3,
                                   paciencia=2, monotono=True, log=lambda s: None)
        tr, P = pr.simular_pool(sim, nome, 1, protocol='perfil', ramp_s=4., plateau_s=20., knots=knots)
        t, F = pr.forca(tr, P); Fs = pr.suavizar(F)
        rt = {c: (float(np.interp(tr[c][0], t, Fs)) if len(tr[c]) >= 10 else None) for c in rf.CELULAS}
        tk = np.array([k[0] for k in knots]); vk = np.array([k[1] for k in knots]); cmd = lambda x: float(np.interp(x, tk, vk))
        erros, novo = [], dict(R['ganhos'])
        for c in rf.CELULAS:
            ta = 1 + 4 * RT_alvo[c] / 20.
            if rt[c] is None: novo[c] *= 1.2; continue
            erros.append(abs(rt[c] - RT_alvo[c]))
            if c == rf.CELULAS[0]: continue
            novo[c] = R['ganhos'][c] * float(np.clip((cmd(tr[c][0]) / max(cmd(min(ta, 4.99)), 1e-9)) ** 0.8, 0.6, 1.6))
        e = float(np.median(erros)) if erros else 99.
        hist.append(dict(ciclo=ciclo, erro_mediano_pctMVC=e, RT={c: rt[c] for c in rf.CELULAS}, ganhos=dict(R['ganhos'])))
        log(f'      ciclo {ciclo}: erro mediano do limiar {e:.2f}% MVC; RT ' + ' '.join('—' if rt[c] is None else f'{rt[c]:.1f}' for c in rf.CELULAS))
        if melhor is None or e < melhor[0] - 0.05: melhor = (e, dict(R['ganhos']), knots)
        if e < 1.0 or ciclo == CICLOS_GANHO: break
        R['ganhos'] = novo
    R['ganhos'] = melhor[1]
    return melhor[2], melhor[0], hist


def avaliar_trap(sim, nome, knots, seeds):
    out = []
    for sd in seeds:
        tr, P = pr.simular_pool(sim, nome, sd, protocol='perfil', ramp_s=4., plateau_s=20., knots=knots)
        t, F = pr.forca(tr, P); Fs = pr.suavizar(F)
        rows = an.deltaF_pairs({c: tr[c] * 1000 for c in rf.CELULAS}, P)
        v = [r for r in rows if r['valid']]; tests = sorted({r['test'] for r in v})
        dft = [float(np.mean([r['DeltaF_pps'] for r in v if r['test'] == x])) for x in tests]
        unid = []
        for c in rf.CELULAS:
            s = tr[c]
            if len(s) < 10: continue
            Pc = rf.parametros(nome, c, sd, protocol='perfil', ramp_s=4., plateau_s=20., knots=knots)
            m = an.metrics(s * 1000, Pc); unid.append(dict(cell=c, RT=float(np.interp(s[0], t, Fs)), plateau_rate=m['plateau_rate']))
        m = (t > 7) & (t < 19)
        out.append(dict(seed=sd, DeltaF=float(np.mean(dft)) if dft else None, n_testes=len(dft), unidades=unid,
                        forca_plato=float(Fs[m].mean()), rms_plato=float(np.sqrt(np.mean((Fs[m] - 20) ** 2)))))
    return out


FMAX = 0.9


def espalhar_trap(sim, nome, th, beta, L20, a):
    """Ganhos por célula que espalham o recrutamento ao longo da rampa de 4 s (mesma regra de controle_forca.espalhar):
    limiar efetivo θ_i medido com ganho linear 1 + a·i/19; estrato k recrutado à fração f_k da rampa (de f_0 da célula 0
    até FMAX), preservando a ordem. (Alvos tirados dos limiares das unidades identificadas são inviáveis: ver relatório.)"""
    for _ in range(4):
        lin = {c: 1. + a * c / 19. for c in rf.CELULAS}; registrar(nome, th, beta, lin, L20)
        tr, P = pr.simular_pool(sim, nome, 1, protocol='trapezio', level=L20, ramp_s=4., plateau_s=20.)
        if all(len(tr[c]) >= 10 for c in rf.CELULAS): break
        a *= 1.5
    th_ = {c: lin[c] * L20 * (tr[c][0] - 1.) / 4. for c in rf.CELULAS}
    f0 = max(th_[rf.CELULAS[0]] / L20, 0.02); n = len(rf.CELULAS)
    f = {c: f0 + (FMAX - f0) * k / (n - 1) for k, c in enumerate(rf.CELULAS)}
    g = {c: max(th_[c] / (L20 * f[c]), 1.) for c in rf.CELULAS}; g[rf.CELULAS[0]] = 1.
    return g, a


def pool_completo(sim, nome, th, beta, L20, a0, RT_alvo=None):
    g, a = espalhar_trap(sim, nome, th, beta, L20, a0)
    registrar(nome, th, beta, g, L20)
    dur = mn.duration_ms(dict(protocol='perfil', ramp_s=4., plateau_s=20.)) / 1000
    tk = np.round(np.arange(0, dur + 1e-9, pr.PASSO_NO_S), 4); vk = 1.3 * L20 * ALVO(tk) / 20.
    vk = pre_escala(sim, nome, tk, vk)
    knots, hist = pr.seguir_forca(sim, nome, ALVO, 4., 20., lambda t: np.interp(t, tk, vk), seed=1, max_it=5,
                                  paciencia=2, monotono=True, log=lambda s: None)
    av = avaliar_trap(sim, nome, knots, SEM_DF)
    d = [x['DeltaF'] for x in av if x['DeltaF'] is not None]
    rts = sorted(u['RT'] for x in av for u in x['unidades'])
    log("      ganhos: " + ' '.join(f'{v:.2f}' for v in g.values()) + f"; força no platô {np.mean([x['forca_plato'] for x in av]):.1f}% MVC; "
        f"limiares {rts[0]:.1f}–{rts[-1]:.1f}% MVC" if rts else '')
    return dict(beta=beta, theta=th, L20=L20, a=a, ganhos=g, knots=knots, controle=[{k: v for k, v in h.items() if k != 'knots'} for h in hist],
                avaliacoes=av, DeltaF=float(np.mean(d)) if d else None, erro_limiar=None,
                DeltaF_dp=float(np.std(d, ddof=1)) if len(d) > 1 else None, n_testes=sum(x['n_testes'] for x in av))


# ---------------------------------------------------------------- estágios
def interp_theta(beta):
    a, b = rf.REFERENCIAS['vl_b0'], rf.REFERENCIAS['vl_b1']; w = float(np.clip(beta, 0, 1))
    g = lambda k: float(a[k] ** (1 - w) * b[k] ** w)
    th = {k: g(k) for k in ('ahp_gk_scale', 'km_scale', 'std_e', 'common_sd')}; th['ahp_tau_scale'] = 1.0
    gan = {c: float(a['ganhos'][c] ** (1 - w) * b['ganhos'][c] ** w) for c in rf.CELULAS}
    L = float(a['nivel_calibracao_20'] ** (1 - w) * b['nivel_calibracao_20'] ** w)
    return th, gan, L


def estagio1(sim, T, X, est, salvar):
    tri = est.setdefault('triagem', {})
    for beta in BETAS:
        k = f'{beta:g}'
        if k in tri: log(f'[triagem β={k}] (já feita)'); continue
        log(f'[triagem β={k}]'); t0 = time.perf_counter()
        th, gan, L = interp_theta(beta)
        r = avaliar_celula(sim, th, beta, T, (20,), {20: L}, (1,), 0.025); L20 = r[20]['level']
        a0 = float(rf.REFERENCIAS['vl_b0']['ganho_linear_ref'] ** (1 - min(beta, 1)) * rf.REFERENCIAS['vl_b1']['ganho_linear_ref'] ** min(beta, 1))
        res = pool_completo(sim, f'tri_{k}', th, beta, L20, a0)
        tri[k] = res; salvar()
        log(f'  ΔF = {res["DeltaF"]} ± {res["DeltaF_dp"]} ({res["n_testes"]} testes); {(time.perf_counter() - t0) / 60:.0f} min')
    # β*: ajuste quadrático de ΔF(β) (ponderado pelo erro padrão entre sementes) resolvido no alvo humano.
    # Usar a 1ª travessia de pontos ruidosos escolheria arbitrariamente entre raízes; o ajuste suaviza o ruído.
    alvo = T[20]['DeltaF']['median']
    pts = sorted((float(k), v['DeltaF'], (v['DeltaF_dp'] or 0.5) / np.sqrt(max(len([a for a in v['avaliacoes'] if a['DeltaF'] is not None]), 1)))
                 for k, v in tri.items() if v['DeltaF'] is not None)
    b_, d_, e_ = (np.array(x) for x in zip(*pts))
    coef = np.polyfit(b_, d_, 2, w=1 / np.maximum(e_, 0.05))
    grid = np.linspace(0, 1, 1001); fit = np.polyval(coef, grid)
    raizes = [float(grid[i]) for i in range(1000) if (fit[i] - alvo) * (fit[i + 1] - alvo) <= 0]
    bstar = raizes[-1] if raizes else float(grid[np.argmin(abs(fit - alvo))])
    if not raizes: log('  ATENÇÃO: alvo de ΔF fora da faixa ajustada')
    eps = float(np.median(e_)); compat = grid[abs(fit - alvo) <= eps]
    est['beta_escolhido'] = round(bstar, 3); est['DeltaF_alvo'] = alvo
    est['beta_ajuste'] = dict(coef=[float(c) for c in coef], raizes=raizes, faixa_compativel=[float(compat.min()), float(compat.max())] if len(compat) else None,
                              erro_padrao_mediano=eps)
    salvar()
    log(f'  β* = {est["beta_escolhido"]} (ΔF alvo {alvo:.2f}; triagem: ' + ', '.join(f'β {b:g}: {d:.2f}±{e:.2f}' for b, d, e in pts) +
        f'; faixa compatível ±1 EP: {est["beta_ajuste"]["faixa_compativel"]})')


def estagio2(sim, T, est, salvar):
    beta = est['beta_escolhido']; th, gan, L = interp_theta(beta)
    log(f'[calibração multinível, β = {beta}]')
    L0 = {l: L * (l / 20.) ** 0.5 for l in NIVEIS}
    x, P, Lb, rb = calibrar(sim, T, beta, th, L0, est)
    est['calibracao'].update(theta=x, perda=P, niveis=rb, levels=Lb); salvar()


def estagio3(sim, T, X, est, salvar):
    beta = est['beta_escolhido']; th = est['calibracao']['theta']; L20 = est['calibracao']['niveis']['20' if '20' in est['calibracao']['niveis'] else 20]['level']
    k = min(est['triagem'], key=lambda kk: abs(float(kk) - beta)); a0 = est['triagem'][k]['a']
    log('[ganhos finais e verificação]')
    res = pool_completo(sim, 'vl_final', th, beta, L20, a0)
    est['final'] = res; salvar()
    ref = dict(descricao=f'vasto lateral (Avrillon 2024); β = {beta} escolhido pelo ΔF de Avrillon; calibração em 10/20/30% MVC',
               inib_ratio=beta, ahp_gk_scale=th['ahp_gk_scale'], ahp_tau_scale=th.get('ahp_tau_scale', 1.), km_scale=th['km_scale'],
               std_e=th['std_e'], common_sd=th['common_sd'], nivel_calibracao_20=L20, perda_calibracao=est['calibracao']['perda'],
               ganhos={int(c): round(float(v), 6) for c, v in res['ganhos'].items()}, ganho_linear_ref=0.0)
    (OUT / 'referencia_vl_final.json').write_text(json.dumps(ref, indent=1), encoding='utf-8')
    log(f'  ΔF final {res["DeltaF"]} (alvo {est["DeltaF_alvo"]:.2f})')


def relatorio(T, X, est):
    f = lambda v, d=2: '—' if v is None or (isinstance(v, float) and not np.isfinite(v)) else f'{v:.{d}f}'
    L = ['# Modelo jovem do vasto lateral — calibração', '', f"Unidades do VL a 20% MVC (Avrillon): {X['n_unidades']} recrutadas na subida.", '',
         '## Triagem de β', '', '| β | ΔF trapézio 20% (pps) | testes |', '|---|---|---|']
    for k, v in sorted(est.get('triagem', {}).items(), key=lambda kv: float(kv[0])):
        L.append(f"| {k} | {f(v['DeltaF'])} ± {f(v['DeltaF_dp'])} | {v['n_testes']} |")
    if 'beta_escolhido' in est:
        L += ['', f"Alvo (Avrillon, VL 20% MVC, mediana entre participantes): {est['DeltaF_alvo']:.2f} pps → **β = {est['beta_escolhido']}**"]
    if 'calibracao' in est:
        c = est['calibracao']; L += ['', '## Calibração multinível (célula 0, média de 2 sementes, dt 0,0125)', '',
                                     'Parâmetros: ' + ', '.join(f'{k} = {v:.4g}' for k, v in c['theta'].items()) + f"; perda {c['perda']:.2f}", '',
                                     '| Nível | Métrica | Humanos (VL) [IQR] | Modelo |', '|---|---|---|---|']
        for l in NIVEIS:
            r = c['niveis'].get(l) or c['niveis'].get(str(l))
            for k in ('plateau_rate', 'CV', 'drop', 'rec_rate', 'des_rate'):
                if k in T[l]:
                    L.append(f"| {l}% | {k} | {f(T[l][k]['median'], 3)} [{f(T[l][k]['q25'], 3)}–{f(T[l][k]['q75'], 3)}] | {f(r['media'].get(k), 3)} |")
    if 'final' in est:
        fi = est['final']; L += ['', '## Verificação final (pool, trapézio 20% MVC, 3 sementes)', '',
                                 f"ΔF = {f(fi['DeltaF'])} ± {f(fi['DeltaF_dp'])} pps ({fi['n_testes']} testes); alvo {est['DeltaF_alvo']:.2f}", '',
                                 '| Faixa de limiar (% MVC) | Taxa no platô humanos | Modelo | n modelo |', '|---|---|---|---|']
        uu = [u for a in fi['avaliacoes'] for u in a['unidades']]
        for b in X['taxa_por_limiar']:
            lo, hi = [float(x) for x in b['faixa'].split('-')]
            v = [u['plateau_rate'] for u in uu if lo <= u['RT'] < (hi if hi < 20 else 99) and np.isfinite(u['plateau_rate'])]
            L.append(f"| {b['faixa']} | {f(b['mediana'])} | {f(float(np.median(v)) if v else None)} | {len(v)} |")
    (OUT / 'RELATORIO_CALIBRACAO_VL.md').write_text('\n'.join(L) + '\n', encoding='utf-8')


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, default=PASTA_POWERS); ap.add_argument('--avrillon', type=Path, default=PASTA_AVRILLON)
    ap.add_argument('--saida', type=Path, default=PASTA_SAIDA); ap.add_argument('--processos', type=int, default=N_PROCESSOS)
    ap.add_argument('--estagio', default='tudo', choices=['1', '2', '3', 'tudo', 'relatorio'])
    a = ap.parse_args(); OUT = a.saida.resolve(); OUT.mkdir(parents=True, exist_ok=True)
    sim = mn.Simulador(a.powers.resolve(), OUT, a.processos)
    T, X = alvos_vl(a.avrillon)
    pe = OUT / 'estado.json'; est = json.loads(pe.read_text(encoding='utf-8')) if pe.is_file() else {}
    est['alvos'] = T; est['alvos_extra'] = X
    salvar = lambda: pe.write_text(json.dumps(est, indent=1, default=float), encoding='utf-8')
    log(f"Alvo de ΔF (VL 20%): {T[20]['DeltaF']['median']:.2f}; limiares-alvo dos estratos: " + ' '.join(f'{v:.1f}' for v in X['RT_alvo'].values()))
    if a.estagio in ('1', 'tudo'): estagio1(sim, T, X, est, salvar)
    if a.estagio in ('2', 'tudo'): estagio2(sim, T, est, salvar)
    if a.estagio in ('3', 'tudo'): estagio3(sim, T, X, est, salvar)
    relatorio(T, X, est); salvar(); log('Concluído.')


if __name__ == '__main__':
    main()
