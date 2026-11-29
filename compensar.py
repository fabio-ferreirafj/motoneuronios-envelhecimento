# -*- coding: utf-8 -*-
"""Passo 1: PIC reduzida COM compensação da distribuição da entrada no pool.

Pergunta: se o sistema nervoso reorganizar quanto comando cada unidade recebe (os ganhos g_i), de modo que
cada estrato volte a ser recrutado na mesma força em que era recrutado na referência jovem, a redução de PIC
ainda baixa o ΔF? Se sim, e com o pico e o limiar preservados, a H1 + compensação reproduz o padrão de Guo.

Procedimento por condição (referência × cal_factor):
  1. parte da condição H1 sem compensação (comando já ajustado, se existir em PASTA_H1; senão faz a pré-escala);
  2. repete N_EXTERNAS vezes:
       a) controle iterativo da força (monótono, para se não melhorar), semente 1;
       b) mede o instante de recrutamento t_c de cada célula e o instante-alvo t*_c, que é quando a força-alvo
          (triângulo de 20% MVC em 10 s) vale o limiar médio da referência:  t*_c = 1 + 10·RT_ref,c / 20;
       c) corrige o ganho:  g_c ← g_c · [cmd(t_c) / cmd(t*_c)]^0,8  (a célula 0 fica fixa, g_0 = 1).
          Uma célula não recrutada recebe ×1,2.
  3. com os ganhos finais, avalia com 3 sementes e compara com a referência e com a H1 sem compensação.

USO: python compensar.py [--doses 0.8 0.6] [--referencias jovem_b0 jovem_b1]
Saídas (PASTA_SAIDA): condicoes/*.json, comparacao.csv, RELATORIO_COMPENSACAO.md, figura_compensacao.png
"""
from pathlib import Path
import argparse, copy, json, os, sys, time
import numpy as np

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import referencia as rf                                   # noqa: E402
import protocolos as pr                                   # noqa: E402
import analise as an                                      # noqa: E402
from motoneuronio import Simulador                        # noqa: E402
from caracterizar_referencias import avaliar, PICO_PCT    # noqa: E402
import envelhecer as ev                                   # noqa: E402

# ===================== CONFIGURAÇÃO =====================
PASTA_POWERS = ev.PASTA_POWERS
PASTA_REFERENCIA = AQUI / 'resultados_referencia'
PASTA_H1 = AQUI / 'resultados_envelhecimento'      # condições H1 sem compensação (opcional: ponto de partida e comparação)
PASTA_SAIDA = AQUI / 'resultados_compensacao'
N_PROCESSOS = max(1, (os.cpu_count() or 2) // 2)
SEMENTES = (1, 2, 3)
N_EXTERNAS = 3            # ciclos (controle da força → correção dos ganhos)
EXPOENTE = 0.8            # amortecimento da correção dos ganhos
# =========================================================


def rt_referencia(REF, ref):
    rt = {}
    for av in REF['referencias'][ref]['avaliacoes']:
        for u in av['unidades']:
            if 'RT_pctMVC' in u: rt.setdefault(u['cell'], []).append(u['RT_pctMVC'])
    return {c: float(np.mean(v)) for c, v in rt.items()}


def corrigir_ganhos(ganhos, unidades, knots, RT_ref, log):
    tk = np.array([k[0] for k in knots]); vk = np.array([k[1] for k in knots])
    cmd = lambda t: float(np.interp(t, tk, vk))
    t_on = float(tk[np.argmax(vk > 0)]) + 0.25                    # comando só começa a subir aqui
    novo, erros = dict(ganhos), []
    U = {u['cell']: u for u in unidades}
    for c in rf.CELULAS:
        if c == rf.CELULAS[0]: continue
        u = U.get(c, {})
        if c not in RT_ref:      # não recrutada no jovem (pool de 20): deve continuar não recrutada
            if 'rec_s' in u: novo[c] = ganhos[c] * 0.85
            continue
        t_alvo = max(t_on, 1 + 10 * RT_ref[c] / PICO_PCT)
        if 'rec_s' not in u:
            novo[c] = ganhos[c] * 1.2; erros.append((c, None)); continue
        fator = (cmd(u['rec_s']) / max(cmd(t_alvo), 1e-9)) ** EXPOENTE
        novo[c] = ganhos[c] * float(np.clip(fator, 0.6, 1.6))
        erros.append((c, u['rec_s'] - t_alvo))
    e = [abs(x) for _, x in erros if x is not None]
    log(f'      erro de recrutamento (s): mediana {np.median(e):.2f}, máx {max(e):.2f}; ganhos ' +
        ' '.join(f'{c}:{novo[c]:.2f}' for c in rf.CELULAS))
    return novo, float(np.median(e)) if e else None


def rodar(sim, REF, base, dose, h1_dir, sementes, log):
    nome = f'{base}__H1c_{dose:g}'
    R = copy.deepcopy(rf.REFERENCIAS[base]); R['cal_factor'] = dose
    R['descricao'] = f'{base} com cal_factor = {dose:g} e ganhos recompensados'
    rf.REFERENCIAS[nome] = R
    RT_ref = rt_referencia(REF, base)
    arq0 = h1_dir / 'condicoes' / f'{base}__H1_{dose:g}.json'
    if arq0.is_file():
        knots = json.loads(arq0.read_text(encoding='utf-8'))['knots']; log('    ponto de partida: H1 sem compensação (disco)')
    else:
        kb = REF['referencias'][base]['knots']; tk = np.array([k[0] for k in kb]); vk = np.array([k[1] for k in kb])
        vk, _ = ev.pre_escala(sim, nome, tk, vk, log); knots = [[float(a), float(b)] for a, b in zip(tk, vk)]
    hist = []
    for ext in range(N_EXTERNAS + 1):
        tk = np.array([k[0] for k in knots]); vk = np.array([k[1] for k in knots])
        knots, _ = pr.seguir_forca(sim, nome, lambda t: pr.alvo_triangulo(t, PICO_PCT), 10., 0.,
                                   lambda t: np.interp(t, tk, vk), seed=1, max_it=3, paciencia=2, monotono=True, log=log)
        av = avaliar(sim, nome, knots, 1)
        hist.append(dict(ciclo=ext, ganhos=dict(R['ganhos']), rms=av['rms'],
                         rec=[u.get('rec_s') for u in av['unidades']], RT=[u.get('RT_pctMVC') for u in av['unidades']]))
        log(f'    ciclo {ext}: RT (% MVC) ' + ' '.join(f"{u.get('RT_pctMVC', float('nan')):.1f}" for u in av['unidades']) +
            '  | referência ' + ' '.join(f'{RT_ref[c]:.1f}' for c in rf.CELULAS))
        if ext == N_EXTERNAS: break
        R['ganhos'], _ = corrigir_ganhos(R['ganhos'], av['unidades'], knots, RT_ref, log)
    avs = [avaliar(sim, nome, knots, sd) for sd in sementes]
    for av in avs:
        log(f'    semente {av["seed"]}: força pico {av["pico_forca"]:.1f}% (RMS {av["rms"]:.2f}); ΔF Hassan '
            f'{ev.media(list(av["DeltaF_hassan"].values()))[0]}, Guo {ev.media(list(av["DeltaF_guo"].values()))[0]}')
    return dict(ganhos=R['ganhos'], knots=knots, ciclos=hist, avaliacoes=avs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, default=PASTA_POWERS); ap.add_argument('--referencia', type=Path, default=PASTA_REFERENCIA)
    ap.add_argument('--h1', type=Path, default=PASTA_H1); ap.add_argument('--saida', type=Path, default=PASTA_SAIDA)
    ap.add_argument('--processos', type=int, default=N_PROCESSOS)
    ap.add_argument('--doses', type=float, nargs='+', default=[0.8, 0.6])
    ap.add_argument('--referencias', nargs='+', default=list(ev.REFERENCIAS_BASE))
    a = ap.parse_args(); log = lambda s: print(s, flush=True)
    REF = json.loads((a.referencia / 'resultados_referencias.json').read_text(encoding='utf-8'))
    out = a.saida.resolve(); (out / 'condicoes').mkdir(parents=True, exist_ok=True)
    sim = Simulador(a.powers.resolve(), a.referencia.resolve(), a.processos)
    t0 = time.perf_counter(); linhas = []
    base_res = {}
    for base in a.referencias:
        r = REF['referencias'][base]
        base_res[base] = dict(ev.resumir(r['avaliacoes']), comando_pico=1.0, _cmd=ev.comando_pico(r['knots']))
    plano = [(b, d) for b in a.referencias for d in a.doses]
    for i, (base, dose) in enumerate(plano, 1):
        arq = out / 'condicoes' / f'{base}__H1c_{dose:g}.json'
        log(f'[{i}/{len(plano)}] {base}, cal_factor = {dose:g}, ganhos recompensados  ({time.perf_counter() - t0:.0f} s)')
        if arq.is_file():
            res = json.loads(arq.read_text(encoding='utf-8')); log('    (já feita, lida do disco)')
        else:
            res = rodar(sim, REF, base, dose, a.h1, SEMENTES, log); arq.write_text(json.dumps(res, default=float), encoding='utf-8')
        s = ev.resumir(res['avaliacoes']); s['comando_pico'] = ev.comando_pico(res['knots']) / base_res[base]['_cmd']
        sem = None
        f1 = a.h1 / 'condicoes' / f'{base}__H1_{dose:g}.json'
        if f1.is_file():
            r1 = json.loads(f1.read_text(encoding='utf-8')); sem = ev.resumir(r1['avaliacoes'])
            sem['comando_pico'] = ev.comando_pico(r1['knots']) / base_res[base]['_cmd']
        for tipo, S in (('sem compensação', sem), ('com compensação', s)):
            if S is None: continue
            row = dict(referencia=base, cal_factor=dose, versao=tipo)
            for k, _ in ev.OBSERVAVEIS:
                B = base_res[base][k]; row[f'd_{k}'] = None if S[k] is None or B is None else S[k] - B
            row['n_testes_hassan'] = S['DeltaF_hassan_n']; row['n_testes_guo'] = S['DeltaF_guo_n']; row['erro_rms'] = S['erro_rms']
            linhas.append(row)
    an.write_csv(out / 'comparacao.csv', linhas); relatorio(linhas, out); figura(linhas, out)
    log(f'Concluído em {time.perf_counter() - t0:.0f} s. Resultados em {out}')


def relatorio(linhas, out):
    f = lambda v, d=2: '—' if v is None else f'{v:+.{d}f}'
    obs = ev.OBSERVAVEIS
    L = ['# PIC reduzida com e sem compensação dos ganhos (efeito = condição − referência jovem)', '',
         'Compensação: os ganhos de entrada de cada estrato são reajustados até ele ser recrutado na mesma força da referência.', '',
         '| Referência | PIC | Versão | ' + ' | '.join(n for _, n in obs) + ' | testes ΔF (Hassan/Guo) |', '|' + '---|' * (4 + len(obs))]
    for r in linhas:
        L.append(f"| {r['referencia']} | {r['cal_factor']:g} | {r['versao']} | " + ' | '.join(f(r[f'd_{k}']) for k, _ in obs) +
                 f" | {r['n_testes_hassan']}/{r['n_testes_guo']} |")
    gd = lambda k: f"{ev.GUO[k]['idoso'][0] - ev.GUO[k]['jovem'][0]:+.2f}{'' if ev.GUO[k]['sinal'] else ' (n.s.)'}" if k in ev.GUO else '—'
    L.append('| **Guo et al. 2024** | | idosos − jovens | ' + ' | '.join(gd(k) for k, _ in obs) + ' | |')
    L += ['', f'Tolerância para "sem efeito" (metade do dp dos jovens de Guo): pico ±{ev.TOL_SEM_EFEITO["pico_poly5"]:.2f} pps, '
          f'limiar ±{ev.TOL_SEM_EFEITO["RT_mediana"]:.2f}% MVC. Ruído do ΔF entre sementes ≈ 0,9 pps.']
    (out / 'RELATORIO_COMPENSACAO.md').write_text('\n'.join(L) + '\n', encoding='utf-8')


def figura(linhas, out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    obs = [('DeltaF_guo', 'Δ ΔF Guo (pps)'), ('DeltaF_hassan', 'Δ ΔF Hassan (pps)'), ('pico_poly5', 'Δ pico (pps)'), ('RT_mediana', 'Δ limiar (% MVC)')]
    fig, ax = plt.subplots(1, 4, figsize=(16, 3.8), layout='constrained')
    grupos = sorted({(r['referencia'], r['cal_factor']) for r in linhas}, key=lambda x: (x[0], -x[1]))
    x = np.arange(len(grupos)); w = 0.38
    for j, (k, nome) in enumerate(obs):
        a = ax[j]
        for d, (versao, cor) in enumerate((('sem compensação', '#b8b8b8'), ('com compensação', '#2a78d6'))):
            y = []
            for g in grupos:
                rr = [r for r in linhas if (r['referencia'], r['cal_factor']) == g and r['versao'] == versao]
                y.append(np.nan if not rr or rr[0][f'd_{k}'] is None else rr[0][f'd_{k}'])
            a.bar(x + (d - .5) * w, y, w, color=cor, label=versao if j == 0 else None)
        if k in ev.GUO:
            G = ev.GUO[k]; dg = G['idoso'][0] - G['jovem'][0]
            if G['sinal']: a.axhline(dg, color='#eb6834', lw=1.5, ls='--', label='Guo (idosos − jovens)' if j == 0 else None)
            else:
                t = ev.TOL_SEM_EFEITO[k]; a.axhspan(-t, t, color='#eb6834', alpha=.12, label='faixa "sem mudança"' if j == 0 else None)
        a.axhline(0, color='k', lw=.8); a.set_xticks(x, [f'{g[0][-2:]}\nPIC {g[1]:g}' for g in grupos]); a.set_title(nome); a.grid(alpha=.3, axis='y')
    fig.legend(loc='outside right', fontsize=8, frameon=False)
    fig.savefig(out / 'figura_compensacao.png', dpi=150); plt.close(fig)


if __name__ == '__main__':
    main()
