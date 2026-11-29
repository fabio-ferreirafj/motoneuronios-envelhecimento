# -*- coding: utf-8 -*-
"""Consolidação do resultado principal: PIC reduzida + compensação dos ganhos de entrada.

Em relação a compensar.py:
  • doses de PIC 0,9 / 0,8 / 0,7 (DOSES), nas duas referências;
  • até MAX_CICLOS ciclos de reajuste dos ganhos; para quando o erro de recrutamento fica < 0,15 s ou não
    melhora em 2 ciclos; usa os ganhos do MELHOR ciclo (menor erro mediano de recrutamento);
  • partida "quente": usa os ganhos/comando da dose mais próxima já compensada (desta pasta ou de --inicio);
  • 5 sementes; a referência é avaliada nas MESMAS sementes, e o efeito é calculado semente a semente
    (condição − referência com a mesma entrada aleatória), com média ± erro padrão.

USO: python consolidar.py [--doses 0.9 0.8 0.7] [--sementes 1 2 3 4 5] [--inicio resultados_compensacao]
Saídas (PASTA_SAIDA): condicoes/*.json, consolidacao.csv, por_semente.csv, RELATORIO_CONSOLIDACAO.md,
figura_consolidacao.png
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
import compensar as cp                                    # noqa: E402

# ===================== CONFIGURAÇÃO =====================
PASTA_POWERS = ev.PASTA_POWERS
PASTA_REFERENCIA = AQUI / 'resultados_vl' / 'referencia'
PASTA_INICIO = AQUI / 'resultados_vl' / 'consolidacao'
PASTA_SAIDA = AQUI / 'resultados_vl' / 'consolidacao'
N_PROCESSOS = max(1, (os.cpu_count() or 2) // 2)
DOSES = (0.8, 0.9, 0.7)
SEMENTES = tuple(range(1, 11))
SEMENTES_CONTROLE = (1, 2, 3)    # ajuste final do comando: segue a força MÉDIA destas sementes (como a referência)
MAX_CICLOS = 6
# =========================================================

OBS = [('DeltaF_guo', 'ΔF Guo (pps)'), ('DeltaF_hassan', 'ΔF Hassan (pps)'), ('pico', 'pico da taxa (pps)'),
       ('RT_mediana', 'limiar mediano (% MVC)'), ('RT_altas', 'limiar das 4 maiores (% MVC)'), ('taxa_recrut', 'taxa no recrutamento (pps)')]
GUO_D = {'DeltaF_guo': (-1.25, True), 'DeltaF_hassan': (-1.25, True), 'pico': (-0.28, False), 'RT_mediana': (0.15, False),
         'RT_altas': (0.15, False)}    # (idosos − jovens, significativo?)
TOL = {'pico': 1.10, 'RT_mediana': 1.69, 'RT_altas': 1.69}


def metricas_semente(av):
    uu = [u for u in av['unidades'] if 'RT_pctMVC' in u]
    m = lambda d: float(np.mean(list(d.values()))) if d else None
    rts = sorted(u['RT_pctMVC'] for u in uu)
    return dict(seed=av['seed'], DeltaF_guo=m(av['DeltaF_guo']), DeltaF_hassan=m(av['DeltaF_hassan']),
                n_guo=len(av['DeltaF_guo']), n_hassan=len(av['DeltaF_hassan']),
                pico=float(np.mean([u['pico_poly5_pps'] for u in uu])) if uu else None,
                RT_mediana=float(np.median(rts)) if rts else None, RT_altas=float(np.mean(rts[-4:])) if rts else None,
                taxa_recrut=float(np.median([u['taxa_recrut_pps'] for u in uu])) if uu else None,
                forca_pico=av['pico_forca'], rms=av['rms'])


def partida(base, dose, dirs, REF):
    """Ganhos e comando da dose compensada mais próxima (ou None)."""
    cands = []
    for d in dirs:
        for f in (Path(d) / 'condicoes').glob(f'{base}__H1c_*.json'):
            try: cands.append((abs(float(f.stem.split('_')[-1]) - dose), f))
            except ValueError: pass
    if not cands: return None, None, None
    f = min(cands)[1]; R = json.loads(f.read_text(encoding='utf-8'))
    return {int(k): float(v) for k, v in R['ganhos'].items()}, R['knots'], f


def rodar(sim, REF, base, dose, dirs, sementes, log):
    nome = f'{base}__H1c_{dose:g}'
    R = copy.deepcopy(rf.REFERENCIAS[base]); R['cal_factor'] = dose
    R['descricao'] = f'{base} com cal_factor = {dose:g} e ganhos recompensados'; rf.REFERENCIAS[nome] = R
    RT_ref = cp.rt_referencia(REF, base)
    p = partida(base, dose, dirs, REF)
    if p[0] is not None:
        R['ganhos'], knots = p[0], p[1]; log(f'    partida: {p[2].parent.parent.name}/{p[2].name}')
    else:
        kb = REF['referencias'][base]['knots']; tk = np.array([k[0] for k in kb]); vk = np.array([k[1] for k in kb])
        vk, _ = ev.pre_escala(sim, nome, tk, vk, log); knots = [[float(a), float(b)] for a, b in zip(tk, vk)]
    hist, best, sem = [], None, 0
    for ciclo in range(MAX_CICLOS + 1):
        tk = np.array([k[0] for k in knots]); vk = np.array([k[1] for k in knots])
        knots, _ = pr.seguir_forca(sim, nome, lambda t: pr.alvo_triangulo(t, PICO_PCT), 10., 0.,
                                   lambda t: np.interp(t, tk, vk), seed=1, max_it=3, paciencia=2, monotono=True, log=log)
        av = avaliar(sim, nome, knots, 1)
        novo, erro = cp.corrigir_ganhos(R['ganhos'], av['unidades'], knots, RT_ref, log)
        erro = 9.0 if erro is None else erro
        log(f'    ciclo {ciclo}: erro mediano de recrutamento {erro:.2f} s; RT ' +
            ' '.join(f"{u.get('RT_pctMVC', float('nan')):.1f}" for u in av['unidades']))
        hist.append(dict(ciclo=ciclo, erro=erro, ganhos=dict(R['ganhos']), rms=av['rms']))
        if best is None or erro < best[2] - 0.02: best, sem = (dict(R['ganhos']), knots, erro), 0
        else: sem += 1
        if erro < 0.15 or sem >= 2 or ciclo == MAX_CICLOS: break
        R['ganhos'] = novo
    R['ganhos'], knots = best[0], best[1]
    log(f'    melhor: erro {best[2]:.2f} s')
    # ajuste final do comando pela força média de várias sementes (mesmo critério da referência)
    tk = np.array([k[0] for k in knots]); vk = np.array([k[1] for k in knots])
    knots, _ = pr.seguir_forca(sim, nome, lambda t: pr.alvo_triangulo(t, PICO_PCT), 10., 0.,
                               lambda t: np.interp(t, tk, vk), seed=SEMENTES_CONTROLE, max_it=4, paciencia=2, monotono=True, log=log)
    avs = [avaliar(sim, nome, knots, sd) for sd in sementes]
    for a in avs:
        m = metricas_semente(a); log(f"    semente {a['seed']}: força pico {a['pico_forca']:.1f}%; ΔF Guo {m['DeltaF_guo']}, Hassan {m['DeltaF_hassan']}")
    return dict(ganhos=R['ganhos'], knots=knots, erro_recrutamento=best[2], ciclos=hist, avaliacoes=avs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, default=PASTA_POWERS); ap.add_argument('--referencia', type=Path, default=PASTA_REFERENCIA)
    ap.add_argument('--inicio', type=Path, default=PASTA_INICIO); ap.add_argument('--saida', type=Path, default=PASTA_SAIDA)
    ap.add_argument('--processos', type=int, default=N_PROCESSOS)
    ap.add_argument('--doses', type=float, nargs='+', default=list(DOSES))
    ap.add_argument('--sementes', type=int, nargs='+', default=list(SEMENTES))
    ap.add_argument('--referencias', nargs='+', default=list(ev.REFERENCIAS_BASE))
    a = ap.parse_args(); log = lambda s: print(s, flush=True)
    REF = json.loads((a.referencia / 'resultados_referencias.json').read_text(encoding='utf-8'))
    out = a.saida.resolve(); (out / 'condicoes').mkdir(parents=True, exist_ok=True)
    sim = Simulador(a.powers.resolve(), a.referencia.resolve(), a.processos)
    t0 = time.perf_counter()
    # referência nas mesmas sementes (as que faltam são simuladas; o cache reaproveita as existentes)
    refm = {}
    for base in a.referencias:
        r = REF['referencias'][base]; tem = {av['seed']: av for av in r['avaliacoes']}
        refm[base] = {}
        for sd in a.sementes:
            av = tem.get(sd) or avaliar(sim, base, r['knots'], sd)
            refm[base][sd] = metricas_semente(av)
        log(f'[referência {base}] ΔF Guo por semente: ' + ' '.join(f"{refm[base][s]['DeltaF_guo']:.2f}" if refm[base][s]['DeltaF_guo'] is not None else '—' for s in a.sementes))
    plano = [(b, d) for b in a.referencias for d in a.doses]; feitas = []
    linhas, porsem = [], []
    for i, (base, dose) in enumerate(plano, 1):
        arq = out / 'condicoes' / f'{base}__H1c_{dose:g}.json'
        log(f'[{i}/{len(plano)}] {base}, PIC = {dose:g}, ganhos recompensados  ({time.perf_counter() - t0:.0f} s)')
        if arq.is_file():
            res = json.loads(arq.read_text(encoding='utf-8')); log('    (já feita, lida do disco)')
        else:
            tc = time.perf_counter()
            res = rodar(sim, REF, base, dose, [out, a.inicio], a.sementes, log)
            arq.write_text(json.dumps(res, default=float), encoding='utf-8')
            feitas.append(time.perf_counter() - tc)
            log(f'    condição concluída em {feitas[-1] / 60:.0f} min; faltam {len(plano) - i} → ~{(len(plano) - i) * np.mean(feitas) / 3600:.1f} h')
        cm = {av['seed']: metricas_semente(av) for av in res['avaliacoes']}
        row = dict(referencia=base, PIC=dose, erro_recrutamento_s=res.get('erro_recrutamento'))
        for k, _ in OBS:
            d = [cm[s][k] - refm[base][s][k] for s in a.sementes if s in cm and cm[s][k] is not None and refm[base][s][k] is not None]
            row[f'd_{k}'] = float(np.mean(d)) if d else None
            row[f'ep_{k}'] = float(np.std(d, ddof=1) / np.sqrt(len(d))) if len(d) > 1 else None
            row[f'n_{k}'] = len(d)
        row['testes_guo'] = sum(cm[s]['n_guo'] for s in cm); row['testes_hassan'] = sum(cm[s]['n_hassan'] for s in cm)
        row['forca_pico'] = float(np.mean([cm[s]['forca_pico'] for s in cm]))
        linhas.append(row)
        for s in cm: porsem.append(dict(referencia=base, PIC=dose, **{k: v for k, v in cm[s].items()}))
    for base in a.referencias:
        for s in a.sementes: porsem.append(dict(referencia=base, PIC=1.0, **refm[base][s]))
    an.write_csv(out / 'consolidacao.csv', linhas); an.write_csv(out / 'por_semente.csv', porsem)
    relatorio(linhas, out, a.sementes); figura(linhas, out)
    log(f'Concluído em {time.perf_counter() - t0:.0f} s. Resultados em {out}')


def relatorio(linhas, out, sementes):
    def c(r, k):
        v, e = r[f'd_{k}'], r[f'ep_{k}']
        if v is None: return '—'
        s = f'{v:+.2f}' + ('' if e is None else f' ± {e:.2f}')
        if k in GUO_D:
            g, sig = GUO_D[k]
            ok = (np.sign(v) == np.sign(g) and (e is None or abs(v) > e)) if sig else abs(v) <= TOL[k]
            s += ' ✔' if ok else ' ✘'
        return s
    L = ['# PIC reduzida + compensação dos ganhos: efeito em relação à referência jovem', '',
         f'Efeito = média, sobre {len(sementes)} sementes, de (condição − referência) com a mesma semente; ± erro padrão.',
         '✔ = como em Guo et al. 2024 (ΔF: cai, além do erro padrão; pico e limiar: dentro de ±½ dp dos jovens de Guo).', '',
         '| Referência | PIC | ' + ' | '.join(n for _, n in OBS) + ' | erro de recrutamento (s) | testes ΔF Guo/Hassan |',
         '|' + '---|' * (4 + len(OBS))]
    for r in linhas:
        L.append(f"| {r['referencia']} | {r['PIC']:g} | " + ' | '.join(c(r, k) for k, _ in OBS) +
                 f" | {r['erro_recrutamento_s']:.2f} | {r['testes_guo']}/{r['testes_hassan']} |")
    L.append('| **Guo et al. 2024** | idosos − jovens | ' + ' | '.join(
        (f"{GUO_D[k][0]:+.2f}" + ('' if GUO_D[k][1] else ' (n.s.)')) if k in GUO_D else '—' for k, _ in OBS) + ' | | |')
    L += ['', '"limiar das 4 maiores" = média do limiar das 4 unidades recrutadas mais tarde, mais próximas das que o HDsEMG identifica.']
    (out / 'RELATORIO_CONSOLIDACAO.md').write_text('\n'.join(L) + '\n', encoding='utf-8')


def figura(linhas, out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    obs = OBS[:5]
    fig, ax = plt.subplots(1, len(obs), figsize=(4 * len(obs), 3.8), layout='constrained')
    cores = {r: ('#2a78d6' if r.endswith('b0') else '#eb6834') for r in dict.fromkeys(l['referencia'] for l in linhas)}
    for j, (k, nome) in enumerate(obs):
        a = ax[j]
        for base in cores:
            rr = sorted([r for r in linhas if r['referencia'] == base], key=lambda r: -r['PIC'])
            if not rr: continue
            x = [1.0] + [r['PIC'] for r in rr]; y = [0] + [np.nan if r[f'd_{k}'] is None else r[f'd_{k}'] for r in rr]
            e = [0] + [0 if r[f'ep_{k}'] is None else r[f'ep_{k}'] for r in rr]
            a.errorbar(x, y, yerr=e, marker='o', capsize=3, color=cores[base], label=f'{base} (β = {rf.REFERENCIAS[base]["inib_ratio"]:.2g})' if j == 0 else None)
        if k in GUO_D:
            g, sig = GUO_D[k]
            if sig: a.axhline(g, color='k', ls='--', lw=1.2, label='Guo: idosos − jovens' if j == 0 else None)
            else: a.axhspan(-TOL[k], TOL[k], color='#e6e5e0', label='Guo: sem diferença (±½ dp)' if j == 0 else None)
        a.axhline(0, color='k', lw=.6); a.set_xlim(1.03, min(r['PIC'] for r in linhas) - .03)
        a.set(title=f'Δ {nome}', xlabel='PIC (1 = jovem)'); a.grid(alpha=.3)
    ax[0].set_ylabel('condição − referência (média ± EP)'); fig.legend(loc='outside right', fontsize=8, frameon=False)
    fig.savefig(out / 'figura_consolidacao.png', dpi=150); plt.close(fig)


if __name__ == '__main__':
    main()
