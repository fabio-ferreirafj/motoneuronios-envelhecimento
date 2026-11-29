# -*- coding: utf-8 -*-
"""Caracteriza as duas referências jovens no protocolo de Guo et al. (2024): triângulo isométrico de 10 s de
subida e 10 s de descida até 20% MVC, força seguida pelo controle iterativo (protocolos.seguir_forca).

Saídas (PASTA_SAIDA): resultados_referencias.json, unidades.csv, pares.csv, resumo_referencias.csv,
RELATORIO_REFERENCIAS.md, figura_referencias.png. Simulações em PASTA_SAIDA/cache (reaproveitadas).
Uso no VS Code: ajuste PASTA_POWERS e rode. Ou: python caracterizar_referencias.py --powers ... --saida ...
"""
from pathlib import Path
import argparse, json, os, time
import numpy as np
import referencia as rf
import protocolos as pr
import analise as an
from motoneuronio import Simulador

# ===== CONFIGURAÇÃO =====
PASTA_POWERS = Path('CAMINHO/PARA/Discharge_hysteresis')
PASTA_SAIDA = Path(__file__).resolve().parent / 'resultados_vl' / 'referencia'
N_PROCESSOS = max(1, (os.cpu_count() or 2) // 2)   # núcleos físicos
SEMENTES = tuple(range(1, 11))   # 10 sementes de avaliação
SEMENTES_CONTROLE = (1, 2, 3)    # o controle iterativo segue a força MÉDIA destas sementes
MAX_IT = 8
PICO_PCT = 20.
COMANDO_INICIAL = {'jovem_b0': 1.4, 'jovem_b1': 5.9}   # palpite de multex no pico (o controle corrige)
GUO_JOVEM = dict(pico_pps=(9.63, 2.20), DeltaF_pps=(3.11, 0.77))   # Guo et al. 2024, VL, média ± dp
# =========================


def avaliar(sim, ref, knots, seed):
    tr, P = pr.simular_pool(sim, ref, seed, protocol='perfil', ramp_s=10., plateau_s=0., knots=knots)
    t, F = pr.forca(tr, P); Fs = pr.suavizar(F); T = pr.alvo_triangulo(t, PICO_PCT)
    Fi = lambda x: float(np.interp(x, t, Fs)); uni = []
    for c in rf.CELULAS:
        s = tr[c]
        if len(s) < 10: uni.append(dict(ref=ref, seed=seed, cell=c, n=len(s))); continue
        isi = np.diff(s)
        uni.append(dict(ref=ref, seed=seed, cell=c, n=len(s), rec_s=float(s[0]), des_s=float(s[-1]),
                        RT_pctMVC=Fi(s[0]), DRT_pctMVC=Fi(s[-1]), histerese_pctMVC=Fi(s[-1]) - Fi(s[0]),
                        taxa_recrut_pps=float(1 / isi[:3].mean()), taxa_desrec_pps=float(1 / isi[-3:].mean()),
                        pico_poly5_pps=an.pico_poly5(s * 1000)))
    ms = {c: tr[c] * 1000 for c in rf.CELULAS}
    ph = an.deltaF_pairs(ms, P); pg = an.deltaF_guo(ms, P)
    def por_teste(rows):
        v = [p for p in rows if p['valid']]; tt = sorted({p['test'] for p in v})
        return {x: float(np.mean([p['DeltaF_pps'] for p in v if p['test'] == x])) for x in tt}, len(v)
    dh, nh = por_teste(ph); dg, ng = por_teste(pg)
    m = T > 0.5
    return dict(ref=ref, seed=seed, rms=float(np.sqrt(np.mean((Fs[m] - T[m]) ** 2))), pico_forca=float(Fs.max()),
                unidades=uni, pares_hassan=[dict(ref=ref, seed=seed, metodo='hassan_hann2s', **p) for p in ph],
                pares_guo=[dict(ref=ref, seed=seed, metodo='guo_poly5', **p) for p in pg],
                DeltaF_hassan=dh, n_validos_hassan=nh, DeltaF_guo=dg, n_validos_guo=ng,
                _t=t[::20].tolist(), _F=Fs[::20].tolist())


def media(v):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return (float(np.mean(v)), float(np.std(v, ddof=1)) if len(v) > 1 else None, len(v)) if v else (None, None, 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, default=PASTA_POWERS); ap.add_argument('--saida', type=Path, default=PASTA_SAIDA)
    ap.add_argument('--processos', type=int, default=N_PROCESSOS)
    ap.add_argument('--partida', type=Path, default=None, help='pasta de uma caracterização anterior (comando inicial)')
    ap.add_argument('--sementes', type=int, nargs='+', default=list(SEMENTES))
    ap.add_argument('--sementes-controle', type=int, nargs='+', default=list(SEMENTES_CONTROLE))
    ap.add_argument('--refs', nargs='+', default=['vl_final'], help='referências a caracterizar (chaves de referencia.REFERENCIAS)')
    a = ap.parse_args()
    out = a.saida.resolve(); out.mkdir(parents=True, exist_ok=True); sim = Simulador(a.powers.resolve(), out, a.processos)
    t0 = time.perf_counter(); res = dict(protocolo=dict(tipo='triangulo', pico_pctMVC=PICO_PCT, subida_s=10., descida_s=10.),
                                         guo_jovem=GUO_JOVEM, referencias={})
    for ref in a.refs:
        print(f'[{ref}] controle iterativo da força (média das sementes {a.sementes_controle})', flush=True)
        L0 = COMANDO_INICIAL.get(ref, 1.25 * rf.REFERENCIAS[ref]['nivel_calibracao_20'])
        ini = lambda t: pr.alvo_triangulo(t, L0)
        if a.partida and (a.partida / 'resultados_referencias.json').is_file():     # parte do comando de uma rodada anterior
            kb = json.loads((a.partida / 'resultados_referencias.json').read_text(encoding='utf-8'))['referencias'].get(ref, {}).get('knots')
            if kb: ini = lambda t, kb=np.array(kb): np.interp(t, kb[:, 0], kb[:, 1])
        knots, hist = pr.seguir_forca(sim, ref, lambda t: pr.alvo_triangulo(t, PICO_PCT), 10., 0.,
                                      ini, seed=tuple(a.sementes_controle),
                                      max_it=MAX_IT, paciencia=3, monotono=True)
        avs = []
        for sd in a.sementes:
            av = avaliar(sim, ref, knots, sd); avs.append(av)
            print(f'  semente {sd}: pico de força {av["pico_forca"]:.1f}% (RMS {av["rms"]:.2f}); pares válidos Hassan {av["n_validos_hassan"]}, '
                  f'Guo {av["n_validos_guo"]}; ΔF Hassan {media(list(av["DeltaF_hassan"].values()))[0]}, Guo {media(list(av["DeltaF_guo"].values()))[0]}', flush=True)
        res['referencias'][ref] = dict(knots=knots, controle=[{k: v for k, v in h.items() if k != 'knots'} for h in hist], avaliacoes=avs)
    # resumos
    resumo, U, PP = [], [], []
    for ref, r in res['referencias'].items():
        avs = r['avaliacoes']
        for av in avs: U += av['unidades']; PP += av['pares_hassan'] + av['pares_guo']
        dh = [x for av in avs for x in av['DeltaF_hassan'].values()]; dg = [x for av in avs for x in av['DeltaF_guo'].values()]
        uu = [u for av in avs for u in av['unidades'] if 'RT_pctMVC' in u]
        row = dict(referencia=ref, descricao=rf.REFERENCIAS[ref]['descricao'],
                   erro_rms_forca=media([av['rms'] for av in avs])[0], pico_forca=media([av['pico_forca'] for av in avs])[0],
                   DeltaF_hassan_media=media(dh)[0], DeltaF_hassan_dp=media(dh)[1], DeltaF_hassan_n_testes=len(dh),
                   DeltaF_guo_media=media(dg)[0], DeltaF_guo_dp=media(dg)[1], DeltaF_guo_n_testes=len(dg),
                   pico_poly5_media=media([u['pico_poly5_pps'] for u in uu])[0], pico_poly5_dp=media([u['pico_poly5_pps'] for u in uu])[1],
                   RT_mediana=float(np.median([u['RT_pctMVC'] for u in uu])), RT_max=float(max(u['RT_pctMVC'] for u in uu)),
                   histerese_mediana=float(np.median([u['histerese_pctMVC'] for u in uu])),
                   taxa_recrut_mediana=float(np.median([u['taxa_recrut_pps'] for u in uu])),
                   unidades_recrutadas=len(uu) / len(avs))
        resumo.append(row)
    an.write_csv(out / 'resumo_referencias.csv', resumo); an.write_csv(out / 'unidades.csv', U); an.write_csv(out / 'pares.csv', PP)
    res['resumo'] = resumo
    (out / 'resultados_referencias.json').write_text(json.dumps(res, indent=1, default=float), encoding='utf-8')
    relatorio(res, out); figura(res, out)
    print(f'Concluído em {time.perf_counter() - t0:.0f} s; {sim.n_novas} simulações novas. Resultados em {out}')


def relatorio(res, out):
    f = lambda v, d=2: '—' if v is None else f'{v:.{d}f}'
    g = res['guo_jovem']
    L = ['# Referências jovens no protocolo de Guo et al. (2024)', '',
         f'Triângulo isométrico 10 s + 10 s até 20% MVC; força seguida por controle iterativo (força média de várias sementes); {len(next(iter(res["referencias"].values()))["avaliacoes"])} sementes; 10 estratos.', '',
         '| Referência | Erro RMS força (% MVC) | Pico força | ΔF Hassan/Hann (testes) | ΔF Guo/poly5 (testes) | Pico poly5 (pps) | RT mediana / máx (% MVC) | Histerese DRT−RT (% MVC) | Taxa no recrutamento |',
         '|---|---|---|---|---|---|---|---|---|']
    for r in res['resumo']:
        L.append(f"| {r['referencia']} | {f(r['erro_rms_forca'])} | {f(r['pico_forca'], 1)} | {f(r['DeltaF_hassan_media'])} ± {f(r['DeltaF_hassan_dp'])} ({r['DeltaF_hassan_n_testes']}) | "
                 f"{f(r['DeltaF_guo_media'])} ± {f(r['DeltaF_guo_dp'])} ({r['DeltaF_guo_n_testes']}) | {f(r['pico_poly5_media'], 1)} ± {f(r['pico_poly5_dp'], 1)} | "
                 f"{f(r['RT_mediana'], 1)} / {f(r['RT_max'], 1)} | {f(r['histerese_mediana'], 1)} | {f(r['taxa_recrut_mediana'], 1)} |")
    L += [f"| Guo et al. 2024, jovens (VL) | — | 20 | — | {g['DeltaF_pps'][0]} ± {g['DeltaF_pps'][1]} | {g['pico_pps'][0]} ± {g['pico_pps'][1]} | — | — | — |", '',
          'ΔF Hassan: Hann 2 s, recrutamento ≥ 1 s, desrecrutamento ≥ 1,5 s. ΔF Guo: polinômio de grau 5, r ≥ 0,7, recrutamento ≥ 1 s, modulação ≥ 0,5 pps.',
          'Comparação com Guo é só de ordem de grandeza: Guo mediu vasto lateral; a calibração usou o tibial anterior (Avrillon et al. 2024).']
    (out / 'RELATORIO_REFERENCIAS.md').write_text('\n'.join(L) + '\n', encoding='utf-8')


def figura(res, out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    refs = list(res['referencias']); fig, ax = plt.subplots(1, 3, figsize=(15, 4), layout='constrained')
    cores = {r: ('#2a78d6' if r.endswith('b0') else '#eb6834') for r in refs}
    a = ax[0]; t = np.array(res['referencias'][refs[0]]['avaliacoes'][0]['_t'])
    a.plot(t, pr.alvo_triangulo(t, PICO_PCT), 'k--', lw=1, label='alvo')
    for ref in refs:
        av = res['referencias'][ref]['avaliacoes'][0]; a.plot(av['_t'], av['_F'], color=cores[ref], lw=1.4, label=f'{ref} (suavizada)')
    a.set(xlabel='tempo (s)', ylabel='% MVC', title='Força no triângulo (semente 1)'); a.legend(fontsize=8, frameon=False); a.grid(alpha=.3)
    a = ax[1]; g = res['guo_jovem']['DeltaF_pps']
    a.axhspan(g[0] - g[1], g[0] + g[1], color='#e6e5e0'); a.axhline(g[0], color='k', lw=1.2)
    for i, ref in enumerate(refs):
        for j, (k, mk) in enumerate((('DeltaF_hassan', 'o'), ('DeltaF_guo', 's'))):
            v = [x for av in res['referencias'][ref]['avaliacoes'] for x in av[k].values()]
            a.plot([i + (j - .5) * .3] * len(v), v, mk, color=cores[ref], alpha=.6, ms=5)
            if v: a.plot(i + (j - .5) * .3, np.mean(v), 'D', color='k', ms=6)
    a.set_xticks(range(len(refs)), refs); a.set(ylabel='ΔF (pps)', title='ΔF: ● Hassan/Hann  ■ Guo/poly5  ◆ média\nfaixa: Guo jovens (média ± dp)'); a.grid(alpha=.3)
    a = ax[2]
    for ref in refs:
        uu = [u for av in res['referencias'][ref]['avaliacoes'] for u in av['unidades'] if 'RT_pctMVC' in u]
        a.plot([u['RT_pctMVC'] for u in uu], [u['pico_poly5_pps'] for u in uu], 'o', color=cores[ref], alpha=.6, label=ref)
    gp = res['guo_jovem']['pico_pps']; a.axhspan(gp[0] - gp[1], gp[0] + gp[1], color='#e6e5e0', label='Guo jovens (pico)')
    a.set(xlabel='limiar de recrutamento (% MVC)', ylabel='pico poly5 (pps)', title='Pico da taxa por unidade'); a.legend(fontsize=8, frameon=False); a.grid(alpha=.3)
    fig.savefig(out / 'figura_referencias.png', dpi=150); plt.close(fig)


if __name__ == '__main__':
    main()
