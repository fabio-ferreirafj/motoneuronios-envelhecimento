# -*- coding: utf-8 -*-
"""Experimentos de ENVELHECIMENTO: cada hipótese do projeto é uma alteração de UM mecanismo aplicada às duas
referências jovens (jovem_b0 e jovem_b1). Cada condição roda o protocolo de Guo et al. (2024) — triângulo de
10 s + 10 s até 20% MVC, com a força seguida pelo controle iterativo — e é comparada com a sua referência.

Hipóteses (dose = valor do parâmetro; a referência é a dose "jovem"):
  H1  PIC reduzida ............ cal_factor   (densidade de Ca tipo L dendrítico; jovem = 1)
  H2a adaptação lenta maior ... km_scale     (corrente lenta de K, km_hu; multiplica o valor da referência)
  H2b AHP maior ............... ahp_gk_scale (gkcamax do mAHP; multiplica o valor da referência)
  H3  inibição alterada ....... inib_ratio   (β; em jovem_b0 os valores são absolutos, em jovem_b1 multiplicam β = 1)
  C   entrada comum reduzida .. common_sd    (achado de Guo; multiplica o valor da referência) — controle

PRÉ-REQUISITO: ter rodado caracterizar_referencias.py (o comando final de cada referência é o ponto de partida
do controle iterativo, e a avaliação da referência é a linha de base).

USO NO VS CODE: ajuste PASTA_POWERS (e, se quiser, HIPOTESES / DOSES) e rode o arquivo (▶).
  Teste rápido (1 dose de H1, 1 semente, ~15–30 min):  python envelhecer.py --rapido
  Só algumas hipóteses:                               python envelhecer.py --hipoteses H1 H3
O progresso aparece no terminal. Cada condição terminada é salva em PASTA_SAIDA/condicoes/ e não é refeita
se você interromper e rodar de novo.

Saídas (PASTA_SAIDA): efeitos_relativos.csv (condição − referência), condicoes.csv (valores absolutos),
unidades.csv, RELATORIO_ENVELHECIMENTO.md, figura_assinaturas.png.
"""
from pathlib import Path
import argparse, copy, json, os, sys, time
import numpy as np

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import referencia as rf                     # noqa: E402
import protocolos as pr                     # noqa: E402
import analise as an                        # noqa: E402
from motoneuronio import Simulador          # noqa: E402
from caracterizar_referencias import avaliar, media, PICO_PCT   # noqa: E402

# ===================== CONFIGURAÇÃO =====================
PASTA_POWERS = Path('CAMINHO/PARA/Discharge_hysteresis')
PASTA_REFERENCIA = AQUI / 'resultados_vl' / 'referencia'      # saída de caracterizar_referencias.py
PASTA_SAIDA = AQUI / 'resultados_vl' / 'envelhecimento'
N_PROCESSOS = max(1, (os.cpu_count() or 2) // 2)   # = núcleos FÍSICOS na maioria dos PCs (ex.: Ryzen 5 3500U → 4)
SEMENTES = tuple(range(1, 11))   # 10 sementes de avaliação, pareadas com a referência
SEMENTES_CONTROLE = (1, 2, 3)    # o controle iterativo segue a força MÉDIA destas sementes (como na referência)
MAX_ITERACOES = 4            # controle iterativo partindo do comando da referência
PACIENCIA = 2                # para o controle se o erro não melhorar em 2 iterações seguidas
REFERENCIAS_BASE = ('vl_final',)      # referência única: vasto lateral (as antigas jovem_b0/jovem_b1 do tibial ficam em referencia.py)

# parâmetro, modo ('abs' = valor absoluto; 'rel' = multiplica o valor da referência), doses DA MAIS FRACA PARA A MAIS FORTE
HIPOTESES = {
    'H1':  dict(nome='PIC reduzida', param='cal_factor', modo='abs', doses=(0.8, 0.6, 0.4)),
    'H2a': dict(nome='adaptação lenta maior (km)', param='km_scale', modo='rel', doses=(1.25, 1.5, 2.0)),
    'H2b': dict(nome='AHP maior', param='ahp_gk_scale', modo='rel', doses=(1.25, 1.5, 2.0)),
    'H3':  dict(nome='inibição maior', param='inib_ratio', modo='rel', doses=(1.15, 1.3),
                doses_b0=(0.3, 0.6),      # em jovem_b0 (β = 1e-4) multiplicar não muda nada: usa valores absolutos
                doses_abs={'vl_final': (0.5, 0.75), 'vl20': (1.0, 1.3)}),   # vl_final (β = 0,258): β dobrado e triplicado; vl20 (β = 0,75): +33% e +73% (limite físico β ≲ 1,4)
    # Limite físico do push-pull: o potencial de equilíbrio sináptico é (E_e + β·E_i)/(1 + β) = −75β/(1+β) mV.
    # β = 1,5 → −45 mV (limítrofe: comando ×11); β = 2 → −50 mV (a célula nunca dispara: força 0). Use β ≲ 1,4.
    'C':   dict(nome='entrada comum reduzida', param='common_sd', modo='rel', doses=(0.75, 0.5)),
}

# Guo et al. 2024 (GeroScience 46:3249–3261), vasto lateral, rampa até 20% MVC, média ± dp, jovens vs idosos (seção Resultados):
#   pico de disparo 9,63 ± 2,20 vs 9,35 ± 1,94 pps (p = 0,154) · ΔF 3,11 ± 0,77 vs 1,86 ± 0,65 pps (p = 0,006)
#   limiar de recrutamento 10,60 ± 3,37 vs 10,75 ± 3,55 % MVC (p = 0,604) · desrecrutamento 10,14 ± 3,40 vs 10,18 ± 3,39 % (p = 0,866)
#   coerência alfa na rampa: menor nos idosos (1,60 ± 0,19 vs 1,38 ± 0,11, p < 0,001) → entrada comum reduzida
GUO = dict(
    DeltaF_hassan=dict(jovem=(3.11, 0.77), idoso=(1.86, 0.65), sinal=-1),   # Guo usa só o método poly5; o
    DeltaF_guo=dict(jovem=(3.11, 0.77), idoso=(1.86, 0.65), sinal=-1),      # Hassan entra como verificação
    pico_poly5=dict(jovem=(9.63, 2.20), idoso=(9.35, 1.94), sinal=0),      # 0 = sem diferença significativa
    RT_mediana=dict(jovem=(10.60, 3.37), idoso=(10.75, 3.55), sinal=0),
)
# "Sem efeito" no modelo = |Δ| ≤ metade do dp dos jovens de Guo (critério deste trabalho, não do artigo).
TOL_SEM_EFEITO = {k: 0.5 * v['jovem'][1] for k, v in GUO.items() if v['sinal'] == 0}
# =========================================================

OBSERVAVEIS = [('DeltaF_hassan', 'ΔF Hassan (pps)'), ('DeltaF_guo', 'ΔF Guo (pps)'), ('pico_poly5', 'pico poly5 (pps)'),
               ('RT_mediana', 'RT mediana (% MVC)'), ('histerese', 'DRT − RT (% MVC)'), ('taxa_recrut', 'taxa no recrutamento (pps)'),
               ('comando_pico', 'comando no pico (variação relativa; +1 = dobro)')]


def doses_de(h, base):
    H = HIPOTESES[h]
    if base in H.get('doses_abs', {}): return H['doses_abs'][base], 'abs'
    if base.endswith('b0') and 'doses_b0' in H: return H['doses_b0'], 'abs'
    return H['doses'], H['modo']


def derivar(base, h, dose):
    H = HIPOTESES[h]; ds, modo = doses_de(h, base)
    R = copy.deepcopy(rf.REFERENCIAS[base])
    v0 = R.get(H['param'], rf.COMUM.get(H['param']))
    R[H['param']] = dose if modo == 'abs' else v0 * dose
    nome = f'{base}__{h}_{dose:g}'
    R['descricao'] = f"{base} com {H['param']} = {R[H['param']]:g} ({H['nome']})"
    rf.REFERENCIAS[nome] = R
    return nome, R[H['param']]


def resumir(avs):
    dh = [x for av in avs for x in av['DeltaF_hassan'].values()]
    dg = [x for av in avs for x in av['DeltaF_guo'].values()]
    uu = [u for av in avs for u in av['unidades'] if 'RT_pctMVC' in u]
    med = lambda k: float(np.median([u[k] for u in uu])) if uu else None
    return dict(DeltaF_hassan=media(dh)[0], DeltaF_hassan_n=len(dh), DeltaF_guo=media(dg)[0], DeltaF_guo_n=len(dg),
                pico_poly5=media([u['pico_poly5_pps'] for u in uu])[0], RT_mediana=med('RT_pctMVC'),
                histerese=med('histerese_pctMVC'), taxa_recrut=med('taxa_recrut_pps'),
                unidades_recrutadas=len(uu) / max(1, len(avs)), erro_rms=media([av['rms'] for av in avs])[0])


def comando_pico(knots):
    return max(v for _, v in knots)


def pre_escala(sim, nome, tk, vk, log, max_passos=6, tol_pct=3.):
    """Multiplica o comando inteiro da referência por um fator s até a força de pico (suavizada) ficar a
    ±tol_pct do alvo. Necessário quando a alteração muda muito a excitabilidade (p. ex., PIC 40%: o comando
    da referência não recruta ninguém e o controle iterativo, limitado a ×1,35 por tentativa, demoraria)."""
    s, lo, hi = 1.0, None, None
    for passo in range(max_passos):
        knots = [[float(x), float(v * s)] for x, v in zip(tk, vk)]
        tr, P = pr.simular_pool(sim, nome, 1, protocol='perfil', ramp_s=10., plateau_s=0., knots=knots)
        t, F = pr.forca(tr, P); pico = float(pr.suavizar(F).max())
        log(f'    pré-escala {passo}: comando ×{s:.3f} → força de pico {pico:.1f}% MVC')
        if abs(pico - PICO_PCT) <= tol_pct: break
        if pico < PICO_PCT: lo = s
        else: hi = s
        if lo is not None and hi is not None: s = (lo + hi) / 2          # bisseção quando o alvo está cercado
        elif pico < 0.5: s *= 1.5                                        # ninguém recrutado: passo grande
        else: s *= float(np.clip((PICO_PCT / pico) ** 0.7, 0.6, 1.5))
    if pico < 0.5 * PICO_PCT:
        log(f'    ATENÇÃO: mesmo com o comando ×{s:.1f} a força de pico ficou em {pico:.1f}% MVC — condição provavelmente inviável')
    return vk * s, s


def rodar_condicao(sim, nome, knots_base, sementes, max_it, log):
    tk = np.array([k[0] for k in knots_base]); vk = np.array([k[1] for k in knots_base])
    vk, escala = pre_escala(sim, nome, tk, vk, log)
    knots, hist = pr.seguir_forca(sim, nome, lambda t: pr.alvo_triangulo(t, PICO_PCT), 10., 0.,
                                  lambda t: np.interp(t, tk, vk), seed=SEMENTES_CONTROLE, max_it=max_it, log=log, paciencia=PACIENCIA, monotono=True)
    avs = []
    for sd in sementes:
        av = avaliar(sim, nome, knots, sd); avs.append(av)
        log(f'    semente {sd}: força pico {av["pico_forca"]:.1f}% (RMS {av["rms"]:.2f}); ΔF Hassan '
            f'{media(list(av["DeltaF_hassan"].values()))[0]}, Guo {media(list(av["DeltaF_guo"].values()))[0]}')
    return dict(escala_inicial=escala, knots=knots, controle=[{k: v for k, v in h.items() if k != 'knots'} for h in hist], avaliacoes=avs)


def main():
    global REFERENCIAS_BASE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, default=PASTA_POWERS)
    ap.add_argument('--referencia', type=Path, default=PASTA_REFERENCIA)
    ap.add_argument('--saida', type=Path, default=PASTA_SAIDA)
    ap.add_argument('--processos', type=int, default=N_PROCESSOS)
    ap.add_argument('--hipoteses', nargs='+', default=list(HIPOTESES), choices=list(HIPOTESES))
    ap.add_argument('--referencias', nargs='+', default=['vl_final'])
    ap.add_argument('--condicoes', nargs='+', default=None, metavar='HIP:N',
                    help='só estas doses, p. ex. H1:1 H3:2 (N = posição da dose, da mais fraca para a mais forte)')
    ap.add_argument('--sementes', type=int, nargs='+', default=None)
    ap.add_argument('--rapido', action='store_true', help='teste: só a dose mais forte de H1, semente 1, 2 iterações')
    a = ap.parse_args()
    REFERENCIAS_BASE = tuple(a.referencias)
    log = lambda s: print(s, flush=True)

    fref = a.referencia / 'resultados_referencias.json'
    if not fref.is_file():
        sys.exit(f'ERRO: não achei {fref}. Rode antes caracterizar_referencias.py (ou aponte --referencia).')
    if not a.powers.is_dir():
        sys.exit(f'ERRO: PASTA_POWERS não existe: {a.powers}\nAjuste PASTA_POWERS no topo do arquivo.')
    REF = json.loads(fref.read_text(encoding='utf-8'))
    out = a.saida.resolve(); (out / 'condicoes').mkdir(parents=True, exist_ok=True)
    # cache compartilhado com a caracterização: simulações da referência não são refeitas
    sim = Simulador(a.powers.resolve(), a.referencia.resolve(), a.processos)
    sementes = (1,) if a.rapido else tuple(a.sementes or SEMENTES)
    escolha = {c.split(':')[0]: int(c.split(':')[1]) for c in a.condicoes} if a.condicoes else None
    max_it = 2 if a.rapido else MAX_ITERACOES

    plano = []
    for base in REFERENCIAS_BASE:
        for h in (['H1'] if a.rapido else (list(escolha) if escolha else a.hipoteses)):
            ds, _ = doses_de(h, base)
            for n, d in enumerate(ds, 1):
                if escolha and n != escolha[h]: continue
                if not a.rapido or n == len(ds): plano.append((base, h, d, n))
    log(f'{len(plano)} condição(ões) × {len(sementes)} semente(s); {a.processos} processo(s). '
        'O tempo restante é estimado a partir da 1ª condição concluída.')

    t0 = time.perf_counter(); linhas, U, feitas = [], [], []
    base_res = {}
    for base in REFERENCIAS_BASE:
        r = REF['referencias'][base]
        avs = [av for av in r['avaliacoes'] if av['seed'] in sementes]
        base_res[base] = dict(resumir(avs), comando_pico=1.0, _cmd=comando_pico(r['knots']))
        linhas.append(dict(referencia=base, hipotese='referência', parametro='', valor=None, dose=None, intensidade=0, **{k: v for k, v in base_res[base].items() if k != '_cmd'}))
    for i, (base, h, d, n) in enumerate(plano, 1):
        nome, valor = derivar(base, h, d)
        arq = out / 'condicoes' / f'{nome}{"_rapido" if a.rapido else ""}.json'
        log(f'[{i}/{len(plano)}] {rf.REFERENCIAS[nome]["descricao"]}  ({time.perf_counter() - t0:.0f} s)')
        if arq.is_file():
            res = json.loads(arq.read_text(encoding='utf-8')); log('    (já feita, lida do disco)')
        else:
            tc = time.perf_counter()
            res = rodar_condicao(sim, nome, REF['referencias'][base]['knots'], sementes, max_it, log)
            arq.write_text(json.dumps(res, default=float), encoding='utf-8')
            feitas.append(time.perf_counter() - tc); falta = len(plano) - i
            log(f'    condição concluída em {feitas[-1] / 60:.0f} min; faltam {falta} → ~{falta * np.mean(feitas) / 3600:.1f} h')
        s = resumir(res['avaliacoes']); s['comando_pico'] = comando_pico(res['knots']) / base_res[base]['_cmd']
        # efeito PAREADO por semente (mesma entrada aleatória na referência e na condição): média e erro padrão
        refsem = {av['seed']: resumir([av]) for av in REF['referencias'][base]['avaliacoes']}
        par = {}
        for k, _ in OBSERVAVEIS:
            if k == 'comando_pico': continue
            dd = [resumir([av])[k] - refsem[av['seed']][k] for av in res['avaliacoes']
                  if av['seed'] in refsem and resumir([av])[k] is not None and refsem[av['seed']][k] is not None]
            par[f'par_{k}'] = float(np.mean(dd)) if dd else None
            par[f'ep_{k}'] = float(np.std(dd, ddof=1) / np.sqrt(len(dd))) if len(dd) > 1 else None
            par[f'n_{k}'] = len(dd)
        linhas.append(dict(referencia=base, hipotese=h, parametro=HIPOTESES[h]['param'], valor=valor, dose=d, intensidade=n, **s, **par))
        for av in res['avaliacoes']:
            for u in av['unidades']: U.append(dict(condicao=nome, hipotese=h, **u))

    # efeitos relativos
    ef = []
    for L in linhas:
        if L['hipotese'] == 'referência': continue
        B = base_res[L['referencia']]; row = {k: L[k] for k in ('referencia', 'hipotese', 'parametro', 'valor', 'dose', 'intensidade')}
        for k, _ in OBSERVAVEIS:
            row[f'd_{k}'] = None if L[k] is None or B[k] is None else L[k] - B[k]
            if f'par_{k}' in L:   # efeito pareado por semente (preferível ao de médias agrupadas)
                row[f'par_{k}'] = L[f'par_{k}']; row[f'ep_{k}'] = L[f'ep_{k}']; row[f'n_{k}'] = L[f'n_{k}']
        ef.append(row)
    an.write_csv(out / 'condicoes.csv', linhas); an.write_csv(out / 'efeitos_relativos.csv', ef); an.write_csv(out / 'unidades.csv', U)
    relatorio(ef, linhas, out); figura(linhas, base_res, out)
    log(f'Concluído em {time.perf_counter() - t0:.0f} s. Resultados em {out}')


def relatorio(ef, linhas, out):
    f = lambda v, d=2: '—' if v is None else f'{v:+.{d}f}'
    L = ['# Experimentos de envelhecimento: efeito relativo (condição − referência)', '',
         'Protocolo de Guo et al. 2024 (triângulo 20% MVC, força controlada). Uma alteração por condição.',
         'Com mais de uma referência, uma hipótese só é aceita se o SINAL de cada efeito for o mesmo em todas.', '',
         '| Referência | Hipótese | Parâmetro = valor | ' + ' | '.join(n for _, n in OBSERVAVEIS) + ' |',
         '|' + '---|' * (3 + len(OBSERVAVEIS))]
    for r in ef:
        L.append(f"| {r['referencia']} | {r['hipotese']} | {r['parametro']} = {r['valor']:g} | " +
                 ' | '.join(f(r[f'd_{k}']) for k, _ in OBSERVAVEIS) + ' |')
    # consistência entre referências: sinal da dose mais forte
    L += ['', '## Sinal do efeito na dose mais forte em que o observável foi medido, nas duas referências', '',
          '| Hipótese | ' + ' | '.join(n for _, n in OBSERVAVEIS) + ' |', '|' + '---|' * (1 + len(OBSERVAVEIS))]
    sg = lambda v: '?' if v is None else ('+' if v > 0 else '−' if v < 0 else '0')
    for h in dict.fromkeys(r['hipotese'] for r in ef):
        cel = []
        for k, _ in OBSERVAVEIS:
            s, vals, usadas = [], [], []
            for base in REFERENCIAS_BASE:
                rr = [r for r in ef if r['hipotese'] == h and r['referencia'] == base]
                rr = [r for r in rr if r[f'd_{k}'] is not None]        # ΔF pode ser não mensurável (0 pares válidos)
                if rr:
                    forte = max(rr, key=lambda r: r['intensidade'])
                    s.append(sg(forte[f'd_{k}'])); vals.append(forte[f'd_{k}']); usadas.append(forte['valor'])
                else:
                    s.append('?'); vals.append(None)
            txt = '/'.join(s)
            G = GUO.get(k)
            if G is not None and len(vals) == len(REFERENCIAS_BASE) and None not in vals:
                if G['sinal'] == 0:
                    ok = [abs(v) <= TOL_SEM_EFEITO[k] for v in vals]
                    txt += ' ✔' if all(ok) else (' ✘' if not any(ok) else ' (parcial)')
                else:
                    ok = [np.sign(v) == G['sinal'] for v in vals]
                    txt += ' ✔' if all(ok) else (' ✘' if not any(ok) else ' (diverge)')
            elif len(set(s)) > 1:
                txt += ' (diverge)'
            if usadas:
                txt += ' [' + '/'.join(f'{u:g}' for u in usadas) + ']'
            cel.append(txt)
        L.append(f'| {h} ({HIPOTESES[h]["nome"]}) | ' + ' | '.join(cel) + ' |')
    gd = lambda k: f"{GUO[k]['idoso'][0] - GUO[k]['jovem'][0]:+.2f}{'' if GUO[k]['sinal'] else ' (n.s.)'}" if k in GUO else '—'
    L.append('| **Guo et al. 2024 (idosos − jovens)** | ' + ' | '.join(gd(k) for k, _ in OBSERVAVEIS) + ' |')
    L += ['', 'Formato: sinal em jovem_b0 / sinal em jovem_b1 [valor do parâmetro usado em cada uma]. ✔ = as duas referências mudam como em Guo; ✘ = nenhuma muda; '
          '(diverge)/(parcial) = só uma muda como em Guo. Para observáveis sem diferença em Guo (n.s.), "muda como em Guo" = '
          '|Δ| ≤ metade do dp dos jovens (' + ', '.join(f'{k}: {v:.2f}' for k, v in TOL_SEM_EFEITO.items()) + ').',
          'Compare também a MAGNITUDE com a linha de Guo: ΔF caiu 1,25 pps (−40%) nos idosos.',
          'ΔF com poucos testes válidos é ruidoso: veja DeltaF_*_n em condicoes.csv antes de interpretar. '
          '"—" no ΔF = nenhum par válido (recrutamento comprimido): é um resultado, não uma falha do script.']
    (out / 'RELATORIO_ENVELHECIMENTO.md').write_text('\n'.join(L) + '\n', encoding='utf-8')


def figura(linhas, base_res, out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    obs = OBSERVAVEIS[:4] + OBSERVAVEIS[-1:]
    fig, ax = plt.subplots(1, len(obs), figsize=(4 * len(obs), 3.8), layout='constrained')
    cores = {'H1': '#2a78d6', 'H2a': '#eb6834', 'H2b': '#b8860b', 'H3': '#7b4bb8', 'C': '#3a9a5b'}
    estilo = {r: (('-', 'o') if r.endswith('b0') else ('--', 's')) for r in REFERENCIAS_BASE}
    for j, (k, nome) in enumerate(obs):
        a = ax[j]; a.axhline(0, color='k', lw=.8)
        for base in REFERENCIAS_BASE:
            for h in HIPOTESES:
                rr = sorted([r for r in linhas if r['referencia'] == base and r['hipotese'] == h], key=lambda r: r['intensidade'])
                if not rr: continue
                x = [0] + [r['intensidade'] for r in rr]     # 0 = referência; 1, 2, 3 = doses na ordem de HIPOTESES
                y = [0] + [None if r[k] is None or base_res[base][k] is None else r[k] - base_res[base][k] for r in rr]
                ls, mk = estilo[base]
                a.plot(x, [np.nan if v is None else v for v in y], ls=ls, marker=mk, color=cores[h], ms=4,
                       label=(f'{h} {base[-2:]}' if len(REFERENCIAS_BASE) > 1 else h) if j == 0 else None)
        a.set(title=f'Δ {nome}', xlabel='intensidade da alteração (0 = jovem)'); a.grid(alpha=.3)
    ax[0].set_ylabel('condição − referência'); fig.legend(loc='outside right', fontsize=8, frameon=False)
    fig.savefig(out / 'figura_assinaturas.png', dpi=150); plt.close(fig)


if __name__ == '__main__':
    main()
