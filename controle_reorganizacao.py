# -*- coding: utf-8 -*-
"""Controle: a reorganização da entrada SEM perda de PIC.
Usa os ganhos reorganizados da condição 'PIC p% menor + reorganização' (consolidar.py), mas com a PIC intacta
(cal_factor = 1). Se essa condição já derrubar o ΔF, a queda não pode ser atribuída à PIC.
O comando é reajustado pela força média de 3 sementes (como no jovem) e o efeito é pareado em 10 sementes.
Uso: python controle_reorganizacao.py --powers ... [--referencia resultados_vl/referencia]
                                      [--consolidacao resultados_vl/consolidacao] [--dose 0.8] [--saida ...]"""
from pathlib import Path
import argparse, copy, json, time
import numpy as np
import referencia as rf
import protocolos as pr
import analise as an
from motoneuronio import Simulador
from caracterizar_referencias import avaliar, PICO_PCT
from consolidar import metricas_semente, OBS, SEMENTES, SEMENTES_CONTROLE
import envelhecer as ev

AQUI = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--powers', type=Path, default=ev.PASTA_POWERS)
    ap.add_argument('--referencia', type=Path, default=AQUI / 'resultados_vl' / 'referencia')
    ap.add_argument('--consolidacao', type=Path, default=AQUI / 'resultados_vl' / 'consolidacao')
    ap.add_argument('--saida', type=Path, default=AQUI / 'resultados_vl' / 'controle_reorganizacao')
    ap.add_argument('--base', default='vl_final'); ap.add_argument('--dose', default='0.8')
    ap.add_argument('--processos', type=int, default=ev.N_PROCESSOS)
    ap.add_argument('--sementes', type=int, nargs='+', default=list(SEMENTES)); a = ap.parse_args()
    log = lambda s: print(s, flush=True)
    out = a.saida.resolve(); out.mkdir(parents=True, exist_ok=True)
    REF = json.loads((a.referencia / 'resultados_referencias.json').read_text(encoding='utf-8'))['referencias'][a.base]
    C = json.loads((a.consolidacao / 'condicoes' / f'{a.base}__H1c_{a.dose}.json').read_text(encoding='utf-8'))
    nome = f'{a.base}__reorg_sem_PIC_{a.dose}'
    R = copy.deepcopy(rf.REFERENCIAS[a.base]); R['ganhos'] = {int(k): float(v) for k, v in C['ganhos'].items()}
    R['descricao'] = f'{a.base} com os ganhos reorganizados de PIC {a.dose} e PIC intacta'; rf.REFERENCIAS[nome] = R
    sim = Simulador(a.powers.resolve(), a.referencia.resolve(), a.processos); t0 = time.perf_counter()
    arq = out / f'{nome}.json'
    if arq.is_file():
        res = json.loads(arq.read_text(encoding='utf-8')); log('(já feita, lida do disco)')
    else:
        kb = np.array(REF['knots']); tk, vk = kb[:, 0], kb[:, 1]
        vk, s = ev.pre_escala(sim, nome, tk, vk, log)
        knots, hist = pr.seguir_forca(sim, nome, lambda t: pr.alvo_triangulo(t, PICO_PCT), 10., 0., lambda t: np.interp(t, tk, vk),
                                      seed=SEMENTES_CONTROLE, max_it=6, paciencia=2, monotono=True, log=log)
        avs = []
        for sd in a.sementes:
            av = avaliar(sim, nome, knots, sd); avs.append(av)
            m = metricas_semente(av); log(f"    semente {sd}: força pico {av['pico_forca']:.1f}%; ΔF Guo {m['DeltaF_guo']}")
        res = dict(ganhos=R['ganhos'], knots=knots, escala=s, avaliacoes=avs)
        arq.write_text(json.dumps(res, default=float), encoding='utf-8')
    refm = {av['seed']: metricas_semente(av) for av in REF['avaliacoes']}
    cm = {av['seed']: metricas_semente(av) for av in res['avaliacoes']}
    row = dict(condicao=nome)
    for k, _ in OBS:
        d = [cm[s][k] - refm[s][k] for s in cm if s in refm and cm[s][k] is not None and refm[s][k] is not None]
        row[f'd_{k}'] = float(np.mean(d)) if d else None
        row[f'ep_{k}'] = float(np.std(d, ddof=1) / np.sqrt(len(d))) if len(d) > 1 else None; row[f'n_{k}'] = len(d)
    row['testes_guo'] = sum(cm[s]['n_guo'] for s in cm); row['forca_pico'] = float(np.mean([cm[s]['forca_pico'] for s in cm]))
    an.write_csv(out / 'controle_reorganizacao.csv', [row])
    f = lambda k: '—' if row[f'd_{k}'] is None else f"{row[f'd_{k}']:+.2f} ± {row[f'ep_{k}'] or 0:.2f}"
    txt = '\n'.join(['# Controle: reorganização da entrada sem perda de PIC', '',
                     f'Ganhos de "PIC {a.dose} + reorganização", PIC intacta; {len(cm)} sementes pareadas com o jovem.', '',
                     '| ΔF Guo | ΔF Hassan | pico | limiar mediano | taxa no recrutamento | testes ΔF Guo | força de pico |', '|---|---|---|---|---|---|---|',
                     f"| {f('DeltaF_guo')} | {f('DeltaF_hassan')} | {f('pico')} | {f('RT_mediana')} | {f('taxa_recrut')} | {row['testes_guo']} | {row['forca_pico']:.1f} |"])
    (out / 'RELATORIO_CONTROLE.md').write_text(txt + '\n', encoding='utf-8'); log(txt)
    log(f'Concluído em {time.perf_counter() - t0:.0f} s')


if __name__ == '__main__':
    main()
