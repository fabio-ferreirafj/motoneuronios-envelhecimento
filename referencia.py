# -*- coding: utf-8 -*-
"""Modelos de referência JOVEM (fixos). Todos os valores abaixo vêm de uma de três fontes:
  [MDB]  ModelDB 183949 (Powers & Heckman 2015), arquivos originais — população 'standard' e 'SlowM'
  [CAL]  calibrado contra Avrillon et al. 2024 (TA, unidades de limiar baixo, 20% MVC; calibrar_modelo.py)
  [EXT]  extensão/hipótese deste trabalho, com o teste que a motivou indicado no comentário

Há DUAS referências porque a razão inibição/excitação (β) não é identificável pelos alvos de unidade única:
β ≈ 0 e β = 1 ajustam ambos (perda 1,27 e 0,054) e produzem ΔF muito diferentes. Conclusões sobre o
envelhecimento só devem ser aceitas se valerem nas duas.
"""
import os
POOL = os.environ.get('MJ_POOL', '10')   # '10' = pool original (10 estratos); '20' = pool v2 (20 células, músculo calibrado no VL)
CELULAS = tuple(range(0, 20, 2)) if POOL == '10' else tuple(range(20))   # estratos do pool 'standard' [MDB]
N_UNIDADES = 200                     # escala de força apenas; %MVC não depende disso [EXT]

COMUM = dict(
    ar=1.0,            # sem inativação lenta de Na: ela não reproduz a queda no platô (≤0,31 pps com ar=0; teste da revisão) [EXT]
    cal_factor=1.0,    # densidade de L_Ca padrão (bandas 0,2–0,5 dos dendritos) [MDB]
    tau_e=20.0,        # τ do ruído por segmento, como Powers & Heckman 2017 (ModelDB 239582, init.hoc) [MDB-2017]
    common_tau=20.0,   # τ da entrada comum (mesmo valor) [EXT]
    dt=0.025,          # passo do artigo original (gramp.ses); diferença para 0,0125 medida na validação [MDB + teste]
)

MUSCULO = dict(R_P=100., T_L_ms=90., R_T=3., taxa_MVC=50.)   # Fuglevand et al. 1993 (genéricos) + MVC a 50 pps [EXT]
if POOL == '20':
    # Pool v2 (calibrar_musculo.py, vasto lateral de Avrillon): limiares exponenciais de RT_min (p1) a RT_max (maior limiar a 80% MVC);
    # MVC = cada estrato na taxa da regra f = a + b·(100 − RT) medida no VL (e não todos a 50 pps); R_T ajustado pela autoconsistência.
    _RTmin, _RTmax = 0.39, 78.7
    RT_ALVO = {c: _RTmin * (_RTmax / _RTmin) ** (k / (len(CELULAS) - 1)) for k, c in enumerate(CELULAS)}
    MUSCULO = dict(R_P=100., T_L_ms=90., R_T=1.9, taxa_MVC=None, mvc_a=9.46, mvc_b=0.136)
    COMUM['ruido_celula'] = 1   # ruído por segmento independente entre células (o comum continua compartilhado)

REFERENCIAS = {
    'jovem_b0': dict(
        descricao='inibição praticamente ausente (β = 1e-4, como o protocolo original)',
        inib_ratio=1e-4,          # razão multin/multex do protocolo original (SetConductances2.hoc: SLOPE2/SLOPE1) [MDB]
        ahp_gk_scale=0.68,        # [CAL] taxa no recrutamento (varredura: ×0,7 leva 5 → 8 pps)
        km_scale=1.0,             # [CAL] corrente lenta de K igual à população SlowM [MDB]
        std_e=2.232e-05,          # [CAL] ruído por segmento (S/cm²)
        common_sd=0.15,           # [CAL][EXT] entrada comum (desvio relativo); necessária: o ruído por segmento satura o CV em ~0,08
        nivel_calibracao_20=1.1708,   # multex em que a célula 0 dá a taxa humana de platô a 20% MVC (rampa 4 s)
        perda_calibracao=1.275,
        # ganho de entrada por célula [EXT]: recruta o estrato k a uma fração da rampa, preservando a ordem
        # (espalhamento; sem ele o ganho linear iguala os limiares). Calculado por controle_forca.espalhar.
        ganhos={0: 1.0, 2: 1.245204, 4: 1.64901, 6: 2.006045, 8: 2.458132, 10: 2.739834, 12: 3.037498,
                14: 3.502542, 16: 3.727011, 18: 3.936677},
        ganho_linear_ref=3.173989376,
    ),
    'jovem_b1': dict(
        descricao='inibição proporcional à excitação (β = 1, push-pull)',
        inib_ratio=1.0,           # [EXT] Powers & Heckman 2017; Beauchamp et al. 2023 (ΔF depende do padrão de inibição)
        ahp_gk_scale=0.618,       # [CAL]
        km_scale=0.76923077,      # [CAL]
        std_e=1.154e-05,          # [CAL]
        common_sd=0.05333333,     # [CAL][EXT]
        nivel_calibracao_20=3.7965,
        perda_calibracao=0.054,
        ganhos={0: 1.0, 2: 1.301927, 4: 1.532111, 6: 1.77571, 8: 2.059486, 10: 2.249773, 12: 2.46284,
                14: 2.69269, 16: 2.988414, 18: 3.441122},
        ganho_linear_ref=6.792636317100334,
    ),
}


# ---------------------------------------------------------------------------------------------------
# Referências calibradas com o VASTO LATERAL de Avrillon et al. 2024 (task 'KE'), mesmo músculo de Guo et al. 2024.
# Busca por coordenadas (1 semente, dt 0,025) + refinamento com a média de 3 sementes e dt 0,0125 (calibrar_modelo.py
# --task KE --etapa calibrar/refinar). Ganhos por célula: ganhos_referencia.py (passos 1a/1b de controle_forca.py).
REFERENCIAS.update({
    'vl_b0': dict(
        descricao='vasto lateral; inibição praticamente ausente (β = 1e-4)',
        inib_ratio=0.0001, ahp_gk_scale=0.60714286, km_scale=0.90909091,
        std_e=2.232e-05, common_sd=0.1056,
        nivel_calibracao_20=0.7526, perda_calibracao=1.1429660935375487,   # perda com 3 sementes, dt 0,0125
        ganhos={0: 1.0, 2: 1.456435, 4: 2.012243, 6: 2.561422, 8: 3.332359, 10: 3.831066, 12: 4.379505, 14: 4.875779, 16: 5.396846, 18: 5.846245},
        ganho_linear_ref=5.138882068266772,
    ),
    'vl_b1': dict(
        descricao='vasto lateral; inibição proporcional à excitação (β = 1)',
        inib_ratio=1.0, ahp_gk_scale=0.63654, km_scale=1.01538461,
        std_e=1.049e-05, common_sd=0.02962962,
        nivel_calibracao_20=5.1003, perda_calibracao=8.49797782460708,   # perda com 3 sementes, dt 0,0125
        ganhos={0: 1.0, 2: 1.254914, 4: 1.475422, 6: 1.622989, 8: 1.802954, 10: 2.047546, 12: 2.199605, 14: 2.437671, 16: 2.619244, 18: 3.107841},
        ganho_linear_ref=9.740491568894164,
    ),
})

# ---------------------------------------------------------------------------------------------------
# REFERÊNCIA ÚNICA DO TRABALHO (calibrar_vl.py): vasto lateral de Avrillon et al. 2024.
#  • β = 0,258 escolhido pelo ΔF do VL de Avrillon (2,81 pps; triagem β = 0…1, ajuste quadrático; faixa compatível 0–0,39);
#  • ahp_gk/km/std_e/common_sd calibrados em 10/20/30% MVC ao mesmo tempo (2 sementes, dt 0,0125; ahp_tau livre → 1);
#  • ganhos: recrutamento espalhado uniformemente na rampa de 4 s até 90% (ganhos absolutos; ganho_linear_ref = 0).
#  Verificação (trapézio 20% MVC, 3 sementes): ΔF 3,17 ± 0,54 pps (alvo 2,81); taxa no platô cai com o limiar como em humanos.
REFERENCIAS['vl_final'] = dict(
    descricao='vasto lateral (Avrillon 2024); β = 0,258 escolhido pelo ΔF; calibração em 10/20/30% MVC',
    inib_ratio=0.258, ahp_gk_scale=0.590957, ahp_tau_scale=1.0, km_scale=1.02894,
    std_e=1.7e-05, common_sd=0.07607885300419898,
    nivel_calibracao_20=1.1569, perda_calibracao=9.567446406882178,
    ganhos={0: 1.0, 2: 1.326317, 4: 1.768818, 6: 2.1889, 8: 2.585456, 10: 2.959165, 12: 3.463327, 14: 3.886336, 16: 4.29337, 18: 4.663319},
    ganho_linear_ref=0.0,
)


def parametros(ref, cell, seed, **protocolo):
    """Dicionário de parâmetros de UMA simulação (uma célula) da referência 'ref'."""
    from motoneuronio import params
    R = REFERENCIAS[ref]
    comum = {k: R.get(k, v) for k, v in COMUM.items()}       # uma referência derivada pode sobrescrever, p. ex., cal_factor
    return params(**comum, km_scale=R['km_scale'], ahp_gk_scale=R['ahp_gk_scale'], ahp_tau_scale=R.get('ahp_tau_scale', 1.0), std_e=R['std_e'],
                  common_sd=R['common_sd'], inib_ratio=R['inib_ratio'], gain_a=R.get('ganho_linear_ref', 0.0),
                  gain_c=R['ganhos'][cell], cell=cell, seed=seed, **protocolo)

# ---------------------------------------------------------------------------------------------------
# Pool v2 (MJ_POOL=20): mesma calibração do neurônio (vl_final), 20 células e ganhos de construir_pool20.py,
# lidos de resultados_v2/referencia_vl20.json (ou do caminho em MJ_VL20).
if POOL == '20':
    import copy as _copy, json as _json
    _arq = os.environ.get('MJ_VL20', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'resultados_v2', 'referencia_vl20.json'))
    if os.path.isfile(_arq):
        _d = _json.load(open(_arq, encoding='utf-8'))
        REFERENCIAS['vl20'] = dict(_copy.deepcopy(REFERENCIAS['vl_final']), ganhos={int(k): float(v) for k, v in _d['ganhos'].items()},
                                   descricao='pool v2: 20 células, músculo calibrado no VL, limiares exponenciais 0,39–78,7% MVC')
        if 'beta' in _d:   # β re-escolhido no pool v2 pelo ΔF do VL (triagem_beta_v2.py); neurônio interpolado entre vl_b0 e vl_b1
            REFERENCIAS['vl20'].update(inib_ratio=_d['beta'], nivel_calibracao_20=_d['nivel_calibracao_20'], **_d['theta'])
        # Robustez ao β (MJ_VL20_BETA, p. ex. 0.5): o mesmo pool v2 com outro β; neurônio interpolado entre vl_b0 e vl_b1
        # exatamente como em triagem_beta_v2.py; ganhos iguais aos do vl20 (mesma regra, p = 0,30).
        _bb = os.environ.get('MJ_VL20_BETA')
        if _bb:
            _w = float(_bb); _A, _B = REFERENCIAS['vl_b0'], REFERENCIAS['vl_b1']
            _th = {q: float(_A[q] ** (1 - _w) * _B[q] ** _w) for q in ('ahp_gk_scale', 'km_scale', 'std_e', 'common_sd')}
            REFERENCIAS['vl20b'] = dict(_copy.deepcopy(REFERENCIAS['vl20']), inib_ratio=_w, ahp_tau_scale=1.0,
                                        nivel_calibracao_20=float(_A['nivel_calibracao_20'] ** (1 - _w) * _B['nivel_calibracao_20'] ** _w),
                                        descricao=f'pool v2 com β = {_w:g} (robustez)', **_th)
