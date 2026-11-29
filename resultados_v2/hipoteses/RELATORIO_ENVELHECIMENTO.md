# Experimentos de envelhecimento: efeito relativo (condição − referência)

Protocolo de Guo et al. 2024 (triângulo 20% MVC, força controlada). Uma alteração por condição.
Com mais de uma referência, uma hipótese só é aceita se o SINAL de cada efeito for o mesmo em todas.

| Referência | Hipótese | Parâmetro = valor | ΔF Hassan (pps) | ΔF Guo (pps) | pico poly5 (pps) | RT mediana (% MVC) | DRT − RT (% MVC) | taxa no recrutamento (pps) | comando no pico (variação relativa; +1 = dobro) |
|---|---|---|---|---|---|---|---|---|---|
| vl20 | H2a | km_scale = 1.48155 | -1.22 | -0.71 | -1.31 | +0.85 | +0.62 | +0.05 | +0.44 |
| vl20 | H2b | ahp_gk_scale = 0.786325 | -1.10 | -1.00 | -1.26 | -1.53 | +1.39 | -0.78 | +0.09 |
| vl20 | H3 | inib_ratio = 1 | -1.29 | -1.25 | -0.85 | +0.62 | +0.92 | -1.09 | +0.89 |
| vl20 | C | common_sd = 0.0203554 | +0.05 | +0.05 | -0.02 | +0.01 | +0.02 | +0.14 | +0.00 |

## Sinal do efeito na dose mais forte em que o observável foi medido, nas duas referências

| Hipótese | ΔF Hassan (pps) | ΔF Guo (pps) | pico poly5 (pps) | RT mediana (% MVC) | DRT − RT (% MVC) | taxa no recrutamento (pps) | comando no pico (variação relativa; +1 = dobro) |
|---|---|---|---|---|---|---|---|
| H2a (adaptação lenta maior (km)) | − ✔ [1.48155] | − ✔ [1.48155] | − ✘ [1.48155] | + ✔ [1.48155] | + [1.48155] | + [1.48155] | + [1.48155] |
| H2b (AHP maior) | − ✔ [0.786325] | − ✔ [0.786325] | − ✘ [0.786325] | − ✔ [0.786325] | + [0.786325] | − [0.786325] | + [0.786325] |
| H3 (inibição maior) | − ✔ [1] | − ✔ [1] | − ✔ [1] | + ✔ [1] | + [1] | − [1] | + [1] |
| C (entrada comum reduzida) | + ✘ [0.0203554] | + ✘ [0.0203554] | − ✔ [0.0203554] | + ✔ [0.0203554] | + [0.0203554] | + [0.0203554] | 0 [0.0203554] |
| **Guo et al. 2024 (idosos − jovens)** | -1.25 | -1.25 | -0.28 (n.s.) | +0.15 (n.s.) | — | — | — |

Formato: sinal em jovem_b0 / sinal em jovem_b1 [valor do parâmetro usado em cada uma]. ✔ = as duas referências mudam como em Guo; ✘ = nenhuma muda; (diverge)/(parcial) = só uma muda como em Guo. Para observáveis sem diferença em Guo (n.s.), "muda como em Guo" = |Δ| ≤ metade do dp dos jovens (pico_poly5: 1.10, RT_mediana: 1.69).
Compare também a MAGNITUDE com a linha de Guo: ΔF caiu 1,25 pps (−40%) nos idosos.
ΔF com poucos testes válidos é ruidoso: veja DeltaF_*_n em condicoes.csv antes de interpretar. "—" no ΔF = nenhum par válido (recrutamento comprimido): é um resultado, não uma falha do script.
