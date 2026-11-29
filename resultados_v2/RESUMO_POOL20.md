# Pool v2 (20 células, músculo calibrado no VL, β = 0,75): resultados (02–03/11/2026)

Hipóteses isoladas em `resultados_v2/hipoteses/` (envelhecer.py); PIC + reorganização em `resultados_v2/envelhecimento/` (reorganizar_p.py).

Tarefa de Guo et al. 2024 (triângulo de 20% MVC, 10 s + 10 s). 10 sementes pareadas. O comando segue a força média de 3 sementes.
Unidades com limiar ≥ 5% MVC, comparáveis às decompostas por HDsEMG. Script: `efeitos_selecao_v2.py`.

## Jovem (resultados_v2/jovem)

| | Guo, jovens | Pool v2 | Pool antigo (10 estratos) |
|---|---|---|---|
| ΔF Guo (pps) | 3,11 ± 0,77 | 3,22 | 2,27 |
| Pico poly5 (pps) | 9,63 ± 2,2 | 10,58 | 13,23 |
| Limiar médio (% MVC) | 10,6 | 11,65 | 9,9 |
| Força: pico / RMS | 20 | 19,7 / 1,81 | 27,2 / 3,56 |

## Envelhecimento: efeito pareado (idoso − jovem), média ± EP

Reorganização = expoente p da regra de ganhos g_k = (θ_k/θ_0)·(RT_0/RT_k)^p. No jovem, p = 0,30. O valor p = 0,75 foi ajustado para trazer os limiares de volta aos do jovem (reorganizar_p.py).

| Condição | ΔF (pps) | Pico (pps) | Limiar (% MVC) | Força de pico (%) |
|---|---|---|---|---|
| PIC 0,9, sem reorganização (p 0,30) | −0,92 ± 0,13 | −1,47 ± 0,12 | −1,29 ± 0,20 | 18,5 |
| PIC 0,7, sem reorganização (p 0,30) | −3,07 ± 0,11 | −2,01 ± 0,17 | −1,12 ± 0,50 | 26,0 |
| PIC 0,7, p 0,50 | −2,25 ± 0,13 | −1,35 ± 0,21 | −0,52 ± 0,32 | 20,6 |
| **PIC 0,86 (dose de Guo), p 0,50** | **−1,12 ± 0,10** | **−0,62 ± 0,17** | **−0,48 ± 0,19** | 20,4 |
| PIC 0,8, sem reorganização (p 0,30) | −1,86 ± 0,17 | −2,47 ± 0,25 | −0,53 ± 0,34 | 20,4 |
| PIC 0,8, p 0,40 | −2,11 ± 0,09 | −1,05 ± 0,14 | −0,42 ± 0,36 | 21,5 |
| **PIC 0,8, p 0,50** | **−1,66 ± 0,14** | **−0,34 ± 0,22** | **+0,11 ± 0,26** | 22,3 |
| PIC 0,8, p 0,60 | −1,49 ± 0,10 | +0,30 ± 0,39 | −0,65 ± 0,32 | 21,5 |
| PIC 0,8, p 0,75 (limiares do jovem) | −0,97 ± 0,15 | +1,17 ± 0,20 | −1,57 ± 0,17 | 19,3 |
| Controle: p 0,75 com PIC intacta | +0,63 ± 0,12 | +2,64 ± 0,16 | −0,28 ± 0,22 | 20,8 |
| H2a corrente lenta de K ×1,5 | −0,40 ± 0,11 | −1,27 ± 0,18 | −1,79 ± 0,21 | 23,7 |
| H2b AHP ×1,25 | −0,64 ± 0,13 | −1,40 ± 0,13 | −0,77 ± 0,30 | 19,6 |
| H3 inibição β 0,75 → 1,0 | −0,91 ± 0,09 | −1,10 ± 0,13 | −0,99 ± 0,31 | 21,5 |
| C entrada comum ×0,5 | +0,08 ± 0,10 | −0,04 ± 0,06 | +0,04 ± 0,08 | 19,3 |
| **Guo (idosos − jovens)** | −1,25 | −0,28 (n.s.) | +0,15 (n.s.) | 20 |
| Orssatto 2021 (sóleo / TA) | −0,99 / −1,46 | −2,1 / −2,0 | −1,5 / −2,1 | — |

Leitura:
- A perda de PIC derruba o ΔF em todas as condições. Só a reorganização, sem perda de PIC, aumenta o ΔF (+0,63). Portanto a queda do ΔF vem da PIC.
- O efeito sobre o pico cresce de forma monotônica com p: −2,47 → −1,05 → −0,34 → +0,30 → +1,17.
  - Sem reorganização, o padrão é o de Orssatto e Hassan (pico cai).
  - Com reorganização parcial (p 0,5–0,6), é o padrão de Guo (ΔF cai, pico e limiar inalterados).
- Ressalvas:
  - p = 0,75 deixa as 2 maiores unidades sem recrutar até 20% MVC; a queda do limiar ali é em parte efeito de seleção.
  - Nas condições parciais, a força média das 10 sementes fica em 21–22% (variação entre sementes; nas 3 sementes de controle, RMS 0,7–1,5% MVC).
  - O ΔF de p 0,40 (−2,11) sai um pouco fora da tendência; é provável que seja ruído de seleção de unidades.
- Dose: sem reorganização, o ΔF cai ~1 pps por 10% de PIC (−0,92, −1,86, −3,07). A queda de Guo corresponde a ~13–15% de PIC.
- Hipóteses isoladas: nenhuma reproduz Guo. A inibição maior também reduz o ΔF (−0,91), mas derruba o pico (−1,10). A entrada comum ×0,5 não tem efeito.
- Dose de Guo (PIC −14%, escolhida pela curva dose–resposta) com reorganização parcial p 0,5: ΔF −1,12 (Guo −1,25), pico −0,62 (−0,28 n.s.), limiar −0,48 (+0,15 n.s.); força 20,4%. É a condição que melhor reproduz Guo.

## Mapa PIC × reorganização (resultados_v2/mapa_efeitos.json), unidades ≥ 5%: ΔF / pico (força)

| PIC | p 0,30 | p 0,50 | p 0,60 |
|---|---|---|---|
| −10% | −0,92 / −1,47 (18,5) | −0,63 / −0,16 (20,9) | −0,41 / +1,17 (21,3) |
| −14% | −1,71 / −0,86 (25,0) | −1,12 / −0,62 (20,4) | −0,94 / +0,65 (22,2) |
| −20% | −1,86 / −2,47 (20,4) | −1,66 / −0,34 (22,3) | −1,49 / +0,30 (21,5) |
| −30% | −3,07 / −2,01 (26,0) | −2,25 / −1,35 (20,6) | −2,04 / −0,24 (21,7) |

O ΔF é controlado sobretudo pela dose de PIC; o pico, pela reorganização. Guo: PIC −14 a −20% com p 0,5–0,6. Orssatto/Hassan: sem reorganização. Nas células com força 25–26%, a queda do pico está subestimada em ~0,7 pps.

## Robustez a β (resultados_v2/robustez_beta05; MJ_VL20_BETA=0.5)
Jovem com β 0,5 (não calibrado): ΔF 4,10, pico 12,5 (força 26,8%). PIC −14%: sem reorganização ΔF −1,39, pico −2,04; com p 0,5 ΔF −1,23, pico −0,69. Mesmo padrão qualitativo que com β 0,75.

## Verificação de unidade única (β = 0,75; verificar_v2.py → VERIFICACAO_V2.md)
Célula 0, 10/20/30% MVC, mesmo procedimento da calibração. Dentro do IQR humano: CV (3/3), queda no platô (20 e 30%), taxa ao desrecrutar (10 e 20%).
Fora: taxa ao recrutar (10%: 9,44 vs 8,34; 20%: 7,06 vs 9,50; 30%: 7,16 vs 8,50) e taxa ao desrecrutar a 30% (6,86 vs 6,23). Perda 34,4 (modelo antigo 9,57), quase toda pela taxa ao recrutar a 20%.
Taxa no platô por faixa de limiar (validação): 0–5%: 14,9 vs 13,0; 5–10%: 12,0 vs 11,5; 10–15%: 9,7 vs 9,8; 15–20%: 5,8 vs 8,8 pps.

## Músculo: R_T
Com o limiar máximo fixo no observado (78,7%) e R_P = 100, o R_T de menor erro é 1,9 (1,56% MVC). resultados_vl/musculo/ajuste_RTmax_fixo.json.
