# Pool v2 (β = 0,75): verificação de unidade única

Parâmetros do neurônio (interpolados entre as calibrações preliminares, β = 0,75): ahp_gk_scale = 0.6291, km_scale = 0.9877, std_e = 1.267e-05, common_sd = 0.04071, ahp_tau_scale = 1
Perda (mesma da calibração): 34.38 (modelo antigo, β = 0,26: 9,57)

| Nível | Métrica | Humanos (VL) [IQR] | Modelo v2 | Dentro do IQR |
|---|---|---|---|---|
| 10% | plateau_rate | 12.028 [11.744–12.515] | 12.205 | (nível) |
| 10% | CV | 0.078 [0.068–0.090] | 0.086 | sim |
| 10% | drop | 0.866 [0.765–1.093] | — | — |
| 10% | rec_rate | 8.336 [7.911–9.055] | 9.442 | não |
| 10% | des_rate | 6.976 [6.337–7.300] | 6.770 | sim |
| 20% | plateau_rate | 12.961 [12.513–14.087] | 12.974 | (nível) |
| 20% | CV | 0.085 [0.078–0.093] | 0.087 | sim |
| 20% | drop | 1.399 [1.017–1.947] | 1.874 | sim |
| 20% | rec_rate | 9.496 [9.022–9.645] | 7.058 | não |
| 20% | des_rate | 6.231 [6.053–6.842] | 6.812 | sim |
| 30% | plateau_rate | 13.780 [12.999–14.716] | 13.872 | (nível) |
| 30% | CV | 0.088 [0.074–0.112] | 0.089 | sim |
| 30% | drop | 1.483 [0.852–2.194] | 1.172 | sim |
| 30% | rec_rate | 8.497 [8.377–9.223] | 7.163 | não |
| 30% | des_rate | 6.232 [5.670–6.571] | 6.862 | não |

## Taxa no platô por faixa de limiar (pool inteiro, trapézio de 20% MVC, 5 sementes) — validação

| Faixa de limiar (% MVC) | Humanos (mediana) | Modelo v2 (mediana) | n modelo |
|---|---|---|---|
| 0-5 | 12.96 | 14.86 | 44 |
| 5-10 | 11.47 | 11.96 | 11 |
| 10-15 | 9.77 | 9.67 | 11 |
| 15-20 | 8.81 | 5.75 | 20 |
