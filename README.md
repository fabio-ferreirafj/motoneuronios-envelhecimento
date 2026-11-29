# Perda de PIC e reorganização da entrada em um pool de motoneurônios envelhecido

![Esquema do modelo](imagens/fig1_esquema.png)

**Resumo.** O ΔF, estimado por pares de unidades motoras, é menor em idosos e costuma ser lido como perda de corrente persistente de entrada (PIC). Testamos se a perda de PIC explica a queda do ΔF e o que explica o pico preservado. Com perda de 14% da PIC e reorganização parcial, o modelo obteve ΔF de −1,12 pps (Guo: −1,25) e pico de −0,62 pps (Guo: −0,28). A perda de PIC é suficiente para explicar a queda do ΔF e a reorganização da entrada pode conciliar os estudos quanto ao pico.

**Autor:** Fábio Ferreira de Freitas Júnior, UNICAMP · [LinkedIn](https://www.linkedin.com/in/f%C3%A1bio-ferreira-4b923a25a/)


**Contexto:** projeto da disciplina IA755, UNICAMP, 2026. Não revisado por pares.

---

Código, resultados e figuras do projeto da disciplina IA755 (UNICAMP): um pool de 20 motoneurônios do modelo de
Powers & Heckman (2015), calibrado nas unidades motoras do vasto lateral de adultos jovens (Avrillon et al., 2024)
e comparado com jovens e idosos de Guo et al. (2024).

O que **não** está aqui (baixe das fontes originais):

| Item | Onde obter |
|---|---|
| Modelo de motoneurônio (Powers & Heckman, 2015) | ModelDB 183949 — <https://modeldb.science/183949> (pasta `Discharge_hysteresis`) |
| Trens de disparo do vasto lateral (Avrillon et al., 2024) | figshare — <https://doi.org/10.6084/m9.figshare.24640944> |

`dados_avrillon_derivados/` traz apenas as tabelas resumidas que `analisar_avrillon.py` calcula a partir desses dados
(por unidade, por nível e pares para o ΔF), usadas como alvos da calibração.

## Requisitos

- Python ≥ 3.9 com `numpy`, `scipy`, `matplotlib`, `h5py` e `neuron` (`pip install neuron`).
- Os arquivos `.mod` do ModelDB 183949 compilados (`nrnivmodl` no Linux/macOS, `mknrndll` no Windows).
  Os arquivos do ModelDB não são alterados.
- Os scripts de simulação do pool de 20 células rodam com a variável `MJ_POOL=20`.

## Estrutura

| Arquivo | Conteúdo |
|---|---|
| `referencia.py` | parâmetros do modelo jovem e a fonte de cada um |
| `motoneuronio.py` | núcleo de simulação (NEURON), cache e paralelismo |
| `musculo.py`, `protocolos.py`, `analise.py` | modelo muscular (Fuglevand et al., 1993), tarefas, controle iterativo da força e cálculo do ΔF (Hassan e Guo) |
| `analisar_avrillon.py` | extrai dos dados de Avrillon os alvos de calibração (→ `dados_avrillon_derivados/`) |
| `calibrar_musculo.py` | ajuste do músculo (R_T) aos dados do vasto lateral |
| `calibrar_vl.py` | calibração das propriedades de disparo (célula 0) com β ≈ 0 e β = 1 |
| `construir_pool20.py` | ganhos de entrada do pool de 20 células (expoente p) |
| `triagem_beta_v2.py` | escolha de β pelo ΔF no trapézio de 20% MVC |
| `verificar_v2.py` | verificação da célula 0 e validação por faixa de limiar |
| `caracterizar_referencias.py` | o modelo jovem na tarefa de Guo (triângulo de 20% MVC, 10 sementes) |
| `envelhecer.py` | mecanismos alternativos isolados (H2a, H2b, H3, C) |
| `reorganizar_p.py` | perda de PIC com e sem reorganização da entrada (doses e valores de p) |
| `efeitos_selecao_v2.py`, `tabela_efeitos.py` | efeitos pareados (idoso − jovem) por corte de limiar (0, 5 e 8% MVC) |
| `testes.py` | testes do músculo e reprodução das simulações |
| `figuras/` | scripts das figuras do artigo (6,3 in de largura, letras ≥ 9 pt, 300 dpi) |
| `resultados_v2/` | resultados usados no artigo (JSON/CSV e relatórios) |
| `resultados_vl/musculo/` | ajuste do modelo muscular |

`compensar.py`, `consolidar.py`, `controle_reorganizacao.py` e `selecao_unidades.py` são de uma versão anterior
do pool (10 células) e ficam só para rastreabilidade.

## Como reproduzir

Cada script descreve o uso completo no cabeçalho (`Uso: ...`). Em ordem:

```bash
P="--powers CAMINHO/PARA/Discharge_hysteresis"

python analisar_avrillon.py                              # alvos a partir dos dados do figshare
python calibrar_musculo.py --avrillon dados_avrillon_derivados
python calibrar_vl.py $P --avrillon dados_avrillon_derivados --estagio tudo   # várias horas
MJ_POOL=20 python construir_pool20.py $P --saida <pasta>
MJ_POOL=20 python triagem_beta_v2.py  $P --saida <pasta>
MJ_POOL=20 python verificar_v2.py     $P --avrillon dados_avrillon_derivados --triagem <triagem_beta_v2.json> --saida <pasta>
MJ_POOL=20 python caracterizar_referencias.py $P --saida <pasta do jovem>
MJ_POOL=20 python envelhecer.py       $P --referencia <pasta do jovem> --saida <pasta>
MJ_POOL=20 python reorganizar_p.py    $P --referencia <pasta do jovem> --saida <pasta> --dose 0.8 [--p-fixo 0.30]
python tabela_efeitos.py                                  # → resultados_v2/efeitos_todos_cortes.csv
```

As simulações ficam em cache (`<pasta>/cache`); um script interrompido retoma de onde parou.
Todas as condições usam as mesmas 10 sementes do jovem, de modo que os efeitos são pareados.

### Figuras

Todas leem os resultados de `resultados_v2/`; só a Figura 2 simula (uma semente do jovem).

```bash
cd figuras
python fig1_esquema.py
MJ_POOL=20 python fig2_jovem.py --powers CAMINHO/PARA/Discharge_hysteresis --cache <pasta para o cache>
python fig_dose.py
python fig_reorganizacao.py
python fig_mapa.py
python fig_alternativas.py
```

## Referências

- Avrillon, S., Hug, F., Enoka, R. M., Caillet, A. H. D., & Farina, D. (2024). *eLife*, 13, RP97085.
- Fuglevand, A. J., Winter, D. A., & Patla, A. E. (1993). *Journal of Neurophysiology*, 70(6), 2470–2488.
- Guo, Y., Jones, E. J., Škarabot, J., Inns, T. B., Phillips, B. E., Atherton, P. J., & Piasecki, M. (2024). *GeroScience*, 46, 3249–3261.
- Powers, R. K., & Heckman, C. J. (2015). *Journal of Neurophysiology*, 114(1), 184–198.
