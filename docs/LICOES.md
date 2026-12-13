# LIÇÕES VALIDADAS — Projeto Gênese (ALife)

Registro cumulativo. Cada entrada foi **medida**, não deduzida. Quando uma
hipótese falhou, ela está aqui com o número que a derrubou.

---

## L1. Entropia de Shannon não detecta estrutura com N fixo

**Sintoma.** Queria `H_spatial` como detector de ordem. Ele ficou em ~1.0 em
todos os regimes, inclusive no gás e no cristal.

**Causa.** Com N=1500 e 64 células, a ocupação satura: a entropia da *distribuição
de contagens* está limitada por log2(nº de caixas) e o número de partículas por
caixa já é alto. A normalização por `log2(bins²)` cria um teto que N finito nunca
alcança.

**Correção.** Duas coisas separadas:
- referência = entropia de um **gás ideal com a mesma N e mesma grade** (não o
  teto teórico);
- o detector de estrutura passou a ser `clustering_cv = std/mean` da ocupação,
  comparado ao valor de Poisson `1/√(N/bins²)`.

**Números (seed 11, bins=24, N=1500 → Poisson=0.62):**
```
gás           cv=0.62   Hn=0.999
cristal       cv=3.51   Hn=0.855
química       cv=0.61   Hn=1.000
```
`cv` separa os três; `Hn` não separa nada. **Regra: H_norm serve como controle
termodinâmico (1.0 = gás), nunca como evidência de vida.**

---

## L2. Zlib não mede complexidade estrutural

**Sintoma.** `LZ = len(zlib(estado))/len(estado)`. O cristal "comprimia pior"
que o gás: 0.938 vs 0.892 — invertido em relação ao esperado.

**Causa.** Zlib opera sobre *bytes*, e o estado era serializado como coordenadas
quantizadas. Ruído de quantização domina o dicionário; a estrutura de ocupação
(o que interessa) é invisível nessa representação.

**Correção.** LZ76 sobre a **grade de ocupação binária** 64×64, normalizado por um
controle aleatório com **exatamente o mesmo número de células ocupadas**. A
normalização por densidade é obrigatória: sem ela, ocupação maior parece
"mais complexa" por construção.

**Números:** gás 0.997, cristal 0.658. Ou seja, estrutura comprime.
**Regra: normalizar LZ pelo controle de mesma densidade, sempre.**

---

## L3. Informação mútua sem correção de viés é ruído

**Sintoma.** MI sinal↔velocidade reportava 0.0015–0.0030 bits no gás puro, onde
por construção não existe acoplamento.

**Causa.** Com N=1500 pontos e 8×8 caixas, o estimador plug-in de MI é
positivamente viesado. O viés é ~(bins-1)²/(2·N·ln2) ≈ 0.02 bits.

**Correção.** Subtrair o nulo obtido embaralhando o sinal (5 shuffles), mantendo
as marginais. `MI_corr = max(0, MI_obs − mean(MI_shuffled))`.

**Resultado.** Em todos os 5 regimes calibrados, `MI_corr = 0.0000`. O
acoplamento sinal→movimento no motor atual é **zero**, não pequeno.

**Regra:** qualquer MI reportada tem de vir com o nulo ao lado.

---

## L4. `abs()` da potência não-recíproca é obrigatório

**Sintoma.** Razão fora-do-equilíbrio saía negativa e impossível: −2.615, −0.721.

**Causa.** Potência não-recíproca é `Σ f_ij·Δv` e a soma **assinada** se cancela
em média (é um fluxo, não um estoque). Dividir por dissipação e obter negativo é
sintoma de cancelamento, não de física exótica.

**Correção.** Acumular o **módulo** da potência projetada por par:
`power_window += |f·Δv|·DT`. A razão passa a medir intensidade de fluxo.

---

## L5. Taxonomia precisa de estado intermediário explícito

**Sintoma.** A primeira `_diagnose` rotulava tudo de "INDEFINIDO" ou de
"EMERGÊNCIA" — dois extremos inúteis.

**Correção.** Cinco regimes nomeados, cada um com critério numérico contra a
referência de Poisson `P = 1/√(N/bins²)`:
```
MORTO (cristalizado)          cv > 2.2P  e lig < 1%  e maior < 5
CAOTICO (gás térmico)         cv < 1.25P  e lig < 1%
BORDA DO CAOS                 maior ≥ 12  e  cv > 1.6P
QUIMICA DIFUSA                maior ≥ 5   ou  média ≥ 3
MORTO (fallback)              speed < 0.2·√T_bath
```
**Regra: chamar polímero difuso de "emergência" é mentira.** O rótulo honesto
(`QUIMICA DIFUSA (polímeros sem compartimento)`) é o que evita autopromoção.

---

## L6. LZ76 em Python puro destrói o tempo real (641 ms)

**Sintoma.** HUD rodava a 26 passos/s em vez de 223. O universo parecia "lento".

**Medição por peça.** `tel.measure()` = 601 ms, sendo `lz_complexity` = 641 ms
(chamada 2×). Todo o resto somado dava 5,5 ms. `u.step()` = 4,1 ms.

**Causa.** `lz76` fazia `"".join(...)` sobre 4096 bits e varria a **string** com
índices. Trabalho O(n²) em Python interpretado.

**Correção.** Reescrito como kernel `@njit` sobre `np.ndarray`, com índices
inteiros e sem fatiamento de string.

**Resultado.** 641 ms → **4,6 ms** (139×). `measure()` 601 → 24 ms.
HUD 26 → 58 passos/s.
**Equivalência verificada** em 60 sequências aleatórias binárias: resultado
idêntico à versão Python. A calibração dos 5 regimes não mudou em nenhuma casa.

**Regra:** medir o custo de cada métrica antes de culpar a física. E ao
compilar uma métrica, provar equivalência numérica contra a versão de referência.

---

## L7. Erro de índice no render: ligações atravessando a tela

**Sintoma.** A visão descreveu "linhas longas e retas que atravessam quase todo o
ecrã… parecem mais uma grelha do que ligações químicas".

**Causa dupla.**
1. Bug de borda periódica: desenhar `xj − xi` sem *minimum image* faz uma ligação
   que cruza o toro atravessar o universo inteiro. Corrigido com `dx` dobrado em
   ±L/2 e réplicas 3×3.
2. Bug de índice no JS do HUD: eu usava `bv[i]/4095*W` (o **índice** do vértice)
   em vez de `X[bv[i]]/4095*W` (a **coordenada**). As ligações eram desenhadas
   nas posições erradas — e por acidente algumas caíam perto do lugar certo,
   o que tornava o bug sutil.

**Regra:** em visualização, se as linhas parecem atravessar a tela inteira,
suspeitar de borda periódica **e** de erro de indexação antes de suspeitar da física.

---

## L8. Telemetria medida por módulo congela quando o passo é composto

**Sintoma.** O HUD mostrava "passo 1861" no topo e "report passo 1" no painel.

**Causa.** Condição `if u.step_idx % 30 == 0`. Com `steps_per_tick = 2`, o índice
só visita inteiros de uma paridade e **nunca** acerta múltiplo de 30.

**Correção.** Medir por **distância percorrida**: `if u.step_idx - last_measured >= 30`.
Funciona com qualquer `steps_per_tick`.

**Regra:** gatilho de medição nunca por `% N` quando o contador avança em saltos.

---

## L9. Isotropia não fecha membrana (derrota do modelo, com prova)

**Contexto.** O regime de calibração chamado `membrana` produziu apenas
`maior=26, cv=0.67, 0 anéis` — ou seja, química difusa, sem compartimento.

**Confirmação pela literatura.** Três fontes independentes dizem que é
esperado: bicamada exige anisotropia orientacional (tilt/splay), partículas
patchy, ou surfactante com região hidrofóbica assimétrica. Cabaret
(arXiv:2311.10761) só fecha vesícula porque o surfactante é **cuidadosamente
anisotrópico**. Miller & Cacciuto (arXiv:0905.4236) mostram que a fase
(micela/worm/bicamada) é controlada pela razão entre regiões da partícula.

**Implicação.** A Fase 1 não pode alegar membrana. Para vesícula, é preciso
adicionar orientação `θ_i` + torque. Isso está especificado em
`docs/PESQUISA-EXTERNA.md` §0 como pré-requisito bloqueante da Fase 2.

**Regra:** não chamar aglomerado de membrana. Membrana = ciclo fechado com lumen.

---

## L10. Performance: o que já é conhecido e ainda não aplicamos

Medido: 241 passos/s headless com N=1500 (kernel puro). Referências externas:

- Spatial hashing próprio + numba (41yannik/Particle-Life): 127× sobre O(n²),
  1000 partículas de 22.7 ms → 0.18 ms. Bate `scipy.cKDTree` neste caso.
- Taichi vs Numba em CPU: empatados (1.54 s vs 1.62 s, N=5000). Taichi só ganha
  em GPU. Com RTX 3050 disponível, Taichi compensa a partir de N≥10k.

**Decisão:** não trocar nada agora. N=1500 cabe no orçamento. Medir de novo
antes de migrar.
