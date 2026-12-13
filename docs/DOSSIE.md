# PROJETO GÊNESE — Dossiê Científico v1

Estado: **Fase 1 concluída** (núcleo físico-químico + telemetria + HUD ao vivo).
Nenhuma forma de vida foi produzida. Este documento diz exatamente o que roda,
o que foi medido, e o que falta.

---

## 1. Pergunta científica

> Um universo 2D regido só por (a) forças de médio alcance não-recíprocas,
> (b) ligações covalentes reversíveis com valência máxima, (c) termostato com
> dissipação e (d) um campo de sinalização reação-difusão pode produzir
> **compartimentos fechados que trocam matéria com o meio** — isto é,
> protocélulas — sem nenhuma regra comportamental programada?

Hipótese nula (a que os dados atuais sustentam): **não**, com interações
isotrópicas. A literatura converge: membrana exige anisotropia orientacional.

---

## 2. Especificação do modelo

### 2.1 Espaço e população

Toro 2D de lado `L`. `N = 1500` partículas. `K = 6` espécies:

| k | espécie | população | papel |
|---|---|---|---|
| 0 | solvente | 870 | meio |
| 1 | lipídio | 300 | formador de membrana |
| 2 | catalisador | 60 | acelera ligação |
| 3 | monômero A | 90 | informação |
| 4 | monômero B | 90 | informação |
| 5 | sensor | 90 | sinaliza |

Estado por partícula: posição **x**ᵢ, velocidade **v**ᵢ, espécie `sᵢ`,
energia interna `eᵢ`, fase interna `φᵢ ∈ [−π, π]`.

### 2.2 Dinâmica de Langevin sobredopada

```
γ vᵢ = Fᵢ^par + Fᵢ^lig + √(2γT) ξᵢ(t)
ẋᵢ = vᵢ
```

`γ` = viscosidade, `T` = temperatura do banho, `ξ` ruído branco gaussiano.

### 2.3 Força de par (não-recíproca)

Para cada par `(i,j)` dentro de `r_cut`, com `A_ab` a matriz de interação
**assimétrica** (`A_ab ≠ A_ba`):

```
r̂ = minimum_image(x_j − x_i) / |…|
f_ij = A[sᵢ,sⱼ] · (1 − r/r_cut) · r̂        (médio alcance, atrativo se A>0)
f_ij += k_core · (r_core − r) · r̂           se r < r_core   (caroço duro)
```

Força resultante em `i`: `Fᵢ^par = Σ_j f_ij`. Como `A_ab ≠ A_ba`, `f_ij ≠ −f_ji`:
**ação-reação violada localmente**, o que injeta momento no sistema (matéria ativa).
O acoplamento a um banho energético é o que torna isso fisicamente lícito.

**Potência não-recíproca** (medida, não postulada):

```
P_NR = Σ_{i<j} | f_ij · (vᵢ − vⱼ) |
NE   = ∫ P_NR dt / ∫ γ|v|² dt          (razão fora-do-equilíbrio)
```

Módulo obrigatório: a soma assinada se cancela em média e dá valores negativos
impossíveis. Ver L4 em `docs/LICOES.md`.

### 2.4 Química: ligações reversíveis

Cada espécie tem valência máxima `V = [0, 2, 3, 2, 2, 2]`.
Uma ligação `i–j` existe se: ambos têm valência livre, `r < r_bind`, e o evento
estocástico passa com probabilidade proporcional a `exp(−E_act[sᵢ,sⱼ]/e_kin)`.

Enquanto ativa, a ligação aplica mola harmônica:
```
f_bond = −k_bond · (r − l0) · r̂
```
Quebra se `r > r_break` (tensão mecânica) ou por decaimento térmico estocástico.

**Formação consome energia interna; quebra devolve.** Sem isso não há
termodinâmica, só um grafo bonito.

### 2.5 Campo de sinalização (reação-difusão)

Grade `W×H×C` com 2 canais (sinal + nutriente):
```
∂G_c/∂t = D_c ∇²G_c − λ_c G_c + S_c(x) − R_c(x)
```
- emissão: sensores (espécie 5) emitem `emit_rate · (1+cos φᵢ)`;
- consumo: nutriente é consumido por todas as espécies ligadas;
- leitura: sensores ajustam a fase `φ̇ᵢ = κ · (G_sinal(xᵢ) − ⟨G⟩)`.

**Isto é o laço sensorial.** Medimos se ele fecha via informação mútua corrigida —
e a resposta é **não fecha** (MI corrigida = 0.0000 em todos os regimes).

---

## 3. Telemetria: as 5 métricas e o que cada uma realmente mede

| métrica | fórmula | mede | teto/piso |
|---|---|---|---|
| `H_norm` | `H_shannon / H_gás_ideal(N, grade)` | distância ao gás | 1.0 = gás |
| `LZ` | `LZ76(ocupação) / LZ76(controle mesma densidade)` | estrutura comprimível | <1 = estrutura |
| `cv` | `std/mean` da ocupação (24×24) | aglomeração | Poisson = 0.62 |
| `MI` | `MI(sinal, velocidade) − MI(embaralhado)` | acoplamento sensorial | 0 = nenhum |
| `NE` | `Σ\|f·Δv\|dt / Σγ\|v\|²dt` | atividade fora do equilíbrio | >1 = ativo |

**Fitness cosmológico:**
```
Φ = 0.18·s_struct + 0.18·s_lz + 0.28·s_poly + 0.24·s_mi + 0.12·s_act
s_struct = exp(−((cv − 2.5)/2.0)²)
s_lz     = exp(−((LZ − 0.80)/0.20)²)
s_poly   = min(1, média_comp/8) · min(1, fração_lig/0.08)
s_mi     = min(1, MI/0.01)
s_act    = min(1, NE/0.50)
```
Φ é **heurístico** e serve só para guiar busca. Não é publicável — ver §6.

---

## 4. Calibração contra regimes de controle (seed 11)

Cinco universos construídos para terem comportamento conhecido *a priori*:

```
regime             lig  maior  medC  kinds     MI      NE     Hn    cv    LZ    phi  diag
gas                  0      0  0.00      0  0.0015  0.000  0.999  0.62  0.997  0.180  CAOTICO
cristal              0      0  0.00      0  0.0000  0.000  0.855  3.51  0.658  0.248  MORTO
intermediario      458     38  5.21     17  0.0000  1.053  1.000  0.61  1.012  0.434  QUIMICA DIFUSA
quimica_forte      531     35  7.04     21  0.0018  1.046  0.997  0.61  1.010  0.544  QUIMICA DIFUSA
membrana           490     26  6.04     18  0.0030  1.543  0.998  0.67  1.010  0.541  QUIMICA DIFUSA
```

**A taxonomia acerta os 5.** O regime chamado "membrana" **falha** em produzir
membrana e o sistema o classifica honestamente como química difusa.

---

## 5. Resultado central da Fase 1

O que existe de fato: **polímeros** (até 38 unidades), **micelas/gotículas de
lipídio** (3 aglomerados visíveis no HUD), **turnover químico rápido**
(vida média de ligação ≈ 0.3), e **atividade fora do equilíbrio** (`NE` 1.0–1.5).

O que **não** existe: compartimento fechado, autopoiese (nada se produz de
dentro para fora), acoplamento sinal→movimento, replicação.

**Diagnóstico:** chegamos a "química difusa". O pulo para biologia exige dois
mecanismos ausentes por construção no modelo — anisotropia orientacional e
transmutação de espécies. Ambos estão especificados em `docs/PESQUISA-EXTERNA.md`.

Nota de rigor: a primeira versão da taxonomia chamava `maior=22` (1.5% da massa)
de "BORDA DO CAOS". Isso era autopromoção e foi corrigido — o rótulo de
emergência agora exige um termo de **integração** (MI corrigida > 0 ou
`maior/N ≥ 0.20`), não só tamanho. Ver L11 em `docs/LICOES.md`.

---

## 6. O que nossa métrica precisa se tornar

`Φ` foi inventado aqui; não é comparável com nada. As substituições válidas:

- **Assembly index** (Sharma et al., *Nature* 622, 321, 2023): nº mínimo de passos
  recursivos para construir o grafo molecular. Alto índice + alto copy number =
  seleção. Aplicável diretamente ao nosso grafo de ligações.
- **MODES** (Dolson et al., *Artificial Life* 25(1):50): quatro potenciais
  (change, novelty, complexity, ecological) com implementação de referência.
- **Evolutionary activity statistics** (Bedau & Packard) para detectar dinâmica
  evolutiva emergente.

Regra: nenhuma métrica entra no relatório sem controle nulo ao lado.

---

## 7. Como executar

```bash
cd "$(dirname "$0")"
source .venv/bin/activate

# headless, 5000 passos, relatório JSON
python3 genesis_v1.py --headless --steps 5000 --seed 7 --out relatorios/r.json

# HUD ao vivo para o portal (porta 8777)
python3 genesis_hud.py --port 8777 --seed 3 --hz 30 --steps-per-tick 2

# calibração dos 5 regimes de controle
python3 probe_calibra.py
```

Performance medida: **241 passos/s** headless (N=1500, 1 núcleo),
**58 passos/s** com HUD ao vivo a 30 Hz + telemetria.

---

## 8. Fase 2 — bloqueantes, em ordem

1. **Anisotropia do lipídio** (`θᵢ` + torque + potencial dependente de ângulo).
   Sem isso, "vesícula" é ficção. Pré-requisito: L9.
2. **Transmutação química** (`A+B→C` conservando matéria). Sem isso não há
   autopoiese, só estrutura.
3. **Gotas ativas por feedback campo↔atração** — atalho para compartimento usando
   a infraestrutura que já existe. Referência canônica: Zwicker et al.,
   *Nat. Phys.* 13, 408 (2017).
4. **Métricas publicáveis** (Assembly, MODES) no lugar de Φ.
5. **Curiosidade como sinal do Arquiteto** (arXiv:2505.15998) em vez de só Φ.
6. Só depois: Taichi/GPU para N ≥ 10k.
