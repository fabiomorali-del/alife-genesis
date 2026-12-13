## L12. MI com viés corrigido ainda não prova acoplamento — precisa de z-score

**Sintoma.** Depois da L3 (subtrair a média do nulo), o HUD passou a mostrar
`MI = 0.0014` e a taxonomia acendeu "BORDA DO CAOS". Parecia o primeiro
acoplamento sensorial do projeto.

**Teste.** 8 blocos de 1000 passos (seed 3), medindo `MI_obs`, média e desvio do
nulo com 30 embaralhamentos:
```
passo  1000  MI_obs=0.02098 nulo=0.01784±0.00371  z=+0.85
passo  2000  MI_obs=0.01412 nulo=0.01594±0.00339  z=-0.54
passo  3000  MI_obs=0.01522 nulo=0.01637±0.00383  z=-0.30
passo  4000  MI_obs=0.01740 nulo=0.01464±0.00340  z=+0.81
passo  5000  MI_obs=0.02524 nulo=0.01914±0.00491  z=+1.24
passo  6000  MI_obs=0.01569 nulo=0.02000±0.00373  z=-1.16
passo  7000  MI_obs=0.02296 nulo=0.02243±0.00454  z=+0.12
passo  8000  MI_obs=0.01053 nulo=0.01479±0.00376  z=-1.13
```
**Nenhum bloco passou de |z|=1.3.** O desvio do nulo é ~0.004 bits, então
`MI_corr = 0.0014` é ruído — flutuação de ±1σ. Não havia acoplamento nenhum.

**Correção.** `mutual_info_significance()` devolve também o z-score; a MI só é
reportada como diferente de zero se `z ≥ 3`. O relatório passou a carregar
`mutual_info_z` e `mutual_info_significant`, e o HUD mostra `(n.s.)` quando
não significativo.

**Regra:** subtrair a média do nulo corrige o viés, **não** estabelece
significância. Toda métrica de informação precisa de z-score contra o nulo, e o
limiar tem de ser declarado. Um valor pequeno e não significativo é zero — não
é "acoplamento fraco".

---

## L13. Heurística nova: Índice de Autopoiese Temporal (IAT)

**O problema que ela resolve.** Todas as métricas do projeto medem *estado* —
quantas ligações existem agora, qual o maior componente agora, a entropia
agora. Nenhuma mede o que define um sistema vivo: **persistir como processo
apesar do turnover**. Um cristal tem estrutura e não é vivo; uma chama tem
turnover e não é vivo. Vida é a combinação.

**Definição proposta (invenção, não literatura):**
```
P  = |M(t) ∩ M(t-Δ)| / |M(t)|        persistência das ligações
R  = 1 - P                            renovação
PM = |S(t) ∩ S(t-Δ)| / |S(t)|         persistência da "anatomia"
                                      (partículas em componentes >= 4)

IAT = 4·PM·(1-PM) · R
```
`4·PM(1-PM)` é máximo em PM=0.5 — nem congelado nem dissolvido. O fator `R`
exige renovação: sem turnover não é processo, é cristal.

**Validação (seed 5, 3000 passos, 59 amostras a cada 50):**
```
regime    lig med    R      IAT médio   IAT máx
gas          0.0   0.000    0.0000     0.0000
gel        655.1   0.003    0.0006     0.0199
química    487.6   0.612    0.3918     0.7799
```
O gel tem **655 ligações** e ainda assim IAT≈0: está congelado, não vivo.
A química tem IAT 0.39 com turnover de 61% a cada 50 passos. **Discrimina os três.**

### Dois erros de validação que quase esconderam isso

**Erro 1 — validação por vacuidade.** A primeira versão testava "cristal" com
`form_prob=0.0`, então tanto gás como cristal davam IAT=0 por *ausência de
ligações*. Isso não testa a heurística: só confirma que 0 ligações dá 0. O
regime que discrimina é o **gel** — muitas ligações, nenhuma quebrando.

**Erro 2 — gel fisicamente impossível.** A segunda tentativa usou
`T_bath=0.002 + form_prob=1.0` e deu **0 ligações**. Causa: `_bond_formation`
exige `0.5·|Δv|² ≥ Eact`, e a T=0.002 as velocidades térmicas são ~0.045,
logo `0.5·v² ≈ 1e-3 << Eact = 0.020`. **Frio impede a formação**, não cria gel.
Só com `Eact=0` (ligação sem barreira) e `rbreak=0.20` apareceu o gel real.

**Regra:** ao validar uma métrica nova, o regime de controle precisa ter o
fenômeno *presente* e o valor da métrica *baixo*. "Nada acontece → métrica 0"
é vacuidade, não validação. E todo regime de controle tem de ser fisicamente
alcançável — checar primeiro se o motor consegue produzir aquilo.

**Código:** `probe_autopoiese.py`. Previsão falsificável: se IAT for alto mas o
maior componente for 0 ou todos, a heurística está errada.

---

## L14. Quimiotaxia: acoplamento real, mas tautológico — e destrói agregação

**O teste.** Implementei `v ~ chi·∇G` (termo que os dois conselheiros da
comissão colocaram em 1º lugar por impacto/custo). Varredura de `chi` com MI
entre sinal e velocidade, e uma heurística nova de **lag temporal** para
distinguir acoplamento contemporâneo de causal.

**Resultado (seed 3, 1500 passos, nulo de deslocamento circular):**
```
  chi   exc(0)   tau*  z(t*)   exc(t*)    IAC   lig  maior
  0.0  -0.00025    0    -1.0  -0.00025  +0.000   496     55
  0.5  -0.00069    0    -2.9  -0.00069  +0.000   490     50
  2.0  +0.00568    0   +12.6  +0.00568  +0.000   486     28
  8.0  +0.00689    0   +11.3  +0.00689  +0.000   421     19
 30.0  +0.00143    0    +4.1  +0.00143  +0.000   389     20
100.0  +0.00208    0    +4.4  +0.00208  +0.000   345     15
```
Baseline `chi=0`: z=−1.02, excesso −0.00025 → o nulo está correto.
`chi=2.0`: **+0.0057 bits acima do nulo**, z=+12.6. O acoplamento existe.
**Mas `tau* = 0` em todos os casos: zero estrutura de lag. Sem causalidade
direcional.**

**Por que isso é tautológico.** A força *é literalmente* `chi·∇G`. Logo a
velocidade depende de `G` no mesmo instante **por construção**. A MI
contemporânea mede o termo que eu mesmo escrevi, não uma propriedade emergente.
Isso não é proto-cognição — é a definição do termo se refletindo na métrica.

**Efeito colateral não previsto, e mais interessante:** `chi` **destrói**
agregação. O maior componente cai de 55 (chi=0) para 19 (chi=8) e 15 (chi=100).
Quimiotaxia forte dispersa os polímeros — puxa partículas para longe das
regiões onde se agregaram.

### Três erros de método que a heurística de lag expôs

**Erro 1 — razão de ruído.** Primeira versão: `IAC = MI(τ*)/MI(0) − 1`. Com
`chi=0` (sem quimiotaxia!), MI(0)=0.00063 e MI(12)=0.00129 — ambos ruído — e a
razão dava `IAC=+1.059`, uma falsa detecção de causalidade.

**Erro 2 — z-score superpotente.** Com 45 amostras × 1500 partículas = 67.500
pontos, o desvio do nulo embaralhado é minúsculo e diferenças de 6e-4 bits
passam de z=8. Significância estatística ≠ acoplamento relevante. Corrigido
exigindo **excesso absoluto ≥ 0.002 bits** além do z ≥ 3.

**Erro 3 — confundidor de autocorrelação.** A velocidade relaxa com γ=0.6
(memória ~1.7 passos) e o campo varia devagar, então `|v(t)|` correlaciona com
`G(t−τ)` para **todo** τ sem causalidade nenhuma. O nulo de embaralhamento não
captura isso porque destrói o espectro inteiro. Solução: nulo de **deslocamento
circular** da série temporal de `G` — preserva a autocorrelação, destrói só o
alinhamento. É o teste de surrogates padrão em causalidade de Granger.

**Regra:** ao testar se um sinal *dirige* um movimento, o nulo tem de preservar
a autocorrelação das duas séries. Embaralhar destrói demais e aprova tudo:
foi assim que `chi=0` chegou a z=+7.93 no lag 12.

**Veredito:** o laço está fechado **mecanicamente** (a força existe e o
acoplamento aparece na métrica), mas não há evidência de acoplamento
*informativo* além do termo que eu escrevi. Para testar agência de verdade
seria preciso um canal indireto — p.ex. sinal modulando afinidade química
(efeito de segunda ordem via forças), não a velocidade diretamente.

**Código:** `probe_quimiotaxia.py`.

---

## L15. Z-score não é suficiente: falta excesso absoluto e controle de confundidor

O HUD rodando o código **antigo** reportou `MI 0.054325 z=15.784 sig=True` e
promoveu o universo a "BORDA DO CAOS (emergência detectada)". Era falso. Duas
falhas independentes no portão de significância:

**Falha 1 — significância sem tamanho de efeito.** Com 1500 partículas e 64
caixas, o desvio do nulo é minúsculo; +0.004 bits passa de z=15 e não significa
nada. Corrigido: acoplamento exige `z ≥ 3` **E** `MI ≥ 0.010 bits`.

Medido após o gate (`probe_calibra`, 5 regimes): `MI = 0.0000` em todos, e o
fitness caiu de 0.544→0.500 (química forte) e 0.541→0.469 (membrana) porque a
MI espúria deixou de inflar `s_mi`. A calibração continuou **5/5 correta**.

**Falha 2 — confundidor de densidade.** O sinal é emitido pelos **sensores**, e
sensores se aglomeram onde há mais partículas. Densidade alta produz sinal alto
e velocidade baixa ao mesmo tempo, sem que o sinal dirija nada. Corrigido com
`mutual_info_conditional(sinal, velocidade | densidade)`: estratifica por
densidade local (contagem em vizinhança (2r+1)² via soma cumulativa) e agrega
ponderado. `local_density` validada contra força bruta com condição periódica:
max|erro| = **0**.

**Terceira armadilha, dentro do próprio condicional:** a MI condicional tem
viés **próprio** e maior que o da MI bruta com o mesmo número de bins. Com
`chi=0` (sem quimiotaxia) ela dava **0.01645 bits crus** — puro viés. O nulo tem
de ser calculado **dentro de cada estrato**. Após isso, `chi=0` dá exatamente
0.00000, que é o teste de honestidade do estimador.

**Resultado com os dois controles (seed 3, 1200 passos):**
```
  chi  MI_bruta   MI_cond   z     sig   maior
  0.0   0.00000   0.00000   -0.3  False    28
  2.0   0.00636   0.00452   +2.0  False    24
  8.0   0.00328   0.01219   +1.4  False    23
 30.0   0.03169   0.02627  +10.1  True     14
100.0   0.00594   0.00225   +2.5  False    11
```
A densidade **não** explica o acoplamento: em `chi=30` ele sobrevive ao
condicionamento com 0.026 bits. Mas continua tautológico (L14) e o único `chi`
que passa o gate é justamente o que mais **destrói** agregação (maior 28→14).

**Regra:** todo estimador novo precisa do seu próprio nulo. Um nulo emprestado
de outro estimador com outro número de bins é viés disfarçado de medida.

**Código:** `genesis_v1.py` — `mutual_info_conditional`, `local_density`.
