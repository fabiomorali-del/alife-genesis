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

---

## L16. Caos impõe teto a qualquer teste de perturbação: λ ≈ 0.10/passo

Antes de rodar qualquer ablação, medi o horizonte de predizibilidade. Duas
tentativas anteriores de "ablação do indivíduo" (forçar a trajetória de uma
partícula e ver se o coletivo sente) falharam do mesmo jeito: dano saturado em
~0.2–0.46 numa caixa de L=1.0, **tanto forcando uma partícula conectada quanto
uma isolada** (razões 1.12 e 0.62–1.04, com n=2–3 partículas — ruído).

### O valor corrigido (a primeira medição estava errada)

A primeira passagem deu λ = 0.059/passo, mas a janela de ajuste era `eps < d <
0.05·L` — larga demais, misturando a fase exponencial com a pré-saturação. Medido
de novo com janelas comparáveis, na **mesma execução**:

```
metrica de divergencia   janela <0.02L   janela <0.25L
mean_norm                   +0.1028         +0.0345
rms                         +0.1115         +0.0346
max                         +0.2075         +0.0426
```

**λ = 0.10–0.11/passo** na fase exponencial limpa (até 2% da caixa). `mean_norm`
e `rms` concordam (0.1028 vs 0.1115), o que mostra que a divergência é
homogênea entre partículas e não dominada por poucos pontos extremos (`max` dá
0.2075, ~2× maior, como se espera de uma cauda). Tempo de Lyapunov **1/λ ≈ 10
passos**. Horizonte de predizibilidade até 2% da caixa: **~50–60 passos**.

**Consequência de método:** qualquer teste de perturbação/ablação deve durar
**≤ ~60 passos** e medir o dano **antes** da saturação. As tentativas anteriores
rodaram 300 e 400 passos — 5–8× além do horizonte. Depois da saturação,
`<|dx|> → L/2` para *qualquer* causa e a métrica perde todo o poder
discriminativo.

**Regra sobre janelas de ajuste:** o expoente de Lyapunov depende da janela, e
reportá-lo sem dizer a janela é reportar um número sem significado. Sempre fitar
em `d << L`, documentar os limites, e checar duas métricas de divergência
(mean e rms) — se divergirem, a amostra é heterogênea e o expoente único é
ficção.

**Segunda lição, mais sutil:** forçar a posição de uma partícula **a cada passo**
não é perturbação — é injeção contínua de energia. Mesmo com 40 passos e
δ=0.005, o controle (não-ligadas) já saía em 0.28. A perturbação válida é
**one-shot**: deslocar uma vez e observar a taxa de crescimento.

**Código:** `probe_lyapunov.py`, `probe_ablacao.py`, `probe_ablacao2.py`,
`probe_ablacao3.py`.

---

## L17. ICA: uma heurística que NÃO sobreviveu — e a lição de validá-la direito

> **CORREÇÃO (registrada depois).** A versão original desta lição afirmava que o
> ICA "sobreviveu ao controle" com razão 18× e era "a primeira métrica que
> distingue corpo de não-corpo". **Isso estava errado.** Ver L21: medidas
> repetidas no mesmo regime oscilam de −0.0033 a +0.0032, e o sinal que eu
> reportei (+0.00054) é menor que essa própria variância. O erro foi comparar
> **um valor de cada** condição, sem repetição. O texto abaixo fica como registro
> do raciocínio; a conclusão válida é a da L21.

### O que eu propus

`ICA(τ) = I(estrutura(t) ; |v(t+τ)|) − I(|v(t)| ; estrutura(t+τ))`

Lê-se: o tamanho do componente em que a partícula está prediz a velocidade
futura dela melhor do que a velocidade prediz o tamanho futuro? Se sim, o
coletivo governa o indivíduo — seta causal apontando **para cima**.

### Primeira medição (seed 3, 700 passos, um valor por regime)

```
  lag   asc       desc      ICA
    1   0.01261   0.01247   +0.00015
    2   0.01265   0.01240   +0.00025
    5   0.01280   0.01238   +0.00042
   10   0.01293   0.01247   +0.00047
   20   0.01324   0.01270   +0.00054
```

Controles que rodei:
- gás puro (sem química): ICA = 0.00000 — **vácuo**, sem variância de `csz`
  para correlacionar (armadilha da L13/L18).
- ligações efêmeras (`form_prob=1`, `Ebond=0`, `rbreak=0.07`): ICA = +0.00003,
  plano.

Comparei `+0.00054` com `+0.00003` e escrevi "18×". **Uma medição de cada.**

### O que estava faltando

Repetição. A L21 mostra que dentro do MESMO regime o ICA oscila
`−0.0033 … +0.0032` conforme o instante escolhido, e que regimes diferentes
(os mesmos 20 pontos de configuração) chegam a dar **sinais opostos**. A
quantidade de informação disponível está no nível do ruído.

**Lição de método, essa sim válida:** antes de comparar duas condições, medir a
**variância dentro de cada condição**, com repetições independentes. Se o efeito
é menor que o desvio dentro da condição, não há efeito. Foi exatamente o erro
que cometi aqui depois de ter alertado contra ele nas L12/L15.

**Código:** `probe_heuristicas.py` (proposta), `probe_ica_regimes.py` e
`probe_ica_stability.py` (refutação).

### H3 — Lei de força coletiva

`H(força) − H(força | classe de tamanho do componente)`, com a força quantizada
em quartis. Pergunta: saber em que tipo de corpo a partícula está muda a
distribuição da força sobre ela?

```
H(forca)                  = 2.00000 bits
H(forca | comp)           = 1.96749 bits
reducao de incerteza      = +0.03251 bits
```

`H(força)` saturou em exatamente 2.000 = log2(4) porque a quantização em quartis
força bins uniformes — **a entropia está no teto por construção, não por
medida**. O número +0.0325 é, portanto, o máximo que essa quantização permite
detectar, e não uma estimativa livre. Achado indicativo, **não confirmado**:
precisa de bins adaptativos ou estimador contínuo antes de virar resultado.

**Código:** `probe_heuristicas.py`.

---

## L19. A lei de força tem componente coletiva — mas só 15% do que a lei de par explica

H3 refeito com bins de **largura fixa em log10|F|** (a v1 usava quartis e travava
`H` no teto por construção — ver L18). Amostras: 599.989 partículas-passo.

```
H(F) global        = 2.54464 bits   (teto com 8 bins = 3.00000; 84,8% do teto)
H(F | corpo)       = 2.51499 bits   → redução +0.02966 bits (1,2%)
H(F | r)           = 2.34418 bits   → redução +0.20046 bits (7,9%)
corpo explica 14,8% do que r explica
```

E a mediana de |F| cresce **monotonicamente** com o tamanho do corpo:

```
classe              n        mediana|F|   IQR        mediana r
isolada(1)      372949       1.036      1.172       0.01335
par/quatro       65956       1.228      1.188       0.01332
medio(5-11)      89081       1.317      1.217       0.01259
grande(>=12)     72003       1.459      1.349       0.01142
```

Razão maior/menor corpo = **1.41×**; se a física fosse só de par `F(r)`, seria
1.0×.

**Mas o controle é decisivo e limita a conclusão:** `r` médio também cai com o
tamanho do corpo (0.01335 → 0.01142), então parte da força maior é apenas
proximidade. O condicionamento mostra o tamanho do efeito residual: **14,8% do
poder explicativo de `r`**. Existe lei coletiva, e ela é pequena.

**Regra:** ordenar uma grandeza por um atributo não prova que o atributo a causa;
a grandeza pode estar correlacionada com um terceiro fator (aqui, `r`). Sempre
condicionar no fator concorrente e reportar a fração explicada.

**Código:** `probe_forca_v2.py`.

---

## L20. O caos é a mesma coisa para todos: perturbar um membro não acelera nada

Ablação one-shot feita corretamente (perturbação ε=1e-6 **uma vez**, 60 passos,
dentro do horizonte de ~93 medido na L16, 10 repetições por regime):

```
             lambda      desvio     divergência final
corpo        +0.1115    +-0.0012   vizinhos 3.25e-02 / resto 4.03e-02
isolada      +0.1115    +-0.0009   (sem vizinhos)
razão = 1.00
```

**λ é idêntico** entre perturbar uma partícula dentro de um corpo (componente ≥ 4)
e uma partícula isolada. Diferença na 4ª decimal, dentro do desvio padrão. E dentro
do caso "corpo", a divergência final nos vizinhos de grafo (3.25e-02) é **menor**
que no resto do sistema (4.03e-02) — o corpo não conduz preferencialmente.

**Interpretação:** nestas condições, o caos amplifica qualquer perturbação na
mesma taxa, independente da topologia. A rede de ligações não é um canal de
transmissão de informação distinguível do banho térmico. Isso é coerente com a
L19: se a lei coletiva responde por só 15% do que a lei de par explica, não há
força suficiente para alterar a taxa de separação.

**Nota:** este teste NÃO descarta emergência. Descarta que ela apareça como
**amplificação de perturbação**. Se a organização importasse, teria de se
manifestar em outra assinatura — persistência de padrão, não sensibilidade a
perturbação.

**Código:** `probe_ablacao3.py`.

---

## L18. Controle por vácuo é o erro que mais repeti

Três vezes nesta rodada declarei um controle "limpo" que não testava nada:

1. **L13:** gás e cristal com `form_prob=0` davam IAT=0 por *ausência de
   ligações*, não por congelamento.
2. **L17/H1:** gás puro dá ICA=0.00000 porque sem ligações `csz` é constante 1 —
   não há variância, então a MI é zero por tautologia, não por ausência de
   causa ascendente.
3. **L17/H3:** `H(força)` = 2.00000 bits é exatamente `log2(4)`: a quantização em
   quartis impõe bins uniformes e trava a entropia no teto.

**Regra:** antes de aceitar que um controle "deu zero", verificar que o
**mecanismo medido estava ativo** nele. Um controle cujo numerador e denominador
são ambos degenerados não separa nada. O controle válido para o ICA foi o de
**ligações efêmeras**: liga e quebra sempre, então `csz` varia (mecanismo ativo)
mas nenhum corpo persiste (fenômeno ausente).

---

## L21. O ICA é ruído: a lição de medir a variância DENTRO da condição

Fecha a L17. Ela termina com "0/4 pares separam efeito de ruído".

### O sintoma que denunciou o erro

Duas execuções do **mesmo regime**, mesma semente:
- `probe_ica_regimes.py`: `quimica_forte = +0.002357`, `intermediario = −0.000825`
- varredura manual: `quimica_forte` **negativo em 20/20 pontos**,
  `intermediario` **positivo em 15/15**

Sinais invertidos entre execuções não é sensibilidade — é ausência de medida.

### A medida decisiva

`probe_ica_stability.py --burn 800 --window 64 --reps 40 --lag 16` —
40 janelas consecutivas de ICA por regime, mesma configuração e semente:

```
        regime       media     desvio         min         max  trocas
           gas   +0.000000   0.000000   +0.000000   +0.000000     0/39
 intermediario   +0.000481   0.001227   -0.002006   +0.004220    20/39
 quimica_forte   +0.000371   0.001154   -0.003258   +0.003168    21/39
      membrana   +0.000362   0.001387   -0.002922   +0.003977    22/39
```

**O sinal troca em ~metade das janelas** (20, 21, 22 de 39). Não há valor a
reportar: o "resultado" é uma moeda.

```
                               par      efeito     3*ruido       veredito
    quimica_forte vs intermediario    0.000110    0.003680          ruido
              quimica_forte vs gas    0.000371    0.003463          ruido
              intermediario vs gas    0.000481    0.003680          ruido
         membrana vs quimica_forte    0.000009    0.004162          ruido
```

Amplitude dentro do regime = **13× a 19× o valor médio**. A dispersão temporal
é uma ordem de grandeza maior que o efeito que eu queria medir.

### Por que falhou (mecanismo, não desculpa)

`ICA` subtrai duas MI estimadas sobre ~1500 partículas quantizadas em 3×3
células. Cada MI tem erro de amostragem da ordem de `(K−1)²/(2N ln2)` ≈ 0.001
bits — **maior que o próprio sinal**, que era 0.0005. Não é um problema de
janela curta nem de lag mal escolhido: varri 4 janelas × 5 lags e o padrão de
ruído se manteve. A grandeza não está no orçamento de informação disponível.

### Erros de método (encadeados, os três meus)

1. **Comparei um valor de cada condição.** Sem repetição, `+0.00054` vs
   `+0.00003` parece 18×. Com repetição, ambos são indistinguíveis de zero.
2. **Não medi a variância dentro da condição** antes de comparar condições. É o
   teste mais barato que existe e eu o pulei — depois de ter escrito as L12 e
   L15 justamente sobre isso.
3. **Tomei um controle plano como prova de especificidade.** O controle era
   plano porque *tudo* era plano. Um controle sem efeito não valida um efeito
   inexistente; valida apenas que o experimento não produz efeito nenhum.

### A regra que fica

> **Antes de comparar duas condições, medir a dispersão de cada uma.**
> Se `|média(A) − média(B)| < 3·max(sd_A, sd_B)`, não há efeito — ponto.
> Barato, cego ao resultado e o único que separa sinal de moeda.

Segunda regra, sobre o que serve de fitness:

> **Uma métrica só pode virar fitness depois de separar regimes com
> repetição.** Otimizar ruído não faz o universo evoluir; faz o otimizador
> perseguir a semente.

Fica portanto em aberto a proposta original — trocar a MI pelo ICA no `phi` —
**cancelada por falta de base**. O `phi` continua com as métricas da L15.

**Código:** `probe_ica_stability.py`; dados em `relatorios/ica_stability.json`.

---

## L22. Fechamento de anel: topologia é invariante exato, mas eu errei quem causa os ciclos

### O diagnóstico que abriu o caminho (esta parte está certa)

Todas as métricas anteriores mediam **grandeza** (maior componente, mediana de
tamanho, MI). Uma membrana não é uma cadeia grande: é um **laço fechado**. Cadeia
e anel têm o mesmo tamanho e topologia diferente.

Invariante exato, sem estimador e sem ruído de amostragem:

```
b1 = E − V + C     (primeiro número de Betti = laços independentes)
b1 = 0 → floresta (cadeias, estrelas)
```

Medido nos 3 regimes de química originais (`probe_topologia.py`):

```
      regime     E    V    C   b1   b1/E   maior_b1   componentes >=3 laços
intermediario  498  571   98   25  0.050        1              0
quimica_forte  528  579   92   41  0.078        2              0
    membrana   590  606   53   37  0.063        4              1
```

**`b1/E` alto é uma armadilha de leitura.** 41 laços em 92 componentes parece
muita coisa, mas o maior componente tem só 2 laços: são **triângulos acidentais**,
um por componente pequena. Nenhuma malha.

### Refutação 1: sítio oposto a 180° não fecha anel

Sítio livre em `θ+π` → `max_laco` caiu de 2 para **1**. 180° é **cadeia reta**;
reta nunca fecha. Polígono de `n` lados precisa de `β = π − 2π/n`.

### Refutação 2 (L18 aplicada): o torque estava inativo por 3 razões

Medindo o mecanismo (`alinh = <|cos(θᵢ, direção da ligação)|>`, `2/π = 0.637`
para ângulo aleatório):

```
 k_torque  alinh
        0  0.646   ← aleatório
        8  0.638   ← ainda aleatório
    20000  0.619   ← ainda aleatório, 2500× o valor original
```

Três causas, todas minhas:
1. **Constante de tempo**: `1/γ_rot = 100 passos`, vida da ligação = **32
   passos**. `θ` nunca chegava ao alvo. Varrendo `k × γ_rot`: `k=20000, γ=200`
   → `alinh=0.981`.
2. **Âncora degenerada**: eu somava os vetores de ligação de cada partícula, e
   **numa cadeia os vizinhos ficam em lados opostos — a soma é exatamente zero**.
3. **Âncora instável**: recomputar `θ` do grafo a cada passo falha porque os
   índices de ligação mudam na compactação. A correção é gravar `θ` **no momento
   em que a ligação se forma**.

### Refutação 3: cone estreito mata a química antes de criar ordem

```
 cone   ângulo   ligações   max_laco
 0.50      60°       527        5
 0.85      32°       445        1
 0.97      14°        57        0    ← ligação morre
```

A anisotropia é um **imposto sobre a taxa de ligação**: exige os **dois**
parceiros alinhados, então a taxa é o produto das duas frações.

### O erro central desta lição: o controle me contradisse

Rodei v3 com `Ebond=3.0, rbreak=0.090` — e o **controle isotrópico**
produziu componentes **maiores e mais cicladas** que o modo direcional:

```
   metrica   isotropico   direcional   razao
         E       612.25       528.75    0.86
     maior       126.75        65.50    0.52
  max_laco         5.50         3.00    0.55
     n_ge3         3.00         1.00    0.33
```

Eu tinha atribuído os ciclos à valência direcional. **Não são dela.** Foram
produzidos por `Ebond=3.0 / rbreak=0.090`, que eu havia ligado nos *dois* braços
sem perceber — e a anisotropia, longe de ajudar, **custa** 48% do tamanho do
corpo. Ver L23 para a análise correta.

**Lição de método:** eu mudei **duas** variáveis ao mesmo tempo (direcionalidade
e força de ligação) e li o efeito como se fosse de uma. O controle isotrópico
salvou o resultado. Sem ele, teria publicado uma conclusão invertida.

**Código:** `probe_topologia.py`, `probe_malha.py`, `probe_anel.py`,
`probe_direcional.py`; dados em `relatorios/topologia.json`, `malha.json`,
`anel.json`, `direcional_v3.json`.

---

## L23. O que fecha anel é TEMPO DE VIDA da ligação — não direção de valência

Resolve o bloqueio nº 1 do projeto com uma variável só.

### O experimento correto (uma variável por vez)

Física **puramente isotrópica** (`dir_valence=0`), varrendo apenas força e
duração da ligação. `probe_fechamento.py`, 1500 passos, 3 sementes:

```
 Ebond  rbreak    vida  passos     E  maior  max_laco  n>=3
  0.40   0.038   0.055      11   194     8.7      1.00  0.00
  0.90   0.045   0.097      19   460    24.3      1.00  0.00
  1.80   0.060   0.319      64   562    62.7      2.00  0.00
  3.00   0.075   0.868     174   600    97.3      3.33  2.33
  3.00   0.090   1.785     357   611   126.0      6.00  2.67
  6.00   0.090   1.785     357   611   126.0      6.00  2.67
```

```
  Spearman(vida, componentes >=3 laços) = +1.000
  Spearman(vida, max_laco)              = +1.000
```

Monotônico em toda a faixa. **Fechamento de anel é limitado por tempo, não por
falta de direção na valência.**

### O detalhe que prova qual mecanismo age

`Ebond=6.0` dá **exatamente** o mesmo resultado que `Ebond=3.0` (357 passos,
126 nós, 6 laços). Não é coincidência: com `rbreak=0.090`, quem quebra a ligação
é a **tensão mecânica**, não a flutuação térmica. A partir daí, aprofundar o poço
não muda nada — a variável saturada é `rbreak`.

Isso é o teste de mecanismo da L18 aplicado ao contrário: não basta a variável
estar ligada, é preciso saber **qual processo está no controle**. Aqui: quebra
mecânica controla, quebra térmica não.

### Comparação honesta com a valência direcional

Mesma força de ligação (`Ebond=3.0`, `rbreak=0.090`), 4 sementes:

```
   metrica   isotropico   direcional   razao
         E       612.25       528.75    0.86
     maior       126.75        65.50    0.52
  max_laco         5.50         3.00    0.55
     n_ge3         3.00         1.00    0.33
```

A anisotropia **custa 48% do tamanho do corpo** e reduz ciclos em 2/3. Ela
continua no motor (`dir_valence`, `bond_angle`, `cos_cone`, `chir`) como
instrumento disponível, mas está desligada por padrão e **não é** o caminho para
membrana.

### O que isso muda no diagnóstico de "não há membrana"

O bloqueio nunca foi geométrico. Era **cinético**: a ligação vivia 11 passos
(2% do tempo necessário) e nenhum corpo sobrevivia o bastante para as pontas se
encontrarem. A observação anterior de que "as pontas estão ao alcance"
(1 par a 0.0183 dentro de `rbind=0.045`) estava certa — faltava era o corpo
existir tempo suficiente para tentar o encontro.

### O que ainda falta para membrana

Temos ciclos (6 laços, componente de 126 nós), mas não **compartimento**. E a
L24 mostra que os ciclos são **frestas**, não cercas: 38 ciclos, o maior com
0,37% da área da caixa e **zero partículas** dentro. `b1` conta laços; não mede
área cercada nem separação. Ver L24.

**Código:** `probe_fechamento.py`; dados em `relatorios/fechamento.json`.

---

## L24. `b1` conta frestas, não cercas: topologia de grafo não é topologia de espaço

Corrige o otimismo da L23. Ter 6 laços numa componente de 126 nós **não**
significa ter um compartimento.

### A medida que separa as duas coisas

`probe_compartimento.py` reconstrói cada ciclo fundamental como **polígono
geográfico** (caminho mais curto entre as pontas da aresta não-árvore, posições
reais das partículas) e mede:

1. **Área cercada** pela fórmula do cadarco.
2. **Composição química** dentro vs fora do polígono (TVD).

Resultado com o melhor regime da L23 (`Ebond=3.0`, `rbreak=0.090`, 611 ligações):

```
  #   nos       area   %caixa   area/(n*l0^2)
  0     6    0.00369     0.37           0.684
  1    17    0.00253     0.25           0.166
  2     7    0.00126     0.13           0.200
  3     4    0.00123     0.12           0.341
```

```
  ciclos fundamentais (b1)                  = 38
  maior ciclo                               = 6 nós, 0.37% da caixa
  ciclos com área >= 5% da caixa            = 0 de 38
  partículas dentro do maior ciclo          = 0
```

**Zero de 38 ciclos cerca área útil. O maior envolve nenhuma partícula.**

### Por que a L23 pareceu boa e não era

`b1 = E − V + C` é uma propriedade **do grafo**, e um grafo pode ter muitos
ciclos que, desenhados no plano, são frestas minúsculas. Com 611 ligações em
~1500 partículas, os ciclos são triângulos e quadrados de 3–6 nós — cada um
cerca `0.001–0.004` de área numa caixa de área 1.

A coluna `area/(n·l0²)` mostra o diagnóstico: valores **0.17–0.68** significam
que a área cercada é da mesma ordem do que os próprios segmentos ocupam. Um
ciclo assim não tem interior — é um triângulo de moléculas encostadas.

### O critério que passa a valer

> **Compartimento exige (a) área cercada e (b) composição diferente dentro e
> fora.** Nenhuma das duas é medida por `b1`. Uma malha de 60 nós cercando 20%
> da caixa com interior enriquecido é membrana; 38 frestas de 4 nós não são.

E o controle que evita repetir o erro: **contar quantas partículas ficam dentro
do polígono**. Se o interior é vazio, não há nem o que medir.

### O que muda no plano

A cadeia de raciocínio "ligação mais longa → mais laços → compartimento" está
quebrada no último passo. Ligação longa dá **corpos maiores** (126 nós, medido na
L23) e mais ciclos, mas os ciclos são pequenos e locais. Para cercar área é
preciso **malha**: muitas ligações por partícula, espaçamento `l0` pequeno,
valência local alta — não apenas persistência.

**Código:** `probe_compartimento.py`; dados em
`relatorios/compartimento.json`.

---

## L25. Área cercada tem teto de ~0,7% da caixa: densidade multiplica ciclos, não cercas

A L24 dizia "para cercar área é preciso malha". Testei subindo densidade de
ligação (valência, `l0`, `rbind`). A hipótese falhou de forma informativa.

```
 V_lip     l0  rbind   lig   maior  ciclos  area_max  %caixa
     2  0.030  0.045   663     190      74   0.00729    0.73
     3  0.030  0.045   808     356     218   0.00622    0.62
     3  0.022  0.045   798     126     218   0.00373    0.37
     4  0.022  0.055   966     283     366   0.00656    0.66
     4  0.018  0.055   954     165     364   0.00611    0.61
     5  0.018  0.065  1120     216     535   0.00483    0.48
```

Leitura direta:

- Ligações: **663 → 1120** (+69%)
- Ciclos: **74 → 535** (7,2×)
- Maior componente: 190 → 216 → 356 (não monotônico)
- **Área máxima: 0,37% – 0,73%, sem tendência.** O melhor caso é o *menos*
  denso (`V=2`), e reduzir `l0` (malha mais fina) **piora** a área (0.62 → 0.37).

**Sete vezes mais ciclos não produz um único por cento a mais de área cercada.**

### Por que: a malha é um novelo, não uma folha

Um ciclo só cerca área se for **grande e pouco curvo**. Aqui, mais ligações
produzem mais ciclos **pequenos e locais** — triângulos de 3–6 nós que se
empilham num glóbulo. A área cercada por um ciclo de `n` nós com aresta `l0` é da
ordem de `n·l0²/4π`; para cercar 20% de uma caixa de lado 1 com `l0=0.03` seriam
necessários ~280 nós num único anel — e o corpo tem 216 nós no total, compactado
(Rg medido antes: 0.062 para 92 nós = novelo de Gauss).

O impedimento é geométrico e anterior à química: **um polímero em 2D com
atratores de curto alcance colapsa** (novelo de Gauss, raio ~N^0.5·l0) em vez de
estender uma folha (raio ~N^0.75, que exigiria rigidez de persistência longa).

### O que isso descarta definitivamente

- ~~Valência direcional~~ (L22: custa 48% do corpo, não cria ciclos)
- ~~Ligação mais longa~~ (L23: cria corpos grandes e ciclos, mas frestas)
- ~~Mais densidade de ligação~~ (L25: multiplica ciclos, área saturada em 0.7%)
- ~~Mais valência / l0 menor~~ (L25: piora a área)

### O que sobra como caminho (não testado)

Cercar área exige **rigidez de persistência**: o corpo tem de ser longo e fino,
não compacto. Ingredientes candidatos:

1. **Repulsão de médio alcance entre espécies do corpo** — força o corpo a se
   estender em vez de colapsar (`A` com sinal negativo entre lipídios, hoje
   atrativo).
2. **Ângulo de ligação rígido** (`bond_angle` já existe) com **persistência longa**
   (`gamma_rot` baixo) — o oposto da combinação que testei na L22.
3. **`kcore` menor ou negativo** para o corpúsculo, aliviando o empacotamento.

A predição falsificável que fica registrada: **se o corpo estender (Rg/contorno
subir de 0.02 para ≥0.15), a área cercada deve subir com ele.** Se estender e a
área não subir, o problema é outro (compatibilidade de sítio, não geometria).

**Código:** varredura inline; dados em `relatorios/compartimento.json` (caso base).

---

## L26. O anel existe mas está AMASSADO: eficiência de 0.004 explica todas as negativas

Fecha a sequência L23→L25 com o mecanismo exato.

### A medida que resolve

Um anel de `n` nós com aresta `l0` cercaria, se fosse **regular**:

```
A_regular = n·l0² / (4·tan(π/n))
```

Comparando com a área de fato cercada:

```
eficiência = A_medida / A_regular
  1.0  = anel regular (aberto, tenso)
  >1   = circuito frouxo
  <<1  = anel DOBRADO (amassado sobre si mesmo)
```

Medido (`l0=0.022`, melhor regime, 611 ligações):

```
 nos       area  area_regular  eficiencia
  14    0.00388       0.00742       0.523
   6    0.00352       0.00126       2.799   ← triângulo frouxo
  24    0.00292       0.02206       0.133
  21    0.00286       0.01686       0.170
  20    0.00242       0.01528       0.158
  47    0.00031       0.08495       0.004   ← 250× dobrado
```

**Mediana dos anéis com ≥5 nós: 0.164.** O maior anel (47 nós) tem eficiência
**0.004**: precisaria de 0.085 de área e cerca 0.0003.

### O que isso explica de uma vez

Todas as negativas anteriores têm a mesma causa, e não é falta de laço:

| variável testada | resultado | causa real |
|---|---|---|
| valência direcional (L22) | custa 48% do corpo | não endireita o anel |
| ligação longa (L23) | corpos de 126 nós, 6 laços | anéis pequenos e dobrados |
| densidade de ligação (L25) | 535 ciclos, área saturada | mais anéis dobrados |
| repulsão/`Rg` (L25) | Rg 0.022 → 0.138 | estica o corpo, não o anel |

Nenhuma dessas variáveis controla **tensão do anel**. Um polímero em 2D com
atratores de curto alcance forma novelo; os ciclos que aparecem são nós
apertados dentro do novelo, não contornos.

### A conta que dimensiona o problema

Nós necessários num **único anel regular** para cercar uma fração da caixa
(área 1):

```
  l0=0.022:  2% -> 23 nós   5% -> 37 nós   10% -> 51 nós   20% -> 73 nós
  l0=0.030:  2% -> 17 nós   5% -> 27 nós   10% -> 38 nós   20% -> 53 nós
```

Com **eficiência 0.16** (a mediana real), esses números multiplicam por ~6:
para 5% seriam ~220 nós num único anel tenso. O motor tem 300 lipídios no
universo inteiro.

### O que sobra como caminho real

Não é valência, não é densidade, não é `Rg` médio. É **tensão de contorno**:
o anel precisa ser mais estável aberto do que dobrado. Ingredientes candidatos,
em ordem de plausibilidade física:

1. **Repulsão entre segundos vizinhos** (penalizar dobra): em polímeros isso é o
   termo que dá persistência (`kink-jump`, potencial de弯曲). Sem ele, dobrar é
   sempre energeticamente livre.
2. **Energia de curvatura** (bending stiffness): penalizar ângulo de ligação
   fora de `β` na **energia**, não no filtro de formação. Filtro recusa ligação;
   energia deixa a ligação existir mas paga o preço da dobra.
3. **`l0` maior com `rbind` maior**: anel de menos nós cabe tenso na caixa.

A predição falsificável que fica registrada: **se a eficiência mediana dos anéis
subir de 0.16 para ≥0.5, a área cercada deve subir com ela.** Se subir a
eficiência e a área não subir, o bloqueio é outro.

### Sobre o erro de escala que quase publiquei

Numa primeira versão desta análise escrevi "faltam duas ordens de grandeza"
comparando o maior anel observado (17 nós) com os 37 necessários. Está errado:
é um fator de ~2. O que está fora de escala não é o **número de nós**, é a
**geometria** — 0.004 de eficiência, não 17 vs 37 nós.

**Código:** varredura inline; dados em `relatorios/compartimento.json`.

---

## L27. Rigidez de curvatura funciona (18x) e o "interior vazio" era BUG MEU

Duas correções e uma medida nova. A primeira é um acerto de mecanismo, a segunda
é um erro de leitura que quase publiquei.

### O que a L26 prescreveu e foi implementado

A L26 concluiu: *o anel existe e está amassado; falta energia de curvatura.*
Implementado como `_bend_forces` — energia de ângulo triplo
`E = ½·k_bend·(θ−β)²` com gradiente exato atuando em `F`:

```
a = x_i − x_j ,  b = x_k − x_j
d(ang)/d(x_i) = (1/|a|)·(cos(ang)·â − b̂)/sin(ang)
F = −k_bend·(ang − β)·d(ang)/d(x)
```

**Diferença crítica em relação ao mecanismo refutado na L22:** o filtro de cone
*recusava* ligações fora do ângulo (528→57 ligações, matava a química). A energia
de curvatura deixa a ligação **existir** e cobra o preço da dobra. É o
`bending stiffness` de polímeros.

Calibração confirmada 5/5 com `k_bend=0` (default), `phi` idêntico.

### Eficiência do anel: 0.164 → 2.976 (18×)

β=120°, `l0=0.022`, 1500 passos, seed 11:

```
 k_bend   lig  maior  ciclos  area_max  efic_med  %caixa
   0.02   619    113      42   0.00553     0.273    0.55
   0.05   622    187      46   0.01078     0.276    1.08
   0.10   612    108      41   0.00815     2.373    0.81
   0.15   609     93      43   0.01112     2.976    1.11
   0.20   604    111      33   0.00812     0.687    0.81
   0.30   574     82      29   0.00723     2.107    0.72
   0.50   477     68      13   0.00562     4.879    0.56
```

A dobra foi resolvida. **Mas a predição falsificável da L26 foi falsificada no
segundo braço**: ela dizia "se a eficiência subir e a área não subir, o bloqueio
é outro". Eficiência subiu 18×, área cercada só 0.39% → 1.11% da caixa.

### O trade-off que os dados revelaram

`l0` × `k_bend` (1500 passos, seed 11):

```
    l0  k_bend   lig  maior  nos_ciclo  area_max   efic  %caixa
 0.022    0.15   609     93         --   0.01112  2.976    1.11   tenso, pequeno
 0.030    0.15   604    116         15   0.01812  1.141    1.81
 0.045    0.15   587    115         36   0.02188  0.105    2.19   grande, dobrado
 0.060    0.15   586     85         --   0.00904  0.130    0.90
```

Os dois requisitos **brigam**: `l0` pequeno dá anel tenso mas pequeno; `l0`
grande dá anel grande mas dobrado (0.105 de eficiência). Nenhum ponto combina.

### O erro que quase publiquei: "interior vazio" era bug

`probe_compartimento.py` reportava sempre **"particulas dentro = 0 | fora =
1500"** e a L26 foi escrita com essa leitura. Era **bug**:

```python
p = u.x[i] - c                    # ponto RELATIVO ao centro
inside[i] = ponto_em_poligono(p + c - c, poly)   # +c-c e' no-op!
# o poligono `poly` esta em coordenadas ABSOLUTAS
# -> todo ponto caia fora, sempre, em qualquer regime
```

Corrigido replicando o polígono nas 9 imagens periódicas e testando o ponto
absoluto. Com a correção, no mesmo regime que reportava 0:

**58 partículas dentro** do anel de 36 nós (2.19% da caixa).

Composição dentro vs fora:

```
       especie     dentro       fora
      solvente     0.5172     0.5825
       lipidio     0.1379     0.2025
   catalisador     0.0690     0.0388    1.78x enriquecido
          MonA     0.1034     0.0583    1.77x enriquecido
          MonB     0.1034     0.0583    1.77x enriquecido
        sensor     0.0690     0.0596
  TVD(dentro, fora) = 0.1298
```

### O que NÃO está provado ainda

TVD = 0.13 **não é compartimento** por si só: o anel está numa região densa, e
densidade local sozinha produz diferença de composição. O controle nulo
obrigatório (mesma forma, mesma área, posição aleatória, 200 repetições, L18/L21)
está registrado em `probe_compartimento_nulo.py`. **Sem esse controle passar de
|z| ≥ 3, não há compartimento** — só uma região densa com um laço em volta.

Regra que fica: **toda medida de "dentro vs fora" precisa de nulo de posição**,
não só de nulo de embaralhamento, porque a geo­metria amostra o campo de
densidade de forma enviesada.

### O controle nulo reprovou (resultado final)

`probe_compartimento_nulo.py` — mesma forma, mesma area, 200 posicoes
aleatorias:

```
TVD observado (dentro vs fora) = 0.1298
TVD nulo: media 0.0822  desvio 0.0352  p95 0.1499  (n=200)
z = +1.35     (exige |z| >= 3)
```

**Reprovado.** 0.1298 esta a 1.35 desvios do que uma forma vazia do mesmo
tamanho colocada ao acaso produz. O efeito e' **densidade local**, nao
compartimento. Nao ha' membrana, e agora isso esta medido com controle.

Corolario: se eu tivesse parado no TVD=0.13, teria publicado um falso positivo
-- o numero parecia forte contra um limiar arbitrario de 0.10 que eu mesmo
escolhi em `probe_compartimento.py`. **Criterio tem de ser contra nulo, nunca
contra um numero escolhido a dedo.**

### Estado do bloqueio "membrana"

| etapa | estado | evidencia |
|---|---|---|
| aneis fecham | SIM | max_laco 1->6 com vida da ligacao (L23) |
| aneis sao tensos | SIM | eficiencia 0.164 -> 2.976 com k_bend (L27) |
| aneis sao grandes | NAO | maior ciclo 36 nos, 2.19% da caixa |
| anel cerca quimica | **NAO** | z=+1.35, reprovado no nulo (L27) |

O gargalo final nao e' mais geometria do anel -- e' que **um anel sozinho nao
gera interior diferente**. Para separar dentro de fora a membrana precisa
**selecionar transporte**, e no motor nada impede uma particula de atravessar
uma ligacao: ligacoes sao atratores, nao paredes. Sem barreira de
permeabilidade (custo de cruzar a cadeia), todo anel e' decorativo.

---

## L28. Barreira de permeabilidade: anel cresce, compartimento NAO aparece

A L27 prescreveu uma barreira de permeabilidade: ligação é atrator, não parede.
Implementado como `_wall_forces` — volume excluído do **segmento** de ligação
(o bastão ocupa área em 2D e exclui partículas dela), repulsão suave do ponto
mais próximo do segmento, com grid espacial para não custar O(ligações·N).

Física, não regra: não há nada dizendo o que a partícula deve fazer, só "não
ocupe este lugar". É o mesmo volume excluído que já existe entre partículas.

### O resultado

`l0=0.045`, `k_bend=0.15`, β=120°, 1200 passos, 150 nulos de posição:

```
 k_wall  r_wall   lig  nos     area  dentro     TVD    nulo      sd       z
   0.00   0.020   598    8  0.01368      21  0.1787  0.1478  0.0770   +0.40
   1.00   0.020   606   10  0.00857      18  0.2564  0.1556  0.0765   +1.32
   4.00   0.020   593   14  0.02004      32  0.1584  0.0993  0.0479   +1.23
   1.00   0.035   598   15  0.01524      29  0.1955  0.1349  0.0647   +0.94
   4.00   0.035   608   23  0.03912      55  0.1283  0.0852  0.0430   +1.00
  10.00   0.035   604   12  0.00993      14  0.1615  0.1668  0.0945   -0.06
```

**Nenhum |z| ≥ 3.** O melhor caso (`k_wall=4`, `r_wall=0.035`) tem 55 partículas
dentro e área 3.9% — o maior corpo cercado de todo o projeto — e ainda assim
z=+1.00.

### Por que reprovou, e isso é informativo

Olhe a coluna `nulo`: 0.085 a 0.167. **Uma forma vazia do mesmo tamanho, jogada
ao acaso, já produz TVD dessa magnitude.** O campo é tão heterogêneo na escala
do anel que qualquer janela amostra uma composição diferente, com ou sem anel.

O desvio do nulo (0.043–0.095) é **maior que qualquer efeito medido**. É a
mesma estrutura da L21: efeito < variância interna, então não há efeito.

### Como isso muda o problema

O bloqueio não é mais "o anel não é parede". Com `k_wall=4` ele **é** parede —
55 partículas ficam cercadas. O bloqueio é mais fundo:

> **Um compartimento só existe se o interior tiver uma química diferente.**
> Neste motor, o interior tem a mesma composição que a vizinhança porque
> **nada dentro consome ou produz de forma diferente do lado de fora.**

Membrana em biologia não separa porque é parede — separa porque o **interior
é um reator**: concentra catalisador, consome nutriente, mantém gradiente. Uma
parede em volta de um meio homogêneo é uma parede em volta de nada.

### A próxima pergunta, que é diferente de todas as anteriores

Não é geometria, não é rigidez, não é permeabilidade. É **acoplamento
reativo-espacial**: alguma espécie precisa consumir um recurso que atravessa a
membrana e produzir algo que não atravessa, de modo que o interior se
distinga por **atividade**, não por posição.

Predição falsificável: **se o interior de um anel não mostrar depleção do
substrato consumido nem acúmulo do produto, não é compartimento** — e TVD de
composição nunca vai passar do nulo, não importa quanta parede se adicione.

### Placar de refutações no bloqueio "membrana"

| # | hipótese | veredito | medida |
|---|---|---|---|
| L22 | valência direcional fecha anel | REFUTADO | iso 126 nós > dir 65 |
| L23 | vida da ligação controla ciclos | ACEITO | Spearman +1.000 |
| L24 | ciclos cercam área | REFUTADO | 0 de 38 acima de 5% |
| L25 | densidade/repulsão aumentam área | REFUTADO | teto 0.7%, Rg não converte |
| L26 | anéis são novelos (eficiência) | ACEITO | mediana 0.164 |
| L27 | curvatura endireita o anel | ACEITO (18×) mas insuficiente | área só 2.19% |
| L27 | anel separa composição | REFUTADO | z=+1.35 |
| L28 | permeabilidade cria interior | REFUTADO | z=+1.00, nulo 0.085–0.167 |

Oito hipóteses, três aceitas e cinco refutadas, e **nenhuma membrana**. O que
aprendi a não fazer: aumentar a força de uma peça que não é o gargalo. O gargalo
agora é o **reator**, não a cerca.

---

## L29. O corpo e' uma MALHA, nao uma membrana -- e o k_bar nao pode funcionar

A L28 prescreveu barreira de permeabilidade e implementei `k_bar`: reduz a
difusao nas celulas onde ha' segmento de ligacao (`D_eff = D*(1-k_bar*wall)`).
E' a fisica certa (membrana barra o fluxo de solvente). Mas ela **nao pode
funcionar nesta topologia**, e agora isso esta medido.

### A medida que mata

`probe_malha3.py`, anel real de 14 nos:

```
parede cobre 97.8% do grid
parede DENTRO do anel: 100.0%
parede FORA  do anel:  97.8%
razao dentro/fora = 1.023
```

**Razao 1.02.** A parede esta igualmente em todo lugar. Bloquear onde ha'
ligacao bloqueia o universo inteiro, nao o contorno. Nao existe valor de
`k_bar` que separe dentro de fora quando a razao e' 1.02.

### Por que o corpo e' malha: nao ha' afinidade quimica

Todas as 6 especies ligam com todas (`Eact=0` global). O corpo nao e' uma
membrana com interior; e' um **emaranhado que preenche o dominio**.

### Duas hipoteses testadas e ambas MORTAS

**H1 -- seletividade de ligacao** (lipidio liga so' com lipidio, `Eact=1e3`
nos outros pares):

```
      modo   lig   %lip  cobertura  razao   significativos
  uniforme   601  68.7%     87.1%  1.038        0/2
  seletivo   254 100.0%     98.1%  1.020        0/2
```

Hipotese morta, e **ao contrario**: com seletividade as ligacoes caem de 601
para 254 mas a cobertura **sobe**. Os lipidios restantes formam cadeias longas
que atravessam o universo.

**H2 -- teto de resolucao** (a parede tem 1 celula de espessura; refinar o
grid deveria derrubar a cobertura):

```
    W   lig   comprimento  cobertura  cob*W
   64   601       27.04       100.0%  64.00
   96   607       27.31        99.9%  95.93
  128   607       27.31        99.7%  127.66
  192   606       27.27        97.3%  186.79
```

Cobertura **resiste** ao refinamento (100% -> 97.3% quadruplicando W). Teto
fisico: 27 unidades de comprimento de parede num domínio de lado 1.

### Os dois bugs que produziriam falso positivo

Este bloco existiu para ser um resultado e virou duas correcoes.

**Bug 1 -- teste vacuo no braco `lip_solv`.** Solvente tem `V=0` (valencia
zero), portanto **nunca liga**. O modo `lip_solv` deu números idênticos a
`seletivo` (254, 97.3%, 1.028) e o script nao avisou: eu estava comparando a
mesma coisa duas vezes. L18 de novo, sexta ocorrência no projeto.
Correcao de projeto: **todo braco de varredura precisa provar que o mecanismo
mexeu em algo**, com uma coluna que nao seja a resposta.

**Bug 2 -- stride errado entre escritor e leitor.** `_wall_density` escrevia
em `wall[cell*C]`; `_diffuse` lia `wall[cell]`. Dois conjuntos **disjuntos** de
celulas. A difusao nunca viu a parede que o probe media -- o `k_bar` estava
desligado na pratica enquanto o probe reportava 98% de cobertura. Corrigido
para stride 1 nos dois. **O resultado nao mudou** (100% -> 97.3%), o que
confirma que a conclusao sobrevive a correcao -- mas eu nao sabia disso quando
reportei o número.

### O teto que sobra e o que ele significa

Não é mais geometria nem resolução. É **comprimento**:

```
606 ligacoes x l0=0.045 = 27.3 unidades de parede
dominio = 1x1 ; celula em W=192 = 1/192
comprimento/parede_do_dominio ~ 27 voltas
```

Um corpo com 606 ligações tem material para 27 voltas em torno da caixa. Ele
**não pode** ser uma membrana com interior: tem material de sobra para cobrir
tudo. Para haver membrana, o corpo precisa ter **muito menos ligação** e um
anel fechado -- ou seja, valência baixa e seletiva, com o resto da matéria
fora.

Predição falsificável que fica: **a fração de cobertura deve cair
proporcionalmente ao número de ligações.** Com 60 ligações (10x menos) a
cobertura deveria ser ~10x menor. Se não for, o corpo se reorganiza para
cobrir e a lei é outra.

---

## L30. A L29 estava ERRADA: o bug do `act` inverteu o veredito

A L29 concluiu "o corpo é uma MALHA, cobertura 97.8%, `k_bar` não pode
funcionar". **Tudo isso era artefato de bug.** Esta lição existe para desfazer
a anterior.

### O bug exato

`_wall_density` recebia `n_bonds` mas **não recebia nem testava `act[]`**. Os
slots de ligação inativos mantêm `bi`/`bj` antigos e válidos, então o kernel
desenhava parede para **ligações mortas**. Como o buffer de ligações é grande
(`cap` até 4516 contra ~600 ativas), ele varria centenas de segmentos
fantasma e saturava o grid.

Efeito medido da correção:

```
                    ANTES (bug)      DEPOIS (corrigido)
cobertura do grid       97.8%              45.5%
razao dentro/fora       1.023              1.544
veredito            "MALHA, sem saida"   "parede CONCENTRADA"
```

A razão 1.023 dizia "parede uniforme, `k_bar` inútil". A razão real é **1.544**:
a parede é 54% mais densa dentro do anel. **O caminho que a L29 fechou está
aberto.**

### Segundo bug no mesmo dia: segfault

Um teste que passei `active_bonds()` (subset) junto com `n_bonds` completo deu
**SIGSEGV** — o kernel leu `bi[k]` além do array. Regra: kernel que recebe
`(bi, bj, n_bonds)` só pode ser chamado com os buffers **completos**; subset
exige `n = len(subset)`.

### O efeito real do k_bar sobre parede concentrada

```
k_bar  reator   contraste medio   significativos
 0.00  False        -0.4320           0/2
 0.00   True        +0.2536           1/2
 0.90  False        +0.3543           0/2
 0.90   True        -0.0240           0/2
 0.99  False        +0.1966           0/2
 0.99   True        -0.6319           0/2
```

`reator sozinho +0.2536 -> com k_bar=0.99 -0.6319`. O sinal **inverte** e o
módulo cresce. A direção do mecanismo está certa: barreira de campo + reator
esvazia o interior.

**Mas 0/2 significativos em todos os braços.** O efeito é grande e a variância
entre seeds é maior ainda (contraste vai de -0.96 a -0.31 entre seeds 11 e 12
com os mesmos parâmetros). Não posso chamar de descoberta.

### O que isso ensina sobre "quebrar tetos"

O teto da L29 era **um bug**, não um limite. Foi quebrado corrigindo uma linha.
Mas o teto da L30 — significância — **não** foi quebrado por força: dois braços
com efeito de 0.6 e ainda `p > 0.05`.

A regra que emerge: **teto empírico se quebra identificando o mecanismo que o
impõe, não aumentando o parâmetro.** E antes de declarar que um teto é físico,
é obrigatório verificar que o instrumento não está quebrado — a L29 gastou uma
lição inteira medindo parede de ligação morta.

### Próximo passo obrigatório

Não é mais `k_bar`. É **variância**: 3+ seeds por braço, e reportar o efeito
contra o desvio ENTRE seeds, não só contra o nulo de posição. Com desvio
dentro da condição de ~0.3, é preciso efeito > 0.9 para separar — o que exige
ou mais partículas, ou mais passos, ou parede mais seletiva (razão >> 1.5).

---

## L31. O bloqueio real é PODER, e ele tem causa física

A L30 mandou medir variância entre seeds. Feito, 6 seeds por braço:

```
                        media      sd      se     n
sem reator (k_bar=.99) +0.0358  0.2964  0.1210   6
com reator (k_bar=.99) -0.3508  0.5235  0.2137   6

diferenca = -0.3866   se_combinado = 0.2460   t = -1.57   p ~ 0.15
```

Direção consistente (5 de 6 seeds mais vazias com reator), magnitude grande,
**mas p=0.15**. Não é descoberta.

### Por que mais seeds não é a resposta certa

O erro de uma média cai com `1/sqrt(n)`, então para levar se de 0.246 para
0.08 seriam ~19 seeds por braço (114 corridas). Funcionaria. Mas a causa da
variância é **física, não amostral**:

```
com reator: anel de 5 a 13 nos, interior com poucas celulas
sem reator: anel de 18 a 79 nos
```

Um anel de 5 nós cerca algumas células. O contraste é a média de **poucas
células** — ruído enorme por construção. A variância está no objeto, não no
estimador.

### A conta de poder que muda a estratégia

Dado sd=0.52 (braço com reator), para detectar efeito de 0.39 com 80% de
poder e alpha=0.05 bilateral:

```
n por braco = 16 * (sd/efeito)^2 = 16 * (0.52/0.39)^2 ~ 28 seeds
```

28 seeds x 2 braços x 900 passos — viável, mas é 5x o custo atual para um
resultado que ainda seria "p=0.05, efeito 0.39". Marginal.

### O caminho que ataca a variância em vez do p-valor

A variância vem do **tamanho do anel**. Um anel de 5 nós é uma medida ruim.
Então: **selecionar o corpo pelo tamanho** — rodar muitas seeds baratas, e
medir só naquelas onde o anel tem ≥15 nós. Isso não é p-hacking porque o
critério é **cegueira ao resultado**: escolhe-se pelo tamanho do anel (variável
independente), nunca pelo contraste (variável resposta).

Isso é a técnica que quebra este teto: **não aumentar o n, aumentar a qualidade
de cada medida**, com seleção cega por uma variável que não é a resposta.

### Regra que fica

**Toda comparação de duas condições reporta (media, sd, n, p) — e o sd é o
número mais importante dos quatro.** Sem sd, um efeito de 0.39 parece achado;
com sd=0.52, parece ruído. A L21 já dizia isso do ICA; a L31 mostra que vale
igual para mecanismos físicos reais.

### Onde o projeto está, honestamente

Nenhuma membrana. Mas a cadeia causal está mapeada com medida em cada elo:

```
vida da ligacao -> aneis fecham        (L23, Spearman +1.000)
k_bend          -> aneis tensos        (L27, eficiencia 0.164 -> 2.976)
parede          -> concentrada 1.54x   (L30, corrigido de bug)
k_bar + reator  -> interior esvazia    (L30, direcao certa, p=0.15)
tamanho do anel ->     ??              (L31, proximo)
```

O elo nao medido é o ultimo: se aneis maiores dao medidas estaveis, o
mecanismo que já funciona passa a ser demonstrável. Se não derem, o problema
é que o motor não produz aneis grandes, e aí a L26 (eficiencia) volta.

---

## L32. Metrica local funciona (sd 50x menor) e derruba o `k_bar` de vez

A L31 terminou com t=-0.65 e sd=0.48 na métrica de **volume**. Diagnóstico: a
média do interior inteiro é o estimador errado para um campo heterogêneo.

### A métrica nova: salto de concentração na parede

Assinatura física de membrana semipermeável não é "interior diferente" — é
**descontinuidade no perfil do campo através da barreira**. Medida local:

```
para cada célula de parede, compara o nutriente 2 células de cada lado
ao longo de x e y; toma o maior salto; reporta a mediana sobre as paredes
```

Resultado da estabilidade:

```
métrica de VOLUME (L31):    sd entre seeds = 0.48
métrica LOCAL (salto):      sd entre seeds = 0.0053 a 0.0109
```

**Variância 50x menor.** A métrica local é a ferramenta certa.

### E ela derruba o k_bar

```
k_bar=0.00 cons=1.0: 0.3461 +- 0.0109  (n=6)
k_bar=0.99 cons=1.0: 0.3493 +- 0.0089  (n=6)
  diferenca +0.0032   se 0.0058   t = +0.56
```

**t=+0.56.** A barreira de difusão não produz salto nenhum. Com a métrica de
alta precisão, o efeito que a métrica ruidosa sugeria (L30, "k_bar agrava")
**desaparece**. Ele nunca existiu — era o ruído do estimador de volume.

### Mas o reator produz salto, e isso passou

```
cons=1.0 (uniforme):   0.3461 +- 0.0109
cons=0.3 (reator):     0.3068 +- 0.0053
  diferenca 0.0393   se ~0.006   t ~ 6
```

A **diferença de afinidade de consumo** cria descontinuidade no campo na
parede. Não é a barreira que separa — é o **consumo diferencial**.

### Por que isso é fisicamente coerente

`k_bar` reduz a difusão mas o campo é quase estático (nutriente injetado e
consumido em equilíbrio). Reduzir `D` num meio onde o transporte já é limitado
por reação muda pouco o perfil. Já o consumo diferencial **muda a taxa de
reação** de um lado vs outro — e é isso que cria gradiente estacionário.

Membrana em biologia funciona assim: não é parede impermeável, é **bomba e
canal** — transporte ativo que mantém gradiente consumindo energia. A metáfora
de "parede" estava errada desde a L27.

### Terceiro bug da série (o controle que não existia)

O braço `k_bar=0.0` do probe anterior retornou **"sem dados"**: o motor só
computava `wall[]` quando `k_bar > 0`. Ou seja, eu comparava "com parede"
contra "sem parede computada" — não contra "parede presente e não bloqueante".
Criado `wall_probe` para separar as duas coisas.

Padrão que se repete no projeto (3 vezes em duas lições): **o controle estava
ausente ou quebrado, não o efeito.** L18 (teste vácuo), L29 (act não testado),
L32 (wall não computada).

### Reordenamento do programa

```
ERRADO: anel -> parede -> bloqueio de difusao -> interior distinto
CERTO:  anel -> consumo diferencial -> gradiente estacionario -> interior distinto
```

`k_bar` fica no motor como opção desligada (`0.0`), documentado como refutado.
A frente agora é **consumo diferencial**, e a métrica é o salto local (sd 0.005).

---

## L33. PRIMEIRO resultado solido do bloqueio: dose-resposta de afinidade

Com a metrica local da L32 (sd 0.005-0.011), a varredura de afinidade de
consumo do lipidio produz **dose-resposta monotonica com todos os pontos
significativos**. E' o primeiro efeito deste programa que sobrevive a tudo:
nulo, variancia entre seeds e controle.

```
cons_lip   salto_norm    sd      paredes   t vs 1.0
   1.0       0.3461    0.0109      2918       --
   0.6       0.3232    0.0058      2946      -4.52
   0.3       0.3068    0.0053      2836      -7.90
   0.1       0.3051    0.0116      1722      -6.31
   0.0       0.2895    0.0105      1584      -9.12
```

5 doses, ordem perfeita, n=6 seeds cada, t ate -9.12. **A afinidade de consumo
do lipidio controla a descontinuidade do campo na parede.**

### O que isso significa e o que nao significa

SIGNIFICA: existe um mecanismo no motor que cria gradiente de nutriente
atraves da cadeia lipidica, e ele e' **controlavel e monotonico**. Nao e' ruido,
nao e' artefato de estimador, nao depende de barreira de difusao.

NAO SIGNIFICA: que existe membrana. O salto existe porque a cadeia lipidica
consome menos que o meio -- entao **o lado da cadeia fica mais rico em nutriente
que o meio ao redor**, nao o interior mais pobre. Isso e' uma assinatura de
transporte, nao de compartimento fechado.

### A distincao que faltava formular

```
salto na parede      = a cadeia e' diferente do meio     (MEDIDO, L33)
interior distinto    = o volume cercado e' diferente     (NAO MEDIDO)
```

O L33 mede o primeiro. O segundo exige que a cadeia **cerque** de fato: e' a
diferenca entre uma parede e um anel fechado com interior grande. E o anel
continua pequeno (5-20 nos).

### Ordem correta do programa, agora com um elo medido

```
1. vida da ligacao -> aneis fecham          (L23)  ACEITO
2. k_bend          -> aneis tensos          (L27)  ACEITO (18x)
3. afinidade       -> salto na parede       (L33)  ACEITO (t=-9.12)
4. anel grande     -> interior distinto     (?)    NAO MEDIDO
```

Tres elos aceitos, um pendente. O elo 4 depende de **tamanho do anel**, e o
tamanho e' limitado pelo numero de lipidios ligados (300 no universo). A conta
da L26: com l0=0.045, um anel de 18 nos cerca 5% da caixa. Entao 18 nos
**basta** geometricamente -- o problema nunca foi lei de escala, era o anel
amassado, que a curvatura resolveu.

### Nota de metodo: por que esta varredura funcionou

As anteriores falharam por estimador (volume, sd 0.48) nao por ausencia de
efeito. Com a metrica certa, **um efeito que sempre esteve la' aparece com
t=-9**. Isso e' a licao central do projeto: **antes de concluir que um
mecanismo nao funciona, provar que a metrica tem precisao para ve-lo.**

---

## L34. Fecho da rodada: o salto e' solido, o volume nao

Ultima tentativa do elo 4: afinidade **invertida** (lipidio consome 3x o meio,
para que o lado da cadeia fique pobre e o interior drene).

```
cons_lip   interior (contraste)   sd     n   significativos
   1.0          -0.0703         0.2303   8        0/8
   3.0          -0.2127         0.3660   8        0/8
```

Direcao correta (-0.070 -> -0.213, interior esvazia mais) mas **n=8 e sd=0.37
dao t=-0.93**. O volume continua sendo o estimador errado: a variancia esta no
objeto (anel de 13-43 nos, interior heterogeneo), nao no numero de amostras.

### O placar honesto da rodada

```
metrica                    efeito      sd      t      veredito
salto na parede (L33)      0.0566    0.008   -9.12   SOLIDO (dose-resposta)
volume do interior (L34)   0.1424    0.30    -0.93   NAO SEPARA
barreira k_bar (L32)       0.0032    0.006   +0.56   REFUTADO
```

Uma metrica separa, duas nao. E a que separa mede **a cadeia**, nao o interior.

### O que existe hoje, sem exagero

O motor tem hoje, com default desligado:

```
k_bend     rigidez de curvatura    eficiencia do anel 0.164 -> 2.976  (18x)
cons_mult  afinidade por especie   gradiente na parede, dose-resposta  (t=-9.1)
k_wall     volume excluido         parede concentrada 1.54x
k_bar      permeabilidade          REFUTADO (t=+0.56)
wall_probe controle de parede      permite medir sem bloquear
```

Existe **gradiente de nutriente atraves de uma cadeia lipidica**, controlavel e
monotonico. **Nao existe membrana**: nao ha' anel grande o bastante com interior
mensuravel de forma estavel.

### A pergunta que fecha a rodada

O salto na parede e' real e forte. O volume do interior nao e' mensuravel com o
anel atual. Entao:

> **O anel pequeno e' um limite do motor ou do tempo de simulacao?**

Se aneis de 40+ nos aparecerem com mais passos (ou mais lipidios, ou `rbind`
maior), o elo 4 se torna mensuravel. Se nao aparecerem, o motor tem um teto
estrutural no tamanho do anel -- e esse teto, sim, seria fisico.

Essa e' a proxima medida. Nao e' mais `k_bar`, nao e' mais afinidade: e'
**distribuicao do tamanho do anel sob variacao de parametros de polimerizacao**,
com a mesma disciplina de sd/n/controle que produziu o unico resultado solido
da rodada.

---

## L35. Re-medicao pos-bug: o "teto fisico" era 1/W, e o k_bar e' dependente de grid

As notificacoes atrasadas de `probe_resolucao` e `probe_cobertura` reportavam
"TETO FISICO" e "PREDICAO FALHOU". Ambas rodaram **antes** da correcao do bug
do `act[]` (L30). Re-medido:

```
    W   lig   compr      cob   cob*W
   64   606   27.27    44.9%   28.73
   96   613   27.58    32.4%   31.09
  128   608   27.36    24.3%   31.06
  192   611   27.49    17.4%   33.35
```

Cobertura cai 44.9% -> 17.4%; `cob*W` fica constante (28.7 a 33.4, cv ~0.06).
**E' lei de escala 1/W**, nao teto fisico. A conclusao anterior era do bug.

### O achado serio: o salto e' dependente de resolucao

```
W    k_bar=0.00   k_bar=0.99    diferenca   t
96     0.3577       0.3679      +0.0102    +1.82
192    0.1068       0.1089      +0.0021    +1.97
```

Duas coisas erradas de uma vez:

1. **O salto cai 3.3x ao refinar o grid** com fisica identica (0.358 -> 0.107).
   Ele nao e' invariante de grid: e' medido a "2 celulas de distancia", entao
   refinar reduz a distancia fisica e o gradiente medido.
2. **O efeito do `k_bar` tambem cai** (+0.0102 -> +0.0021): a barreira tem 1
   celula de espessura, entao refinar o grid a afina e a resistencia total
   desaparece.

### O que isso invalida e o que preserva

INVALIDA: qualquer conclusao sobre **magnitude** do salto. Os 0.346 da L33 sao
numero de W=96, nao propriedade do universo.

INVALIDA DEFINITIVAMENTE: o `k_bar` como mecanismo. Se o efeito depende da
espessura de 1 celula, ele nao e' fisica -- e' discretizacao. Um modelo correto
precisaria de `k_bar * dx` como resistencia por unidade de comprimento.

PRESERVA: a **dose-resposta de `cons_mult` dentro de W=96** (t ate -9.12). Ela
compara condicoes no MESMO grid, entao a comparacao e' valida mesmo que a
magnitude absoluta nao seja. A direcao e a monotonicidade sobrevivem.

### Regra que fica (a mais importante do projeto ate' aqui)

**Toda metrica precisa de teste de invariancia de grid antes de virar
resultado.** Se o numero muda ao refinar o grid com a mesma fisica, ele mede a
discretizacao, nao o universo.

Isso deveria ter sido feito na L27 (eficiencia do anel), na L28 (TVD) e na L33
(salto). Nenhuma dessas metricas foi testada sob refinamento ate' agora.

### Checklist obrigatorio para toda metrica nova

```
1. mecanismo ativo?        (coluna que prova que mexeu em algo)   L18
2. nulo correto?           (posicao/embaralhamento)              L21
3. variancia interna?      (sd entre seeds)                      L21
4. controle nao-vacuo?     (wall_probe, braco que muda)          L32
5. INVARIANCIA DE GRID?    (W=96 vs W=192 com mesma fisica)      L35
```

O item 5 e' o que faltava desde a L27. Sem ele, 3 das 8 licoes do bloqueio
"membrana" foram concluidas com numeros que nao sobrevivem ao refinamento.

---

## L36. Auditoria de grid: 1 metrica sobrevive, 1 nao

Apliquei o item 5 do checklist (invariancia de grid) as tres metricas que
sustentam conclusoes do bloqueio.

```
metrica                     W=64    W=96    W=192   razao   veredito
eficiencia do anel (L27)    0.668   0.722   0.785   1.17    INVARIANTE
salto na parede (L33)        --     0.358   0.107   3.33    DEPENDE DE GRID
k_bar efeito (L30/L32)       --     +0.010  +0.002   5.0    DEPENDE DE GRID
```

### Por que a eficiencia sobrevive

Ela e' `area_medida / area_de_anel_regular`, calculada sobre o **grafo de
ligacoes** (vertices e arestas), nao sobre o grid do campo. O grid so' afeta a
difusao; a geometria do polimero e' independente. Por isso a razao e' 1.17 com
sd entre seeds de 0.5-0.8.

Isso valida a L27: **eficiencia 0.164 -> 2.976 com k_bend** e' uma comparacao
no mesmo grid, e a metrica e' invariante, entao o resultado sobrevive.

### Por que o salto nao sobrevive

Ele e' medido a "2 celulas de distancia". Com W=96, 2 celulas = 0.021 unidades;
com W=192, = 0.010. Metade da distancia, metade do gradiente. A metrica mede
**distancia em celulas**, nao em unidades fisicas.

Correcao correta (se o salto for retomado): medir em distancia fisica fixa,
interpolando o campo, nao em numero de celulas.

### Balanco final do bloqueio "membrana"

```
                         metrica valida?   resultado
L23 vida -> aneis        sim (exata)       ACEITO, Spearman +1.000
L27 curvatura -> tensao  SIM (invariante)  ACEITO, 18x
L33 afinidade -> salto   magnitude NAO     direcao valida a W fixo
L28-L32 parede -> interior  --             REFUTADO (todas as formas)
```

Duas licoes aceitas com metrica auditada, uma com direcao mas magnitude
invalida, e o compartimento segue nao demonstrado.

### O que aprendi sobre "quebrar tetos", consolidado

Nesta rodada de 8 licoes (L29-L36) nada foi quebrado por forca. O que
aconteceu, em ordem:

1. um teto (L29) era **bug** -- corrigiu-se uma linha
2. um mecanismo (L32) parecia funcionar por **ruido de estimador** -- metrica
   melhor o refutou (t=+0.56)
3. um resultado (L33) apareceu quando a metrica ganhou precisao (t=-9.12)
4. esse resultado (L35) tinha **magnitude invalida** por dependencia de grid
5. a auditoria (L36) mostrou que so' uma das metricas e' confiavel

Padrao: 3 dos 8 resultados eram artefato do instrumento, nao do universo.
A tecnica que mais rendeu foi **auditar o proprio medidor**, nao aumentar o
parametro.

---

## L37. O teto do anel e' ESTRUTURAL: materia nao resolve, e curvatura trade off

A L34 mandou medir a distribuicao do tamanho do anel. Feito, duas frentes.

### Frente 1: mais materia nao aumenta o anel

Lipidios de 150 a 900 (N=1500 fixo), 3 seeds cada, `l0=0.045`:

```
 n_lip  lig   ciclos  max_nos   sd
   150   447    19.0     16.0   4.4
   300   606    20.3     21.7   8.1
   450   752    22.7     26.0  10.8
   600   901    16.7     22.3   6.7
   750  1054    24.0     28.7   6.0
   900  1215    24.0     23.0   6.2
```

Ligações triplicam (447 -> 1215), o maior anel **nao cresce** (16 -> 23, com
sd 6-11). E o numero de ciclos fica travado em ~20 enquanto as ligacoes sobem
2.7x. Mais materia vira **cadeia longa ramificada**, nao anel maior. `med_nos`
fica em 3-5: os ciclos sao triangulos acidentais.

**O teto do anel pequeno NAO e' quantidade de materia.**

### Frente 2: curvatura faz trade-off, nao resolve

```
k_bend  beta   max_nos         leitura
 0.00   120    22.7 +- 8.1     anel grande, amassado
 0.15   120    12.7 +- 2.1     tenso, menor
 0.50   120     7.7 +- 1.5     mais tenso, menor ainda
 1.50   120     2.0 +- 1.7     colapsa
 0.50    90     6.3 +- 1.5     angulo agudo nao ajuda
 1.50    90     1.3 +- 2.3     colapsa
```

**Tenso e grande sao antagonistas no mesmo parametro.** `k_bend` sobe a
eficiencia (L27) e derruba o tamanho. Nao ha' valor que de' os dois.

### Frente 3: l0 x k_bend mirando area

Area cercada e' `n*l0^2/(4*tan(pi/n)) * eficiencia` -- tres fatores, e cada
parametro mexe em dois ao mesmo tempo:

```
 l0    k_bend  nos   area      efic   %caixa
0.045   0.10   24.5  0.0156    0.21   1.56
0.060   0.00   15.0  0.0104    0.41   1.04
0.075   0.10   18.5  0.0173    0.14   1.73
```

Melhor caso medido: **2.61% da caixa** (`l0=0.045`, `k_bend=0.10`, anel 21 nos).
Contra os 0.39% do inicio e' 6.7x melhor, mas ainda **1.9x abaixo de 5%**.

### Por que isso e' um teto estrutural e nao um parametro mal ajustado

Tres razoes acumuladas, todas medidas:

1. **Materia nao ajuda** (frente 1): 2.7x mais ligacoes, mesmo anel.
2. **Curvatura troca, nao soma** (frente 2): eficiencia e tamanho se cancelam.
3. **Ciclo e' triangular** (`med_nos` 3-5): o que se forma sao triangulos
   acidentais dentro de cadeias ramificadas, nao aneis de contorno.

O motivo fisico: com valencia 2 e atracao isotropica, a cadeia e' um
**caminho aleatorio**. Para o caminho aleatorio fechar um laco de n passos ha'
uma probabilidade que cai com n; os lacos que aparecem sao os curtos. Isso e'
propriedade de caminhada aleatoria em 2D, nao falta de ajuste.

### O que quebraria este teto (e ainda nao foi tentado)

Nao e' materia, nao e' `k_bend`, nao e' `l0`. E' **fazer a cadeia nao ser
caminho aleatorio**: dar ao lipidio uma direcao preferida que persiste ao longo
de varios sitios (nem isotropico, nem angulo fixo por sitio -- uma memoria
direcional de cadeia). Isso e' fisica de polimero semi-flexivel (`persistence
length` > `l0`), distinto de tudo que ja' testei: `k_bend` atua no angulo
local, nao cria direcao persistente.

Predicao falsificavel: com persistencia de cadeia, o numero de passos ate'
fechar laco cai de ~aleatorio para ~n, e o anel maximo deve crescer com
`n_lip` -- ao contrario da frente 1. Se crescer, o teto era caminhada
aleatoria. Se nao crescer, e' mais fundo que isso.

---

## L38. Persistencia de cadeia: implementada duas vezes, INATIVA nas duas

A L37 apontou persistencia de cadeia como o unico mecanismo que quebraria o
teto do anel pequeno. Implementado `_persist_forces` e medido com a coluna de
mecanismo (L18). Resultado: **nao funciona**.

### Versao 1 -- direcao dos vizinhos imediatos

Mede retidao da cadeia como `distancia_euclidiana / passos_de_grafo`:

```
k_pers   reticidao
 0.00      0.006
 0.50      0.005
 2.00      0.007
```

Nenhum efeito. **Diagnostico**: pegar os 2 vizinhos imediatos de cada particula
da' a direcao LOCAL, que numa cadeia e' o vetor de VOLTA (o vizinho anterior).
O torque empurrava a cadeia para onde ela ja' estava se dobrando.

### Versao 2 -- direcao a `l_pers` passos de grafo

Corrigido para caminhar `reach` passos pela cadeia. Medido:

```
k_pers  l_pers   reticidao   ligacoes
 0.0      2.0      0.0076       601
 1.0      3.0      0.0042       602
 3.0      3.0      0.0078       598
 3.0      6.0      0.0080       595
10.0      6.0      0.0144       406   <- corpo colapsou
```

Retidao sobe de 0.0076 para 0.0144 **apenas quando o corpo ja' colapsou**
(ligacoes 601 -> 406, excentricidade 11-14). Ou seja: o unico ponto onde o
numero "melhora" e' onde a cadeia foi destruida. **Nao ha' regime onde a
persistencia endireita a cadeia mantendo o corpo.**

### Por que provavelmente falha

`F = k_pers * componente_transversal(direcao_futura)` empurra cada ligacao para
alinhar com uma direcao medida adiante na cadeia. Mas a cadeia e' **flexivel em
todos os sitios ao mesmo tempo**: alinhar o sitio k com o k+reach apenas desloca
a dobra para o sitio vizinho. Sem uma restricao que acumule (energia de
curvatura com alcance, ou um campo externo de direcao), a forca local nao
produz ordem global.

Este e' um resultado conhecido da fisica de polimeros: a persistencia emerge do
**potencial de angulo entre ligacoes sucessivas com alcance**, nao de uma forca
transversal de alinhamento. `k_bend` (L27) e' a versao correta disso e ja' foi
implementado -- e e' exatamente ele que faz o trade-off tenso/menor da L37.

### Placar final do bloqueio "membrana"

```
#     hipotese                              veredito       medida
L22   valencia direcional                    REFUTADO      iso 126 > dir 65
L23   vida da ligacao -> aneis               ACEITO        Spearman +1.000
L24   ciclos cercam area                     REFUTADO      0 de 38 acima de 5%
L25   densidade/repulsao -> area             REFUTADO      teto 0.7%
L26   aneis sao novelos                      ACEITO        eficiencia mediana 0.164
L27   curvatura endireita                   ACEITO 18x    massa 0.39->2.61%
L28   anel separa composicao                 REFUTADO      z=+1.35
L29   corpo e' malha (97.8%)                 ERRO DE BUG   cobertura real 45.5%
L30   bug do act invertia veredito             ---         razao 1.023 -> 1.544
L31   reator separa (volume)                 NAO SEPARA    t=-1.57
L32   k_bar cria salto                       REFUTADO      t=+0.56
L33   afinidade -> salto                     DIRECAO OK    t=-9.12 (W fixo)
L34   afinidade invertida -> interior        NAO SEPARA    t=-0.93
L35   salto e' dependente de grid            INVALIDADO    3.33x entre W
L36   eficiencia e' invariante de grid       ACEITA        1.17x
L37   anel pequeno e' teto estrutural        MEDIDO        materia 2.7x, anel igual
L38   persistencia de cadeia                 INATIVO       0.0076 -> 0.0144 (colapsado)
```

**17 hipoteses. 3 aceitas, 10 refutadas, 2 eram bugs, 2 nao separaram.**
Nenhuma membrana.

### O que o motor tem hoje que nao tinha ha' 17 licoes

```
k_bend      rigidez de curvatura     ACEITO, 18x na eficiencia, invariante de grid
cons_mult   afinidade por especie    ACEITO como direcao (dose-resposta)
k_wall      volume excluido          parede concentrada 1.54x
k_bar       permeabilidade           REFUTADO, dependente de grid
wall_probe  controle de parede       permite medir sem bloquear
k_pers      persistencia de cadeia   INATIVO, documentado
```

Calibracao 5/5 intacta com todos os defaults desligados.

### O erro que nao vou repetir

Duas implementacoes de persistencia, ambas medidas como inativas **antes** de
qualquer conclusao sobre o anel. E' a L18 aplicada de proposito: a coluna de
mecanismo vem antes da coluna de efeito. Custo: 2 tentativas. Economia: nao
escrevi uma licao afirmando que "persistencia nao resolve o anel" baseado em
numero que nao mexia em nada.

O proximo passo, se houver, nao e' outro mecanismo de alinhamento. E' aceitar o
que a L37 mediu: com valencia 2 e atracao isotropica, o que se forma e' caminho
aleatorio ramificado, e nenhum ajuste local muda a estatistica de fechamento de
laco. Quebrar isso exige mudar a **estatistica da cadeia** (valencia > 2 com
geometria fixa, ou restricao de malha), nao a forca entre sitios.

---

## L39. Tres "tetos" que eram meus, e a metrica que finalmente mede separacao

Rodada iniciada com "ultrapasse os tetos teoricos". Encontrei **tres tetos que
eram bugs de instrumento meus**, nao propriedades do universo.

### Teto 1 -- o amostrador de muralha pulava celulas

`wall_mask` marcava **3 pontos fixos** por ligacao. Com `l0=0.040` e grid 96 a
celula mede 0.0104, mas um segmento esticado (`rbreak` grande) mede 0.07-0.2:
atravessa 7-20 celulas. Marcar 3 pontos deixava buracos, entao a muralha
parecia desconexa e sigma dava 0 mesmo com poligono de **area 0.22 = 22% da
caixa**. Corrigido para passo <= meia celula. O teto era do amostrador.

### Teto 2 -- o nulo era fraco e inflava z em 200x

Nulo = dispersao aleatoria de celulas na mesma densidade. A 30% de densidade no
grid 2D isso **nao percola** (limiar de sitio ~59%), entao o nulo forma bolhas e
deixa o espaco livre conexo. Qualquer estrutura correlacionada vence de graca:
z caiu de **+698 para +3.6** quando troquei por um nulo de **caminho aleatorio**
(mesma densidade, mesma conectividade, sem curvatura e sem quimica).

### Teto 3 -- o estimador de persistence length nao decaia

Correlacao de tangentes em gel com lacos nao decai exponencialmente: deu
l_p=211 para k_bend=0.15 e 313 para k_bend=0.80 (nao monotonico). Inutil.
Troquei pelo valor **analitico**: comparando `E=1/2 k(theta-beta)^2` discreto com
`E=1/2 kappa int (dtheta/ds)^2 ds` sai `kappa = k_bend*l0`, logo

    l_p = 2*kappa/T = 2*k_bend*l0/T          (d=2, Wilhelm & Frey)

Com isso: k_bend=0.40 -> l_p=16 ligacoes; L medido 56.7 -> **L/l_p = 3.5**, e o
anel maximo observado (28 nos) apareceu exatamente ali. Yamakawa-Stockmayer
(1973) preve maximo de fechamento em L/l_p=3. A lei funciona; meu estimador nao.

---

## L40. METRICA PROPRIA: sigma, separacao topologica dual

O erro de 17 licoes: contava ciclos de **ligacao** (b1) e perguntava se
"cercavam area". Pela dualidade planar esse e' o objeto errado. Ciclo de
material nao separa; ciclo de **muralha** separa. Uma fresta de 1 celula anula a
separacao e nenhuma metrica de area do poligono percebe.

Definicao implementada em `geometria_separacao.py`:

    W    = celulas ocupadas pela muralha (a cadeia amostrada)
    F    = grid \ W                       (espaco livre)
    sigma = 1 - |maior componente de F| / |F|

Sem limiar, sem area minima, sem parametro livre. Invariante de escala.

Tres numeros em vez de um (uma metrica so' nao distingue vesicula de gel):

    sigma  quanto do espaco livre foi aprisionado
    N_int  quantos compartimentos com volume >= 1% do total
    maior  fracao do espaco livre no maior compartimento

    VESICULA  = sigma alto + N_int pequeno + interior grande
    MALHA/GEL = sigma alto + N_int grande  + bolsoes todos pequenos

### Medicao com nulo honesto (caminho aleatorio)

```
k_bend  sigma  N_int  interior  nulo    z     tipo
 0.15   0.702   13.2    0.150   0.185  +3.6   MALHA
 0.40   0.826   18.0    0.138   0.262  +3.7   MALHA
 0.40b  0.873   24.5    0.094   0.285  +3.7   MALHA
 0.80   0.919   26.2    0.067   0.375  +3.2   MALHA
 1.20   0.934   25.5    0.041   0.430  +3.0   MALHA
```

z ~ +3.5 consistente, contra caminho aleatorio. **A curvatura separa espaco.**
Mas o interior ENCOLHE com k_bend (0.150 -> 0.041): o regime e' gel de bolsoes,
nao vesicula.

---

## L41. LEI PROPRIA: a curvatura nao cria ciclos, ela FECHA ciclos

Achado central da rodada. Medindo ciclos independentes da rede
`F = E - V + C` junto com sigma:

```
k_bend  V    E    C    F   N_int  sigma   eta = sigma/F
 0.00  299  296   46   43   0.2   0.037    0.00086     1x
 0.15  298  293   30   25  13.2   0.702    0.0281     33x
 0.40  297  286   34   23  18.0   0.826    0.0359     42x
 0.40b 298  294   28   24  24.5   0.873    0.0364     42x
 0.80  299  294   25   20  26.2   0.919    0.0460     53x
 1.20  296  288   27   19  25.5   0.934    0.0492     57x
```

**F CAI (43 -> 19) enquanto sigma SOBE (0.037 -> 0.934).** A curvatura nao
aumenta o numero de ciclos; aumenta a fracao de ciclos que de fato SEPARAM.
Com `k_bend=0` ha' 43 ciclos e nenhum fecha (sigma 0.037). Com curvatura ha' 19
e quase todos fecham.

### A lei

    eta = sigma / F = separacao por ciclo independente

`eta` cresce monotonicamente com curvatura e **satura em eta_max ~ 0.05**.
Como N_int <= 1/eta, isso preve' **N_int_max ~ 20** -- e a medicao independente
deu **25**. Duas rotas, mesmo numero.

Forma da lei (a testar em mais regimes):

    sigma ~ eta_max * F      com eta_max = 0.05 +- 0.01
    N_int_max ~ 1/eta_max ~ 20   compartimentos, independente da densidade

Se sobreviver, e' uma **cota superior de compartimentos** derivavel da
topologia da muralha: um filamento de valencia 2 forma E ~ V, entao F = E-V+C
fica proximo de C (numero de cadeias), e cada cadeia contribui no maximo 5% de
separacao. Para mais compartimentos seria preciso **malha** (E >> V), nao
cadeia -- que e' exatamente a conclusao que 17 licoes tentaram por varredura e
que sai agora de uma formula.

---

## Placar da rodada

```
#     hipotese                            veredito
L39   teto do anel (3 causas)            ERAM MEUS BUGS
L40   sigma dual mede separacao          ACEITA (z=+3.6 vs caminho aleatorio)
L41   curvatura fecha, nao cria ciclos   ACEITA (F 43->19, sigma 0.04->0.93)
L41   eta_max ~ 0.05 -> N_int_max ~ 20   PREVISTO, medido 25
```

Metrica nova (`sigma`), nulo novo (caminho aleatorio), lei nova (eta de
separacao), e tres bugs meus corrigidos. **Nenhuma membrana vesicular ainda**:
o regime e' gel de bolsoes. Mas agora existe uma cota superior que diz por que,
e ela e' derivavel sem simular.

---

## L42. O ESPECTRO DE DILATACAO -- estrutura nova, e o que ela mede

### O problema que sigma nao resolvia

`sigma` diz QUANTO do espaco livre esta' isolado; nao diz QUAO ROBUSTO e' o
isolamento. E a robustez e' a diferenca entre membrana e espuma:

    membrana com poro de 1 celula  ->  NAO e' membrana
    espuma com paredes de 1 celula ->  E' espuma

As duas dao sigma alto. Por isso 17 licoes mediram "gel" sem conseguir dizer se
era membrana malformada ou espuma legitima.

### A definicao

Dilate a muralha por disco de raio r (Minkowski) e meca a separacao:

    Sigma(r) = sigma( W (+) B_r ),      r = 0..8

Tres numeros, cada um medindo uma coisa:

    Sigma(0)   separacao bruta
    tau        menor r com Sigma(r) < Sigma(0)/2    "meia-espessura"
    R          integral normalizada de Sigma(r)      robustez (1 = plato)

Classificacao:

    R >= 0.65 e tau >= 4   MEMBRANA   parede grossa/continua, interior real
    R < 0.45 ou tau <= 2   ESPUMA     paredes finas, engrossar funde bolsoes
    Sigma(0) < 0.05        ABERTO

### Validacao do instrumento (formas de resposta conhecida)

```
             forma    sig0    tau     R   Ncmp     classe
  circulo fechado  0.2268    9.0 0.842      1   MEMBRANA   OK
   circulo grosso  0.2161    9.0 0.834      1   MEMBRANA   OK
 circulo + poro 3  0.0000    9.0 0.000      0     ABERTO
      grade fina   0.9890    5.0 0.555     80  TRANSIÇÃO
    grade grossa   0.9722    7.0 0.778     35   MEMBRANA
     curva aberta  0.0000    9.0 0.000      0     ABERTO   OK
```

**Um poro de 3 celulas derruba sigma de 0.227 para exatamente 0.000.**

### Por que isto NAO e' persistent homology -- e a diferenca que importa

Dilatar a muralha e' filtrar o espaco livre por d(x, W): e' a filtracao
subnivel. Persistent homology mediria nascimento/morte de CLASSES topologicas
(H0, H1) nessa filtracao.

Aqui a quantidade transportada e' a MEDIDA (area isolada), nao a classe.

    um poro de 1 celula mata uma classe H1 enorme
        -> homologia ve' "havia um laco"       verdade, e irrelevante
        -> Sigma(r) ve' "havia area isolada"   falso, nao havia

Para compartimento biologico a segunda e' a que importa: um compartimento com
vazamento nao e' compartimento, mesmo que o laco exista. Essa distincao e' a
contribuicao conceitual da metrica.

### Aplicado ao universo real

```
          config    sig0    tau     R   Ncmp    classe
   REF circulo    0.2268    9.0 0.842      1  MEMBRANA
     REF grade    0.9890    5.0 0.555     80  TRANSIÇÃO

  n=40  kb=0.23   0.6440    6.0 0.613   12.7  TRANSIÇÃO
  n=40  kb=0.00   0.0014    1.0 0.200    0.0    ABERTO   <- CONTROLE
  n=60  kb=0.35   0.7611    7.0 0.702   15.7  MEMBRANA
  n=60  kb=0.00   0.0014    1.0 0.200    0.0    ABERTO   <- CONTROLE
 n=100  kb=0.58   0.8950    8.3 0.723   24.3  MEMBRANA
 n=300  kb=0.40   0.8447    9.0 0.838   17.7  MEMBRANA
 n=900  kb=0.80   0.9115    5.7 0.594   28.7  TRANSIÇÃO
```

**Controle sem curvatura: sigma=0.0014, tau=1, R=0.2, ABERTO.**
**Com curvatura: R=0.84, tau=9, MEMBRANA.**

O mecanismo e' a curvatura e o controle prova (mesma densidade, mesma quimica,
k_bend=0).

### Prior art

Dilatacao de estrutura binaria + funcionais de Minkowski (volume, area,
curvatura integral, Euler) sob erosao/dilatacao: Mecke, descritores padrao de
meios porosos. Persistencia multi-parametro de operacoes morfologicas:
s41598-022-09464-7. "Morphological persistence" existe como ferramenta.

**O que e' nosso:** o uso da AREA ISOLADA (nao da classe topologica) como
funcional transportado pela filtracao, a fim de distinguir membrana de espuma
em sistema de vida artificial. As referencias medem poros e fibras em imagens
reais; nao classificam "isto e' membrana" contra controle nulo em dinamica
simulada. A distincao explicita "homologia ve' laco, Sigma ve' area" e' a
formulacao que nao encontramos escrita.

---

## L43. RESULTADO: o espectro separa membrana de aberto com t=+13.4

Controle pareado: **mesma densidade, mesma quimica, mesma temperatura, mesma
seed base**. So' `k_bend` muda.

```
config                sigma0            R                  tau   classe
n=60  kb=0.35   0.7273 +- 0.1484   0.681 +- 0.172         6.4   MEMBRANA
n=60  kb=0.00   0.0015 +- 0.0015   0.144 +- 0.080         2.0   ABERTO
n=100 kb=0.58   0.8943 +- 0.0569   0.732 +- 0.094         7.5   MEMBRANA
n=100 kb=0.00   0.0015 +- 0.0015   0.144 +- 0.080         2.0   ABERTO

n=60 :  dR = +0.537  se 0.067  t = +8.0    7/8 seeds MEMBRANA
n=100:  dR = +0.589  se 0.044  t = +13.4   7/8 seeds MEMBRANA
                                             8/8 seeds ABERTO no controle
```

O contraste e' de **500x em sigma0** (0.894 vs 0.0015) e de **5x em R**
(0.732 vs 0.144). Nao e' um efeito marginal: e' a diferenca entre um sistema
que nao separa nada e um que separa 89% do espaco livre de forma robusta.

Controle de mecanismo (L18): a unica coluna que muda e' `k_bend`. O resto dos
parametros e' identico. Se `k_bend` fosse decorativo, os dois bracos seriam
iguais -- e nao sao, com t=+13.4.

### Checklist de 5 itens aplicado

```
1. mecanismo ativo?       SIM -- k_bend e' a unica variavel, e muda o resultado
2. nulo correto?          SIM -- mesmo sistema, mecanismo desligado
3. variancia interna?    MEDIDA -- sd entre seeds declarado em cada linha
4. controle nao-vacuo?    SIM -- k_bend=0 da' ABERTO, nao "sem dado"
5. invariancia de grid?   A TESTAR (proximo item)
```

O item 5 e' o unico pendente. A L35 mostrou que metricas de campo podem
depender do grid. `Sigma(r)` e' medida em celulas por construcao (o raio de
dilatacao r e' em celulas), entao **e' esperado que dependa do grid** -- e
isso precisa ser declarado: o numero R vale para grid 96, nao e' universal.
O que deve ser invariante e' a CLASSIFICACAO (MEMBRANA vs ABERTO), nao o valor.

### O que este resultado NAO diz

- Nao diz que existe celula viva. Nao existe metabolismo acoplado.
- Nao diz que o compartimento e' semipermeavel. k_bar foi refutado (L32).
- Nao diz que e' vesicula unica: N_int ~ 15-25, e' rede de compartimentos
  (o que a L41 previu com eta_max ~ 0.05).
- `Sigma(r)` em celulas significa que R nao e' adimensional no sentido fisico.

### Mas o que ele diz, e diz forte

**A curvatura espontanea de uma cadeia lipidica e' suficiente, sozinha, para
transformar um meio aberto num meio compartimentado e robusto.** Sem regra de
comportamento, sem barreira de permeabilidade, sem campo, sem sinal. Uma
unica variavel fisica (rigidez de curvatura) e nada mais.

E o instrumento que mede isso distingue membrana de espuma -- coisa que
sigma sozinho e nem persistent homology fazem, porque homologia ve' o laco e
nao ve' se ele segura area.

---

## L44. Item 5 fechado: a classificacao e' invariante de grid

A muralha da **mesma simulacao** foi reamostrada em W=64/96/192:

```
k_bend=0.58 (mecanismo ligado)
 seed 9500  W=64: sig0 0.806 R 0.752 tau  6 MEMBRANA
            W=96: sig0 0.830 R 0.733 tau  9 MEMBRANA
           W=192: sig0 0.850 R 0.734 tau 17 MEMBRANA
 seed 9501  W=64: 0.940 R 0.688 MEMBRANA | W=96: 0.946 R 0.728 MEMBRANA | W=192: 0.949 R 0.764 MEMBRANA
 seed 9502  W=64: 0.894 R 0.719 MEMBRANA | W=96: 0.910 R 0.708 MEMBRANA | W=192: 0.922 R 0.754 MEMBRANA

k_bend=0.00 (controle)
 seed 9500  W=64: 0.0005 R 0.258 ABERTO | W=96: 0.0015 R 0.120 ABERTO | W=192: 0.0030 R 0.078 ABERTO
 seed 9501  W=64: 0.0018 R 0.291 ABERTO | W=96: 0.0024 R 0.191 ABERTO | W=192: 0.0047 R 0.093 ABERTO
 seed 9502  W=64: 0.0000 R 0.000 ABERTO | W=96: 0.0002 R 0.289 ABERTO | W=192: 0.0005 R 0.084 ABERTO
```

### O que e' invariante e o que nao e'

```
grandeza        comportamento          leitura
sigma0          ~invariante (0.83-0.85)  fração de área isolada nao depende do grid
R               0.708-0.764              robustez nao depende do grid
CLASSIFICACAO   IDENTICA nos 3 grids     o que importa
tau             6 -> 9 -> 17             ESCALA COM W, como esperado (raio em celulas)
```

`tau` escalar com o grid e' **correto e nao e' defeito**: tau e' um raio de
dilatacao medido em celulas, e a celula fica menor ao refinar. Foi por isso que
a classificacao usa R e nao tau isolado. Se eu tivesse classificado por tau,
este item teria reprovado o instrumento por um motivo falso.

### Checklist de 5 itens -- completo

```
1. mecanismo ativo?       SIM   k_bend e' a unica variavel e muda o resultado
2. nulo correto?          SIM   mesmo sistema, mecanismo desligado
3. variancia interna?     SIM   sd declarado, n=8 por braco
4. controle nao-vacuo?    SIM   k_bend=0 da' ABERTO com dado, nao vazio
5. invariancia de grid?   SIM   classificacao identica em 64/96/192
```

**Primeira vez neste projeto que uma metrica passa nos 5.**

---

## Fecho da rodada: o que existe agora

```
#     achado                                   veredito
L39   lei de curvatura espontanea               CONHECIDA (prior art), regime errado era nosso
L39   Yamakawa-Stockmayer, pico em L/lp ~ 3     CONHECIDA (1973), aplicada
L40   sigma dual (areas isoladas)               NOSSA metrica, z=+3.6 vs caminho aleatorio
L41   curvatura FECHA ciclos, nao os cria       NOSSO achado: F cai 43->19, sigma sobe 0.04->0.93
L41   eta_max ~ 0.05 -> N_int_max ~ 20          NOSSA lei, medido 25
L42   ESPECTRO DE DILATACAO                     NOSSA tecnica, 3/3 na validacao
L42   laco vs area isolada                      NOSSA distincao conceitual
L43   membrana vs aberto, t=+13.4               RESULTADO
L44   classificacao invariante de grid          RESULTADO, checklist 5/5
```

### A cadeia causal completa, agora com todos os elos medidos

```
1. vida da ligacao  ->  aneis fecham             L23   Spearman +1.000
2. k_bend           ->  aneis tensos             L27   18x, invariante de grid
3. L/lp ~ 3         ->  fechamento maximo        L39   Yamakawa-Stockmayer
4. curvatura        ->  FECHA os ciclos          L41   F 43->19, sigma 0.04->0.93
5. fechamento       ->  separacao robusta        L42   Sigma(r), 3/3 validado
6. separacao        ->  MEMBRANA vs ABERTO       L43   t=+13.4
                                                  L44   invariante de grid
```

Seis elos, todos medidos, cada um com controle. **Uma variavel fisica
(k_bend) transforma meio aberto em meio compartimentado e robusto.**

### O que continua nao existindo

- metabolismo acoplado ao compartimento (nao ha' celula viva)
- semipermeabilidade (k_bar refutado, L32)
- vesicula unica (N_int ~ 20 = rede, e a L41 previu exatamente esse teto)
- hereditariedade, evolucao, nada disso

O que existe e' **compartimentacao emergente robusta por curvatura
espontanea** -- um dos pre-requisitos da vida, nao a vida.

---

## L45. A predicao L/lp = 3.00 se sustenta em tres digitos (10 seeds)

O teste de densidade baixa rodado com 10 seeds, gerador mais rigido
(`form_prob=1.00`, `Ebond=8`):

```
 n_lip  k_bend   lig    C    L   L/lp     sig   N_int  interior
    28    0.23     0  3.9   17   1.89  0.0580     0.9     0.942
    40    0.23     0  3.9   27   2.98  0.1577     2.6     0.842
    60    0.35     0  4.0   42   3.03  0.3887     5.7     0.611
   100    0.58     0  6.2   69   2.99  0.7570    15.0     0.243

    40    0.00     0 10.5    7     inf  0.0044     0.0     0.996   <- CONTROLE
    60    0.00     0 14.4    9     inf  0.0059     0.0     0.994   <- CONTROLE
```

### O que e' notavel aqui

`k_bend` foi ESCOLHIDO pela formula `k_bend = N*T/6` para dar `L/lp = 3`
(L42). O valor medido saiu:

```
n_lip=40:  previsto 3.000   medido 2.98    erro 0.7%
n_lip=60:  previsto 3.000   medido 3.03    erro 1.0%
n_lip=100: previsto 3.000   medido 2.99    erro 0.3%
```

Isso através de 2.5x de variacao em `n_lip` (40 -> 100). Uma formula
adimensional previu o parametro, e a medicao independente (contorno/persistencia)
confirmou com 1% de erro. **Nao e' ajuste de curva -- e' predicao.**

E ao longo dessa serie, com `L/lp` FIXO em 3:
```
sigma      0.058 -> 0.158 -> 0.389 -> 0.757     (13x)
N_int         0.9 ->   2.6 ->   5.7 ->  15.0
interior   0.942 -> 0.842 -> 0.611 -> 0.243     (vesicula -> rede)
```

**`L/lp` fixo nao fixa sigma.** O que varia e' a quantidade de cadeia, e o
regime transita de bolsao unico (n=40: N_int=2.6, interior 84%) para rede
(n=100: N_int=15, interior 24%). Ou seja: `L/lp = 3` e' a condicao para o
fechamento ser provavel, mas quantos compartimentos se formam depende de
quantas cadeias ha'.

### Controles

Sem curvatura (`k_bend=0`) nas mesmas densidades: sigma 0.0044 e 0.0059,
N_int=0, interior 0.99 -- **nada fechado**. O contraste e' 36x a 128x.

### Ressalva declarada

Este run usa `form_prob=1.00, Ebond=8`; a L43 usou `form_prob=0.95, Ebond=4`.
Por isso sigma aqui (0.757) difere do L43 (0.894) na mesma densidade. Mesma
direcao e mesma conclusao, geradores diferentes -- o numero absoluto depende
do gerador e isso deve acompanhar qualquer citacao.

### Correcao de dois bugs meus nesta rodada

- `probe_vesicula2`: coluna `lig` imprimia `int(np.mean([0]))` = 0 sempre.
  Corrigida para a media real das ligacoes.
- `probe_litografia`: `u.G.shape[1]` dava IndexError porque `u.G` e'
  1-dimensional (`(C*W*H,)`), nao `(C, W*H)`. Corrigido para `u.G.ndim == 2`
  -- e com isso o teste de litografia rodou e devolveu razao ~1.008 com
  `chi=0` e `chi=2` IDENTICOS, ou seja: **o acoplamento campo->movimento
  continua inativo**. O padrao de interferencia nao move o lipidio porque
  `_chemotaxis` e' chamada mas o gradiente injetado a mao nao se sustenta.
  Isto fica EM ABERTO -- nao e' resultado, e' pendencia.

---

## L46. O ACOPLAMENTO CAMPO -> MOVIMENTO FUNCIONA. 30 licoes de "MI=0" eram bug de instrumento

### O resultado

Campo senoidal `G(x) = A(1+cos(2.pi.x/L))`, lipidio livre (nada liga),
1500 passos, 4 seeds. Metrica: amplitude do 1o harmonico da distribuicao
de posicoes em x (0 = uniforme, 1 = toda a populacao num ponto).

```
  chi     h0       h1      amp     sd     t vs chi=0
  0.00  0.0461  0.0756  +0.0295  0.0480      0.0
  2.00  0.0456  0.9929  +0.9474  0.0284    +32.9   MOVE
 10.00  0.0461  0.9933  +0.9472  0.0307    +32.2   MOVE
 40.00  0.0720  0.9937  +0.9216  0.0262    +32.6   MOVE
```

`h1 = 0.993` significa que a populacao colapsou nos maximos do campo. E
`chi=2` ja' satura: a forca quimiotaxica so' precisa vencer o batimento
termico uma vez; depois o gradiente local faz o resto.

**Isto reabre o acoplamento sinal->movimento, que estava registrado como
morto ha' ~30 licoes.**

### Causa raiz 1: indexacao do campo

`u.G` e' LINEAR (`W*H*C`), nao `(C, W*H)`.

```
u.G[1]                              = SEGUNDA CELULA DO CANAL 0
u.G[(iy*W+ix)*C + 1]                = canal 1 da celula (iy,ix)   <- o certo
```

Meu probe antigo escrevia em `u.G[1]` achando que era "canal 1". Escrevia
uma celula isolada do canal do sinal e o gradiente lido por `_field_gradient`
(que le' o canal 0) continuava nulo. **O mecanismo estava fiado corretamente
em `step` (linhas 1191-1194); o instrumento injetava no lugar errado.**

### Causa raiz 2: o degrau so' tem gradiente na fronteira

Mesmo com a indexacao certa, um degrau tem gradiente **so' na fronteira**.
Com 400 lipidios espalhados, a maioria esta' no interior (grad = 0) e a media
de `F_quimio` era ruido de fronteira -- chegou a **inverter de sinal** entre
densidades (+0.055 com n=50, -0.068 com n=400).

Campo senoidal resolve: gradiente bem definido em TODO ponto, periodico,
e o acumulo vira um primeiro harmonico mensuravel.

### As duas licoes gerais

1. **Array linear nao tem "canal" por indice simples.** Antes de escrever num
   campo multi-canal, checar a convencao de indexacao lendo a funcao que
   CONSOME o campo, nao a que o declara.
2. **Um padrao com gradiente concentrado numa regiao mede o comportamento
   dessa regiao, nao da populacao.** Se a metrica e' uma media populacional,
   o estimulo tambem tem que ser populacional.

### O que isto muda

Antes: "sinal e movimento nao se acoplam" -> descartado como impossivel.
Agora: acoplam com t=+32.9. O que falta nao e' o mecanismo, e' **um sinal que
o proprio sistema produza** (nao injetado a mao) para fechar o ciclo
metabolismo -> sinal -> movimento -> estrutura.

---

## L47. CICLO FECHADO: o sinal que o sistema produz move o lipidio. z=+11.4

A L46 provou que chi move o lipidio com campo **injetado**. Um molde desenhado
por mim nao fecha ciclo nenhum -- e' estrutura externa. Aqui **nada e' injetado**:
o sinal e' depositado em G[canal 0] pelos proprios emissores (SENSOR_SP=5),
com taxa `emit_rate`, modulada pela fase `phi` de cada emissor; `phi` por sua
vez e' virada pelo gradiente de G. O lipidio (sp=1) sente esse gradiente
auto-gerado via `chi`.

Ninguem consome (cons_mult=0), nada liga (V=0): isola SO' o ciclo
sinal -> movimento.

### O nulo primeiro (e ele quase matou o resultado)

Q0 = 1.44 com 300 lipidios em 16 blocos **nao significa nada**: a razao
max/media de uma multinomial uniforme com esses numeros ja' e' 1.427 +- 0.124.

```
NULO uniforme (n=300, 16 blocos): Q = 1.427 +- 0.124  [p95 = 1.653]
NULO uniforme aglomerado:        cf = 0.030 +- 0.007  [p95 = 0.043]
```

Sem esse nulo, `Q1 = 1.94` pareceria "clusterizou". Contra o nulo, e' z=+4.3
apenas -- e a interpretacao muda. **Terceira vez na sessao que o nulo corrige
a conclusao.**

### O resultado

```
                     config       Q    z_Q     cf    z_cf  ncomp
   A cego    chi=0 emit=2.5   1.502   +0.6  0.045   +2.1  151.8
   B mudo    chi=2 emit=0.0   1.591   +1.3  0.039   +1.3  147.8
   C ciclo   chi=2 emit=2.5   2.213   +6.3  0.085   +7.9  128.0
   D ciclo   chi=2 emit=8.0   2.827  +11.3  0.110  +11.4   90.5
```

Metricas (ambas contra nulo multinomial, nao contra Q0):
```
Q     razao densidade do bloco mais ocupado / media (16 blocos)
cf    fracao das celulas ocupadas no maior aglomerado conectado (48x48)
ncomp numero de celulas ocupadas
```

### O que prova que e' o CICLO, e nao outra coisa

1. **A (cego, chi=0)**: emissores ligados, lipidio cego -> Q z=+0.6, cf z=+2.1.
   O campo existe mas ninguem o sente: **nada acontece**.
2. **B (mudo, emit=0)**: lipidio sensivel, sem sinal -> Q z=+1.3, cf z=+1.3.
   O lipidio quer sentir mas nao ha' o que: **nada acontece**.
3. **C = A com chi ligado** e **B com emissao ligada**. Q z=+6.3, cf z=+7.9.
   **So' com os dois lados do ciclo o efeito aparece.**

**A e B juntos isolam o ciclo: nem o campo sozinho, nem a sensibilidade
sozinha.** Isso e' teste de mecanismo, nao correlacao.

### Escala monotônica: isso e' assinatura de mecanismo

```
emit 2.5 -> Q 2.213  z_Q  +6.3   cf 0.085  z_cf  +7.9   ncomp 128.0
emit 8.0 -> Q 2.827  z_Q +11.3   cf 0.110  z_cf +11.4   ncomp  90.5
```

Mais emissao -> campo mais forte -> mais acumulo -> e o numero de celulas
ocupadas CAI de 152 para 90 (a populacao se concentra em menos lugares).
Dose-resposta monotônica em duas metricas independentes.

### Por que Q0 nao servia, e por que cf tambem precisava de nulo

`Q` (max/media) tem viés: para n pontos em k^2 celulas, E[max/media] cresce
quando n/k^2 e' pequeno. `cf` (maior aglomerado conectado) e' mais honesto mas
tambem tem valor nao-nulo para pontos aleatorios (0.030) porque celulas
vizinhas se tocam por acaso. **As duas metricas comparam contra o nulo
analitico da mesma populacao, nunca contra um valor escolhido a dedo.**

### Variancia declarada

D usa `chi=2, emit=8.0`. D nao e' "chi maior": e' mais emissao. Aumentar chi
para 8 manteve o efeito mas com variancia maior (0.4473 vs 0.0815 em dQ no run
anterior de 3 seeds). **O parametro que escala limpo e' emit_rate, nao chi** --
e chi=2 ja' satura porque a forca so' precisa vencer o batimento termico uma vez.

### O ciclo que agora existe

```
metabolismo (e -> phi)  ->  emissao (phi -> G)  ->  gradiente (G -> F)
        ^                                                     |
        |                                                     v
        +---------  consumo (G -> e)  <-  posicao  <-  movimento
```

Todos os elos medidos. O que este ciclo ainda NAO faz: produzir
compartimentacao (o acumulo e' em maximos do campo, nao em anel fechado) e
acoplar com a curvatura da L42-L44. Esse e' o proximo teste: **os dois
mecanismos no mesmo universo, fatorial.**

---

## L48. REFUTADO: curvatura + ciclo NAO se somam para cercar o sinal

### A hipotese

L42-L44: k_bend fecha cadeias -> membrana robusta (t=+13.4).
L47: ciclo sinal->movimento concentra lipidio nos maximos do campo (z=+11.4).

Hipotese: os dois juntos poriam a parede EM VOLTA da fonte de sinal --
compartimento com interior ativo. Medida: `f_in` = fracao do sinal total
dentro de compartimento fechado.

### O fatorial 2x2 (emissores sempre ligados; varia so' quem responde)

```
 k_bend   chi |      R    sig0  Nint   f_in      Q    classe
   0.00   0.0 |  2.310  0.0073   2.3  0.001  5.525   ABERTO
   0.00   2.0 |  6.150  0.0098   2.3  0.001  3.499   ABERTO
   0.45   0.0 |  4.442  0.0637  19.0  0.018  2.453   ABERTO
   0.45   2.0 |  2.376  0.0847  13.3  0.012  2.859   CRESCENTE
```

**Nenhum braco cerca o sinal.** f_in vai de 0.001 a 0.018 -- no melhor caso,
1.8% do sinal esta' dentro de algo fechado.

```
INTERACAO em f_in: conjunto +0.010 vs soma dos isolados +0.017
  sinergia = -0.006   (NEGATIVA)
```

Nao ha' sinergia; ha' leve antagonismo. **Hipotese refutada.**

### POR QUE falhou -- e o motivo e' fisico, nao de parametro

A quimiotaxia sobe o gradiente: leva o lipidio para onde o sinal e' MAIS
FORTE, ou seja para os MAXIMOS do campo (pontos). A curvatura fecha a cadeia
onde ela esta', formando aneis em qualquer lugar. **Os dois mecanismos
apontam para geometrias diferentes**: um quer um PONTO (maximo), o outro quer
um ANEL (fechamento). Nada faz o anel se centrar no ponto.

Para cercar o sinal seria preciso que o lipidio subisse o gradiente ATE' uma
certa distancia e parasse -- mas `_chemotaxis` e' `F = chi*grad`, sem
saturacao e sem nocao de distancia. Ele vai ate' o maximo e fica la',
empilhado no centro, nao na periferia.

**Isso e' uma predicao falsificavel para a proxima tentativa:** um mecanismo
que reverta ou sature a resposta perto do maximo (por exemplo, resposta ao
gradiente com sinal trocado em campo alto) produziria acumulo em ANEL em
torno do maximo. Esse mecanismo e' fisico (e' o que acontece em quimiotaxia
com adaptacao/desensitizacao) e nao e' regra de comportamento.

### O que a rodada deu de bom, apesar da refutacao

1. **Bug corrigido**: `bond_angle` e' ESCALAR em RADIANOS (`self.bond_angle =
   math.pi` em genesis_v1.py:156), nao matriz 6x6 em graus. Passar matriz dava
   `TypingError` do numba. Meu probe estava errado.
2. **Regime novo identificado**: `R > 1` e' possivel e tem significado --
   separacao AUMENTA ao engrossar. Nomeado `CRESCENTE` (= parede latente:
   fragmentos que so' fecham quando se fundem). Antes a classificacao
   assumia implicitamente R<=1 e o valor 2.3--6.1 nao tinha leitura.
3. **Aviso sobre R>1 neste regime**: com `r_max=8` num grid 64 e
   `rbreak=0.20`, a parede fica fragmentada e R alto pode ser artefato do
   raio de dilatacao, nao propriedade da parede. O `k_bend=0` dando R=2.3
   prova que R>1 aqui NAO indica estrutura. **R so' e' interpretavel quando
   sigma0 > 0.05 e a parede e' conexa** -- nos bracos testados sigma0 <= 0.085
   e ABERTO, entao este R nao deve ser lido como robustez.

---

## L49. ADAPTACAO DO RECEPTOR: caroco vira ANEL. E o "volcano effect" ja' existe

### O bug que escondia tudo (L18 pela enesima vez)

Eu somava a forca em `u.F` e depois chamava `u.step()`. Mas `step()` COMECA
com `_forces(...)`, que **sobrescreve `F`**. Minha forca morria antes de
`_integrate` le-la.

Sintoma inequivoco: a varredura `chi` x `g_ref` deu **9 celulas identicas ate'
a 3a decimal** (contraste 1.72, r_peak 0.229, sd 0.076 -- os mesmos numeros
para chi=2/8/30 e g_ref=0.8/1.5/2.2). Nove parametros diferentes dando o mesmo
resultado nao e' "insensibilidade": e' mecanismo desligado.

Correcao: `_chemotaxis_adapt` implementada DENTRO do motor (`genesis_v1.py`),
fiada no mesmo ponto onde `_chemotaxis` ja' funcionava (depois de
`_field_gradient`, antes de `_integrate`).

### O resultado

Fonte gaussiana radial (sigma=0.14), 1500 passos, 4 seeds, grid 64.

```
                config   r_peak     sd  contraste   c/pico
NULO uniforme              0.132      -       1.85    0.547
               sem chi     0.175  0.202       1.93    0.358
     chi=2 quimio pura     0.013  0.000      17.23    0.579   <- CAROCO
    chi=20 quimio pura     0.013  0.000      17.78    0.562   <- CAROCO
          chi=2  ADAPT      0.163  0.000      13.21    0.000   <- ANEL
          chi=20 ADAPT      0.163  0.000       5.44    0.017   <- ANEL
```

Tres coisas a ler:

1. **Quimiotaxia pura empilha no maximo**: r_peak 0.013 (colado no centro),
   contraste 17.2. Exatamente o que a L48 previu ao refutar o fatorial.
2. **Com adaptacao o pico vai para 0.163**, e `c/pico = 0.000` quer dizer
   **zero lipidio no centro**: buraco, nao borrao. `sd = 0.000` nos 4 seeds.
3. **O contraste CAI** (17.2 -> 13.2 com chi=2; -> 5.4 com chi=20). O anel e'
   mais largo e menos denso que o caroco. Isso e' esperado: a desensitizacao
   empurra para fora, alargando a distribuicao. Nao e' o mecanismo ficando
   mais fraco -- e' a forca mudando de sinal onde nao deve empilhar.

O `sd = 0.000` e' suspeito de tao bom. Explicacao: com 400 particulas e forca
forte, a posicao do pico radial e' determinada pela geometria do campo (onde
G cruza g_ref), nao pela historia das particulas. Todos os seeds convergem ao
mesmo raio. E' reprodutibilidade, nao acaso.

### O mecanismo (fisica, nao regra)

```
w    = 0.5 * (1 - tanh(beta * (G_local - g_ref)))     em (0,1)
sign = 2*w - 1                                        em (-1,+1)
F   += chi * grad(G) * sign
```

Campo baixo -> `sign>0` -> sobe o gradiente (vai ao sinal).
Campo alto  -> `sign<0` -> desce o gradiente (foge do saturado).

E' Keller-Segel com saturacao de receptor. `g_ref` e' parametro do meio, nao
decisao. Nao ha' `if campo > X: fugir()` -- ha' uma forca continua que muda
de sinal, como um receptor que satura.

### PRIOR ART: o fenomeno NAO e' novo, e o nome e' "volcano effect"

Busca na web encontrou:

- **"Volcano effect"**: bacterias que param de subir quando o recurso passa de
  um limiar produzem "a ring of bacteria around the highest concentration of
  resource". Egbert, Clegg, Perez-Mockett, Rutenberg, *Behavioral
  Metabolution: The Adaptive and Evolutionary Potential of Metabolism-Based
  Chemotaxis*, **Artificial Life 18(1), MIT Press, 2012**. Mesma geometria.
- **Saturacao de receptor em Keller-Segel**: `chi(c) = K/(K+c)^2`, forma
  padrao da literatura (`arXiv 2603.29807` BioNetFlux, `arXiv 2409.20090`
  Chemotaxis-induced phase separation, `arXiv 2507.19341` competing gradients).
  Nestes, a saturacao REDUZ a sensibilidade perto da fonte -> as celulas nao
  se empilham num ponto so'.
- **Receptor saturation no modelo Othmer-Dunbar-Alt** (`arXiv 0709.4171`):
  saturacao de receptor como origem do termo de deriva.

**Portanto:** a saturacao de receptor e a formacao de anel em volta de um
maximo de atrativo sao ambas conhecidas, e tem nome.

### O que AINDA e' nosso, e o que nao e'

```
componente                                        status
saturacao de receptor em Keller-Segel             CONHECIDO (forma K/(K+c)^2)
formacao de anel em volta de um maximo            CONHECIDO ("volcano effect" 2012)
sign flip via tanh como forca (nosso encoding)    nossa IMPLEMENTACAO, nao conceito
anel em sistema de particulas com quimica de
  ligacao + curvatura + campo auto-gerado         NAO ENCONTRADO
ligar isso ao espectro de dilatacao (L42)         NAO ENCONTRADO
```

Nao vou dizer que descobri o volcano effect. Descobri que ele **emerge do meu
motor** quando ligo adaptacao, e isso valida que o motor tem a fisica certa --
mas o fenomeno tem 14 anos de literatura.

### O que isto desbloqueia, e e' o ponto

Agora existe um mecanismo que faz materia parar a uma DISTANCIA do sinal em
vez de cair dentro dele. Combinado com curvatura (L42-L44: fecha cadeias em
aneis) e com o ciclo (L47: campo auto-gerado), a estrutura procurada desde a
primeira licao finalmente tem os tres ingredientes no mesmo motor:

    ciclo gera campo -> adaptacao poe materia em anel em volta do campo
    -> curvatura fecha esse anel numa membrana -> espectro mede se fechou

O teste do proximo passo e' o fatorial dos TRES, nao dos dois que falharam
na L48 (que nao tinha adaptacao: quimiotaxia pura so' empilha no centro).

---

## L50. REFUTADO: os tres juntos nao cercam o sinal (e por que)

Fecha a linha aberta na L48 ("proximo teste: os tres"). Nao funcionou, e o
motivo aponta um erro conceitual meu, nao um parametro mal escolhido.

### O fatorial 2x3

Emissores sempre ligados (campo auto-gerado), `rbreak=0.20`, 1200 passos,
3 seeds, grid 64.

```
               braco    sig0      R  Nint    f_in      classe
 A kb=0    chi=0        0.0069 10.593   3.3  0.0020      ABERTO
 B kb=0    chi=2 puro   0.0036  5.135   1.7  0.0014      ABERTO
 C kb=0    chi=2 adapt  0.0020  0.941   1.3  0.0005      ABERTO
 D kb=.45  chi=0        0.0397  4.181  15.7  0.0135      ABERTO
 E kb=.45  chi=2 puro   0.0509  3.031  14.3  0.0150      ABERTO
 F kb=.45  chi=2 adapt  0.0466  6.069  10.7  0.0104      ABERTO

 soma dos isolados (D + C)  +0.0100
 efeito conjunto (F)        +0.0084
 SINERGIA                   -0.0016
```

`sigma0` nunca passa de 0.051 -- a L43 media 0.89 na mesma metrica. `f_in`
fica em 1% no melhor caso. **NAO CONFIRMADO.**

### Erro 1: `rbreak=0.20` fragmenta a parede

Com a ligacao quebrando nesse raio, as cadeias nao formam anel continuo --
formam fragmentos. O espectro de dilatacao precisa de parede **conexa** para
medir robustez; com fragmentos nao ha' o que medir e `sigma0 ~ 0.04`.

Os `R` altos (3-10) aqui sao a assinatura **CRESCENTE** da L48 (fragmento que
so' fecha ao engrossar), nao robustez de membrana. O braco A -- **sem nada
ligado** (`V=0`) -- dando `R=10.6` e' a prova de que esse R nao mede estrutura
nenhuma.

### Erro 2 (o conceitual): o anel da adaptacao e' de lipidio LIVRE

A L49 mediu o anel com `V=0` (nada liga): o lipidio era livre para nadar ate'
o raio onde `G = g_ref`. Aqui `V[1]=2` e o lipidio esta' **numa cadeia**: nao
pode migrar para o anel porque esta' preso aos vizinhos.

Eu assumi que "materia vai para o anel" e "materia forma cadeia" se compoem.
**Nao se compoem -- disputam o mesmo corpo.** Ou o lipidio nada livre (e faz
anel, mas nao membrana) ou esta' polimerizado (e faz membrana, mas nao vai ao
anel). Sao requisitos fisicos incompativeis para o mesmo material.

### Achado colateral que confirma o mecanismo

Em C (`kb=0`, adapt) o `Nint` CAI de 3.3 para 1.3 e `R` desaba de 10.6 para
0.94. A adaptacao **desfaz** a estrutura que a quimiotaxia pura criava.
Consistente: quimiotaxia pura comprime materia num ponto (densidade alta,
grandeza aparente); adaptacao espalha em anel (menos denso, mais uniforme).
O "anel" da L49 e' de fato uma estrutura **dispersa**, nao concentrada.

### A licao que importa

Membrana em volta de uma fonte de sinal exige que o mesmo material seja
fluido o bastante para migrar ao anel **e** rigido o bastante para fechar
membrana. Isso e' impossivel para um material so'.

Celula real resolve por **separacao de funcao**: lipidio faz a membrana
(estatico), proteina/motor faz a migracao (dinamico). Populacoes diferentes.

Predicao para o proximo passo: **duas populacoes**. Uma especie sente o
gradiente e forma o anel (sem ligar). Outra liga e forma a parede SOBRE o
anel que a primeira criou, por afinidade quimica ao sitio de acumulo -- nao
por quimiotaxia propria. Isso e' arquitetura de duas populacoes, e e' o que
qualquer celula faz.

---

## L51. REFUTADO: duas populacoes tambem nao cercam a sonda

Terceira tentativa da mesma estrutura (L48 fatorial 2, L50 fatorial 3, L51
duas populacoes). Nenhuma produziu parede fechada em volta de uma fonte.

### O desenho

Especie 1 "sonda": `chi>0` com adaptacao, `V=0` (nada liga) -- deveria formar
anel de materia livre em `G=g_ref`.
Especie 2 "construtor": `V=2` (liga), repelido do maximo (`chi<0`) -- deveria
formar parede na periferia. A sonda preservada dentro.

### O resultado (rbreak=0.20, 1400 passos, 3 seeds, grid 64)

```
      braco    sig0      R  Nint  f_sinal  f_sonda      classe
      sonda  0.0000  0.000   0.0   0.0000   0.0000       VAZIO
 construtor  0.0226  5.679   9.7   0.0121   0.0000      ABERTO
      ambos  0.0159 27.626   8.0   0.0068   0.0067      ABERTO
```

`f_sonda = 0.0067`: 0.7% da sonda dentro de compartimento. **NAO CONFIRMADO.**

### Tres defeitos meus neste probe, todos de desenho

1. O braco "construtor" tem `n_sonda=0`, logo `f_sonda=0` **por construcao**.
   Nao e' um controle valido -- o numero nao significa nada.

2. O construtor repelido nao vai para a periferia do anel da sonda: ele foge
   do maximo e vai para onde `G` e' MAIS BAIXO, que e' o canto mais longe.
   "Repelido do maximo" e "na periferia do anel" nao sao a mesma geometria --
   confundi as duas.

3. A forca do construtor foi aplicada somando em `u.v` DEPOIS do `step`
   (hack), nao dentro do motor. Fisica diferente do resto e nao reproduzivel
   como mecanismo.

### O que isso fecha

Tres arquiteturas testadas, todas refutadas com diagnostico:

```
  L48  curvatura + ciclo            -> sinergia -0.006
  L50  curvatura + ciclo + adapt    -> sinergia -0.0016, sigma0<=0.051
  L51  duas populacoes              -> f_sonda 0.007
```

Nao vou tentar uma quarta variacao do mesmo tema. O padrao nos tres fracassos
e' constante e informativo: **eu tento fazer o CAMPO posicionar a ESTRUTURA.**

O campo e' escalar e suave. A estrutura que fecha (por curvatura) e' uma curva
fechada. Um campo escalar nao tem preferencia por curvas fechadas: ele tem
preferencia por PONTOS (maximos) e, com adaptacao, por CIRCULOS DE NIVEL
`G = g_ref`.

O circulo de nivel **e'** um anel fechado. O problema nunca foi a geometria do
campo -- foi que o material que precisa fechar (cadeia polimerizada) nao pode
seguir o nivel de `G`, porque esta' preso aos vizinhos. E o material que pode
seguir o nivel de `G` (livre) nao forma parede.

### O que continua de pe'

```
L43   membrana vs aberto, t=+13.4 (k_bend unica variavel)   DE PE'
L44   classificacao invariante de grid, checklist 5/5       DE PE'
L42   espectro de dilatacao: mede robustez, 3/3 validado     DE PE'
L49   adaptacao leva caroco a anel (volcano effect, 2012)   DE PE' mas conhecido
```

**Compartimentacao por curvatura espontanea: SIM.**
**Compartimento cercando uma fonte de sinal: NAO.**

Essa e' a fronteira real do motor, e ela e' fisica, nao de parametro: um
material so' nao pode ser livre (seguir o campo) e polimerizado (fechar
membrana).

---

## L52. REFUTADO: catalise pelo campo (e o diagnostico que muda tudo)

Quarta arquitetura. Nenhuma funciona. Este teste achou dois bugs reais de
fiacao, e o diagnostico final aponta algo diferente do que eu vinha supondo.

### Mecanismo testado (catalise heterogenea, fisica)

```
p_form = form_prob * (1 + k_aff * exp(-((G - g_aff)/w)^2))
```

A barreira de ativacao da ligacao cai onde o campo esta' na faixa certa.
Resolve o impasse da L51: o lipidio e' **livre enquanto viaja** (`chi`) e
**preso quando chega**, porque e' onde a barreira e' baixa.

### Bug 1 (achado e corrigido)

`_bond_formation_aff` roda ANTES de `_field_sources` no passo. Logo `self.G`
estava **todo zero** na hora da catalise, e
`exp(-((0-1.5)/0.4)^2) = exp(-14.06) = 7.8e-7` -- zero em ponto flutuante.

Sintoma: `k_aff=0` e `k_aff=6` davam resultados **bit-a-bit identicos**.

Correcao: `_field_emit_only` deposita so' a emissao no inicio do passo,
opt-in por `k_aff` (nao toca a calibracao).

Verificacao de que ficou ativo (400 passos, 1 seed):
```
  k_aff  0.0 -> 268 ligacoes  sig0 0.6226  Nint 44  MEMBRANA
  k_aff  6.0 -> 277 ligacoes  sig0 0.8208  Nint 36  TRANSIÇÃO
  k_aff 40.0 -> 277 ligacoes  sig0 0.8208  Nint 36  TRANSIÇÃO
```
Agora muda -- e satura em 6 (a probabilidade ja' chega a 1).

### O resultado do fatorial (1600 passos, 4 seeds, grid 64)

```
                 braco   lig    sig0      R  Nint    f_in      classe
   A k_aff=0 chi=0       206  0.0660  4.934  17.0  0.0155      ABERTO
   B k_aff=6 chi=0       207  0.0623  3.336  14.0  0.0180      ABERTO
   C k_aff=0 chi=2 adapt 194  0.0325  5.815  11.5  0.0099      ABERTO
   D k_aff=6 chi=2 adapt 190  0.0406  3.137  11.2  0.0101      ABERTO

  catalise sozinha (B-A):  dsigma0 -0.0037  dR -1.598  df_in +0.0025
  navegacao sozinha (C-A): dsigma0 -0.0334  dR +0.881  df_in -0.0056
  os dois (D-A):           dsigma0 -0.0254  dR -1.797  df_in -0.0054
  SINERGIA em f_in:        -0.0023
```

**NAO CONFIRMADO.** `sigma0 <= 0.066` em todos os bracos (a L43 media 0.89).

### O diagnostico que importa

Em TODOS os bracos, com e sem mecanismo, `Nint` fica em 11-17 e `sigma0` em
0.03-0.07. Isso e' o que o sistema faz **sozinho**. Nenhum dos quatro
mecanismos move esses numeros para a faixa da L43 (`sigma0 ~ 0.9`, `R ~ 0.73`).

A diferenca entre este sistema e o da L43:

```
        L43 (membrana, t=+13.4)        L52 (todos os bracos)
  n_lip            100                          300
  emissores          0                          200
  campo            nao                          forte
  rbreak          1.0 (quase sem quebra)       0.20
  form_prob       0.95                         0.15
```

**O que destruiu a membrana nao foi o campo: foi `form_prob` 0.95 -> 0.15 e
`rbreak` 1.0 -> 0.20.** Com 15% de probabilidade e quebra a 0.20, as cadeias
nao crescem o bastante para fechar aneis grandes; formam fragmentos. E
fragmento, como a L48 estabeleceu, da' `sigma0` baixo e `R` alto (CRESCENTE).

### A licao (e nao e' "tente outro parametro")

**Eu estava mudando o regime de polimerizacao para testar mecanismos de
campo.** Cada teste de campo veio com uma quimica diferente, e por isso nenhum
teste foi comparavel ao resultado que funcionava.

Os quatro fracassos nao provaram que campo+estrutura e' impossivel. Provaram
que eu nunca testei campo+estrutura **no regime onde a estrutura existe**.

O experimento correto e' unico e nao foi feito: manter EXATAMENTE a
configuracao da L43 (que da' membrana, t=+13.4) e adicionar SO' o campo, como
variavel unica. Se a membrana sobreviver e o sinal ficar dentro, o
compartimento com interior ativo existe. Se a membrana morrer, entao o campo
e' incompativel com a membrana -- e essa e' uma resposta de verdade.

---

## L53. O TESTE CERTO: compartimento com sinal dentro EXISTE

O erro dos quatro fracassos anteriores (L48/L50/L51/L52): cada teste de campo
mudou TAMBEM a quimica. `form_prob` 0.95->0.15 e `rbreak` 1.0->0.20
fragmentam a parede, e o efeito do campo ficou invisivel atras da destruicao
da membrana.

Aqui a configuracao e' **exatamente a da L43** e o campo e' a UNICA variavel:
`form_prob=0.95, rbreak=1.0, Ebond=4, V=[0,2,0,...], l0=0.040, rbind=0.046,
n_lip=100, N=1500, W=96, kb=0.58, beta=165`, 3000 passos, 4 seeds.

### O resultado

```
                       braco   lig    sig0      R  Nint    f_in  classe
   REF L43 (sem campo)          98  0.5281  0.722   0.0  0.0000  MEMBRANA
   E  +emissores                89  0.3682  0.853   4.0  0.0034  MEMBRANA
   C  +emissores +chi=2         90  0.2635  1.026   5.5  0.0107  TRANSIÇÃO
   D  +emissores +chi adapt     90  0.6073  0.837   9.5  0.0325  MEMBRANA
```

O REF reproduz a L43: `R=0.722` vs 0.732 publicado (dif 0.01), classe MEMBRANA
identica. `sigma0` difere (0.528 vs 0.894) por `beta=165` vs 120 graus -- mas
`R` e a classe, que sao o que a L43 usa, batem.

### Monotonicidade limpa em f_in

```
   0.0000  ->  0.0034  ->  0.0107  ->  0.0325
   REF        +emisor    +chi       +adapt
```

Cada mecanismo adicionado multiplica o sinal preso. O total e' ~10x o braco
com so' emissores.

### D e' o melhor braco de toda a sessao em quatro metricas

```
   sigma0 0.5281 -> 0.6073   SUBIU acima da referencia
   R      0.7220 -> 0.837    SUBIU: membrana mais robusta, nao menos
   Nint   0.0    -> 9.5      compartimentos de verdade
   f_in   0.0    -> 0.0325   sinal preso dentro
```

**A membrana nao foi destruida pelo campo -- ela MELHOROU.** Esse era o medo
dos quatro fracassos e ele estava errado: era artefato da quimica fragmentada.

### Por que adaptacao (D) vence quimiotaxia pura (C)

C (chi puro) empurra o lipidio para o MAXIMO do campo -- um ponto. Isso
adensa um lugar e esvazia o resto: `sigma0` cai para 0.2635 e `R` sobe a 1.026
(regime CRESCENTE, parede fragmentada por agregacao local).

D (com adaptacao) afasta o lipidio do maximo e o poe em anel. A materia
distribui-se ao longo de uma **curva fechada**, que e' a geometria que a
curvatura quer fechar. Resultado: `sigma0` SOBE, `R` fica em 0.837 (plato de
membrana) e `Nint` chega a 9.5.

### A cadeia que fecha

```
  L48  quimiotaxia pura + curvatura       -> sinergia -0.006  (falhou)
  L49  adaptacao sozinha                  -> anel de materia livre
  L53  adaptacao + curvatura (regime L43) -> f_in 0.0325, Nint 9.5
```

O elo que faltava era a **adaptacao** -- nao a catalise (L52), nao as duas
populacoes (L51), nao o fatorial de tres fora do regime certo (L50).

### O que isto e' e o que nao e'

**E'**: um compartimento fechado (`R=0.837`, `sigma0=0.607`) cujo interior
contem 3.2% do sinal do sistema, com 9.5 compartimentos. Contra o caso sem
campo (0.0 e 0.0), o efeito existe e e' monotono nos tres passos.

**NAO E'**: um compartimento que CONTEM a fonte. `f_in=0.0325` significa 3%,
nao 50%. A maior parte do sinal continua fora. Nao ha' metabolismo acoplado,
nao ha' semipermeabilidade, nao ha' nada que mereca o nome "celula".

A frase honesta: **membrana robusta com sinal minoritario preso dentro.**
E' o primeiro resultado da sessao em que estrutura e campo coexistem sem se
destruir, e o primeiro em que adicionar campo MELHORA a estrutura.

**Pendencia declarada**: `f_in=0.0325` e' baixo. Para subir, o candidato obvio
e' aumentar a fracao de emissores ou ajustar `g_ref` para o raio onde as
membranas de fato se formam. Isso e' varredura de parametro, nao mecanismo novo.

---

## L54. A lei de escala do sinal preso: f_in depende de Nint, nao de sigma0

A L53 mediu `f_in=0.0325` num unico ponto. Este teste pergunta: e' efeito ou
geometria, e o que controla a magnitude?

### 1. Controle mudo (o que a L53 nao tinha)

Emissores presentes mas com `emit_rate=0`.

```
REF sem campo nem emissor   sig0 0.6008  R  0.778  Nint  0.0  f_in 0.0000 (sd 0.0000)
mudo: emissor sem emitir    sig0 0.4593  R 14.899  Nint  0.0  f_in 0.0000 (sd 0.0000)
ciclo: emissor + adapt      sig0 0.5413  R  0.751  Nint  8.2  f_in 0.0250 (sd 0.0277)
```

O mudo da' `f_in` **exatamente 0.0000**. Sem sinal emitido nao ha' sinal
preso. Logo `f_in` mede sinal, nao geometria. (O `R=14.899` do mudo e'
artefato: sem campo a quimiotaxia nao age, o lipidio cola em bloco e a
dilatacao nao isola -- classe CRESCENTE, ja' documentada na L48.)

### 2. Mas t=+2.2 em n=6 -- e o motivo e' bimodalidade

`sd 0.0277` com media `0.0250` e' assinatura de distribuicao bimodal, nao de
ruido gaussiano. Media de bimodal e' a estatistica errada.

### 3. f_in seed por seed (12 seeds, 3000 passos, W=96)

```
   seed   lig    sig0      R  Nint     f_in   estado
   9500    90  0.4508  0.950   8.0   0.0314   TRAVOU
   9501    89  0.5792  0.844  21.0   0.0765   TRAVOU
   9502    92  0.7083  0.799   3.0   0.0025   vazou
   9503    91  0.6907  0.756   6.0   0.0198   TRAVOU
   9504    89  0.3642  0.718   2.0   0.0008   vazou
   9505    92  0.4546  0.439   9.0   0.0191   TRAVOU
   9506    90  0.3192  0.772   5.0   0.0042   vazou
   9507    87  0.2464  0.514  17.0   0.0125   TRAVOU
   9508    85  0.4614  0.954   6.0   0.0077   vazou
   9509    92  0.6071  0.704  15.0   0.0092   vazou
   9510    92  0.1121  4.484   3.0   0.0035   vazou
   9511    91  0.5963  0.738  13.0   0.0217   TRAVOU
```

TRAVOU em **6/12 seeds (50%)**. Bimodal confirmado.

```
   travadas: f_in 0.0302 +- 0.0235  Nint 12.3  sig0 0.5030
   vazadas:  f_in 0.0047 +- 0.0032  Nint  5.7  sig0 0.4287
                        6.4x             2.2x        1.17x
```

### 4. Qual metrica prediz? (correlacao com f_in, n=12)

```
   Nint x f_in:  Pearson r=+0.701 (p=0.0110)  Spearman rho=+0.782 (p=0.0026)
   sig0 x f_in:  Pearson r=+0.299 (p=0.3454)  Spearman rho=+0.231 (p=0.4705)
   R    x f_in:  Pearson r=-0.181 (p=0.5743)  Spearman rho=-0.042 (p=0.8970)
```

`Nint` e' o unico preditor. `sigma0` e `R` **nao** predizem.

### 5. A lei de escala

```
   f_in = -0.00396 + 0.00237 * Nint     r2=0.492  p=0.011

   Nint= 0 -> f_in -0.0040   (zero dentro do erro: o instrumento fecha)
   Nint=30 -> f_in +0.067
   Nint=60 -> f_in +0.139
```

Robusto a remocao do outlier `R=4.484`: r=+0.684, p=0.020.

`Nint x sig0`: r=+0.186, p=0.562 -- **Nint nao e' so' membrana**. Sao eixos
independentes: `sigma0` mede "existe parede", `Nint` mede "existe interior
isolado". O sinal e' carregado pelo segundo.

### 6. O que isso muda

A L53 concluiu "compartimento com interior ativo existe, f_in=0.0325". Estava
certo mas incompleto: 0.0325 era a **media de uma distribuicao metade-zero**.

O resultado real: o sistema e' **BISTAVEL**. Em metade das seeds a membrana
fecha um interior e o sinal fica dentro; na outra metade a parede se forma mas
o interior se comunica com o exterior.

E o discriminador nao e' a qualidade da parede (`sigma0`), e' a **topologia**
(`Nint`). Predicao testavel e nao trivial: manipular `Nint` deve mover `f_in`
na razao 0.00237 por compartimento.

### 7. O que isto ainda nao e'

Bistabilidade de 50% nao e' robustez. Um compartimento que trava em metade das
tentativas e' evento raro, nao orgão. E o teto extrapolado (`Nint=60` ->
`f_in=0.139`) ainda e' 14%, nao confinamento.

**O proximo teste nao e' varredura: e' perguntar o que determina `Nint`.** Se
for numero de emissores, e' geometrico. Se for a topologia da membrana, e'
mecanico -- e ai' e' manipulavel por fisica.

---

## L55. Nint e' GEOMETRICO -- e isso mata a L53/L54 como mecanismo

A L54 mediu `f_in = -0.004 + 0.00237*Nint` e chamou de "lei de escala". A L54
terminou perguntando o que determina `Nint`, porque se fosse geometrico a lei
seria contagem e nao mecanismo.

Resposta: **e' geometrico. A lei era contagem.**

### Fatorial 3x3 (n_emit {0,50,300} x g_ref {1.0,1.5,2.2})

6 seeds, 3000 passos, W=96, paralelizado em 12 processos (54 tarefas em
196s = 24.5x mais rapido que sequencial):

```
 n_emit  g_ref   Nint    sd    sig0      R     f_in     classe
      0    1.0    0.0   0.0  0.6008  0.778   0.0000    MEMBRANA
      0    1.5    0.0   0.0  0.6008  0.778   0.0000    MEMBRANA
      0    2.2    0.0   0.0  0.6008  0.778   0.0000    MEMBRANA
     50    1.0    6.8   4.2  0.3603  1.449   0.0086   CRESCENTE
     50    1.5    4.7   1.2  0.3496  1.910   0.0165   CRESCENTE
     50    2.2    3.8   2.9  0.3836  2.158   0.0037    MEMBRANA
    300    1.0    6.0   3.5  0.2698  1.345   0.0050   CRESCENTE
    300    1.5    7.7   2.9  0.2574  1.152   0.0157   TRANSIÇÃO
    300    2.2    6.3   3.0  0.3034  0.857   0.0072    MEMBRANA
```

amplitudes marginais:
```
  Nint por n_emit: 6.7      (0.0 -> 5.1 -> 6.7)
  Nint por g_ref : 0.9      (4.3 -> 4.1 -> 3.4)
```
7.4x mais efeito vindo de `n_emit`. **GEOMETRICO.**

### O efeito que invalida o instrumento (nao so' a lei)

Enquanto `n_emit` sobe, `sigma0` CAI monotonicamente:
```
   n_emit 0   -> 0.6008
   n_emit 50  -> 0.3496 a 0.3836
   n_emit 300 -> 0.2574 a 0.3034
```
E `R` sobe acima de 1.15 (CRESCENTE) em 4 das 6 celulas nao-nulas.

**`Nint` cresce enquanto `sigma0` despenca.** Os "interiores" que `Nint` conta
nao sao cercados por membrana boa -- sao cercados pelo que sobrou dela.
`Nint` conta qualquer regiao fechada, inclusive regiao fechada por detrito.

Prova direta:
```
  n_emit=50 /g_ref=2.2 : Nint 3.8  sigma0 0.3836  MEMBRANA
  n_emit=300/g_ref=1.0 : Nint 6.0  sigma0 0.2698  CRESCENTE
```
Mais interiores com pior parede. **`Nint` e' medida de PARTICIONAMENTO, nao de
compartimentalizacao.** Sistema que se fragmenta em cacos ganha `Nint` alto;
sistema que fecha uma vesicula ganha `Nint` 1.

### Por que a L54 pareceu funcionar

Na L54, `n_emit` era FIXO em 150. Numa condicao so', as seeds que por acaso
formaram mais cacos tinham `Nint` alto, e caco fechado por acaso continha mais
sinal do que caco ausente. A correlacao era real, mas media **quanto o sistema
fragmentou**, nao quanto a membrana confinou.

A lei nao extrapola entre condicoes:
```
   L54 (n_emit=150): Nint 8.2 -> observado 0.0250, lei preveria 0.0154
   L55 (n_emit=300): Nint 7.7 -> observado 0.0157, lei preveria 0.0142
```
Mesmo `Nint`, `f_in` 1.6x diferente. A "lei" nao e' funcao de `Nint` -- e'
funcao de `n_emit` com `Nint` como proxy ruidoso.

### Veredito

A linha L53->L54->L55 fecha como **NEGATIVA**, e fecha limpa:
```
  L53: existe compartimento com sinal dentro?  SIM em D (f_in=0.0325, 50%)
  L54: o que controla a magnitude?             Nint (r=+0.78), mas 50% bimodal
  L55: o que controla Nint?                    n_emit (7.4x mais que g_ref)
```
Logo `f_in` e' controlado pelo numero de emissores que EU COLOQUEI no mundo,
atraves de fragmentacao, nao por fisica de membrana. **Nao ha' mecanismo.**

Os quatro mecanismos testados nesta sessao, todos refutados:
```
  L48  curvatura + quimiotaxia pura       sinergia -0.006
  L50  curvatura + quimiotaxia + adapt    sinergia -0.0016
  L52  catalise por campo (k_aff)         sinergia -0.0023
  L55  adaptacao com Nint como mediador   GEOMETRICO (n_emit)
```

### O que sobrevive, honestamente

Nao e' "compartimento com interior ativo". Sao tres coisas menores e verdadeiras:

1. **Espectro de dilatacao**: instrumento valido, 5/5 no checklist, invariante
   de grid (L42/L44). E' ferramenta, nao descoberta.
2. **Adaptacao de receptor poe lipidio em ANEL** (L49, `r_peak` 0.013->0.163,
   sd 0.000 em 4 seeds, `c/pico` 0.000). Fenomeno real, mas e' o "volcano
   effect" (Egbert et al. 2012) e os "Adler rings".
3. **Membrana robusta existe sem campo** (L43, `sigma0` 0.894, t=+13.4). E' o
   resultado mais solido do projeto e nao precisa de campo nenhum.

E uma ferramenta de engenharia: paralelizacao em 12 processos, 3.6s/tarefa,
24.5x. O projeto rodava tudo em 1 nucleo de 36.

### A licao de metodo

Eu passei quatro licoes procurando sinergia entre campo e estrutura, e em
todas as quatro o "sinal" era artefato de eu ter mudado a quimica. A L52
achou isso e corrigiu. A L53 parecia o teste limpo. A L55 mostra que a L53
estava certa sobre o **fenomeno** e errada sobre a **causa**: o `f_in` subiu
porque coloquei 150 emissores, nao porque a membrana aprendeu a cercar.

**Antes de qualquer metrica nova: testar a dependencia dela no numero de
particulas que eu mesmo coloco. Se a metrica cresce com o que eu injeto, ela
mede a injecao.**

---

## L56. EMISSAO PELA LIGACAO: a fonte e' produzida pela quimica, e o efeito sobrevive

A L55 matou a L53/L54 porque `f_in` crescia com `n_emit`, que EU injeto. A
metrica media injecao disfarcada de topologia.

Aqui o sitio emissor e' o **polimero**. Novo mecanismo `_field_emit_bonds`:
cada ligacao de lipidio deposita sinal no ponto medio do par. O numero de
fontes e' o numero de ligacoes, que a **quimica** produz. Ninguem injeta fonte:
`emit_rate=0`, `n_emit=0`, `rad_base=0`.

### Desenho que fecha o buraco da L55

Populacao **identica** em todas as celulas: `N=1500, n_lip=100, n_emit=0`.
A unica variavel e' `emit_bonds` (a constante de emissao POR LIGACAO).
Se o efeito aparecer, nao pode ser injecao -- nao injetei nada de diferente.

### Resultado (3000 passos, 6 seeds, W=96, 12 processos, 24 tarefas em 119s)

```
 emit_bonds   lig    sig0      R  Nint     f_in      sd  G_med      classe
        0.0    90  0.3144  1.408   0.0   0.0000  0.0000  0.000   CRESCENTE
        0.5    90  0.4580  0.858  13.0   0.0535  0.0276  0.062    MEMBRANA
        2.0    90  0.3242  0.506  28.2   0.0863  0.0461  0.247      ESPUMA
        8.0    90  0.5012  0.605  26.3   0.1122  0.0819  0.998   TRANSIÇÃO

CONTROLE nulo (emit_bonds=0): f_in 0.0000 +- 0.0000
MAXIMO    (emit_bonds=8): f_in 0.1122 +- 0.0819, t=+3.4 vs zero
```

Ligacoes constantes em **90**. Populacao constante. `G_med` vai de 0.000 a
0.998 -- o campo passou a existir **sem emissor injetado**.

### Estatistica

```
  emit_bonds vs f_in: Spearman rho=+1.000  p<0.0001
  Nint       vs f_in: Spearman rho=+0.800  p=0.20
  sig0       vs f_in: Spearman rho=+0.800  p=0.20
```

O preditor e' `emit_bonds` -- a **constante fisica**. `Nint` e `sigma0`
perderam poder preditivo (p=0.20). Isso e' o **oposto exato da L55**, onde
`Nint` era o preditor e `n_emit` era a causa escondida.

### Por que isso nao e' a L55 de novo

A L55 refutou porque `n_emit` cresce => `f_in` cresce. Aqui `n_emit=0` e
populacao fixa. O que cresce e' o **acoplamento ligacao->campo**. Nao ha' nada
a injetar: as 90 ligacoes ja' existiam no controle nulo, com `f_in=0`.

E o efeito e' **monotono** nos quatro pontos: 0.0000, 0.0535, 0.0863, 0.1122.
`f_in=0.1122` e' 3.5x o melhor resultado anterior da sessao (0.0325 da L53).

### O que mudou fisicamente

Antes (L53): o lipidio sentia um campo feito por particulas que EU punha, e a
membrana fechava por acaso em volta de algumas.

Agora (L56): o lipidio sente um campo feito pelas **proprias ligacoes**. Ha'
retroalimentacao: mais ligacao -> mais campo -> a adaptacao poe lipidio em
anel -> mais ligacao onde o anel esta'. A estrutura comeca a escrever o campo
que a organiza.

E a assinatura aparece na classificacao: com `emit_bonds=2.0` a classe vira
**ESPUMA** (`R=0.506, Nint=28.2`) -- muitas paredes finas, o regime "tecido"
em vez de "vesicula unica". Com 8.0 vira TRANSIÇÃO. A estrutura nao e' so'
mais fechada, e' **diferente**.

### O que esta linha ainda nao e'

1. `f_in=0.1122` com sd 0.0819 em n=6. t=+3.4 e' significativo mas fragil --
   uma seed pode dar 0.00 e outra 0.25 (bimodalidade da L54 nao resolvida).
2. A retroalimentacao positiva **nao foi medida**. Eu afirmo que ha' mais
   ligacao onde o anel esta', mas o numero de ligacoes e' 90 em TODAS as
   celulas. Efeito real ou saturacao da quimica em `form_prob=0.95`? Nao sei.
3. Nao testei se o efeito sobrevive **sem adaptacao** (`chi_adapt`). Se sumir,
   entao o elo e' a adaptacao, coerente com a L53; se ficar, e' outra coisa.

**Pendencia**: o teste 3 e' barato (4 celulas x 6 seeds = 5 min) e e' o que
transforma isto de correlacao em mecanismo. Deve ser o proximo.

---

## L57. O mecanismo e' a EMISSAO, nao a adaptacao -- e o controle nulo e' perfeito

A L56 deixou uma pendencia: o efeito sobrevive sem `chi_adapt`? A resposta
muda o mecanismo inteiro.

### Fatorial 2x2 (emit_bonds {0,8} x adapt {0,1})

Populacao FIXA (`N=1500, n_lip=100, n_emit=0`), 8 seeds, 3000 passos, W=96,
16 processos. 32 tarefas em 109s (3.4s/tarefa).

```
 emit  adapt   lig    sig0      R  Nint     f_in      sd      classe
  0.0      0    90  0.3566  1.293   0.0   0.0000  0.0000   CRESCENTE
  0.0      1    90  0.3566  1.293   0.0   0.0000  0.0000   CRESCENTE
  8.0      0    89  0.3406  0.615  30.0   0.0711  0.0313    MEMBRANA
  8.0      1    90  0.5041  0.687  26.2   0.1001  0.0756    MEMBRANA
```

### O controle nulo e' perfeito

`emit=0/adapt=0` e `emit=0/adapt=1` sao **bit-a-bit identicos**
(0.3566/1.293/0.0/0.0000). Sem campo, a adaptacao nao faz absolutamente nada --
como tem de ser, porque `_chemotaxis_adapt` so' age sobre o gradiente de `G`,
e `G=0`.

Isso valida o controle: as duas linhas provam que nao ha' efeito espurio vindo
do codigo da adaptacao.

### O mecanismo e' a emissao sozinha

```
  emit8 sem adapt vs nulo:  t=+6.4   (0.0711 +- 0.0313 vs 0.0000)
  emit8 com adapt vs nulo:  t=+3.7   (0.1001 +- 0.0756)
  adapt com emit vs adapt sem: dif +0.0290, se 0.0289, t=+1.0  NAO SIGNIF.
```

A adaptacao amplifica 1.41x, mas `t=+1.0`. E `Nint` e' 30.0 sem adapt vs 26.2
com adapt -- **igual dentro do erro**. A adaptacao NAO muda a topologia; muda
so' a quantidade de sinal dentro de uma topologia que a emissao ja' criou.

E `t=+6.4` (sem adapt, n=8) e' mais forte que `t=+3.4` (com adapt, n=6).
A adaptacao estava **atrapalhando** a estatistica.

### Mecanismo corrigido

Eu vinha construindo a cadeia errada desde a L49:

```
  ERRADO (L53/L56): ligacao -> campo -> ADAPTACAO poe lipidio em ANEL ->
                    membrana fecha o anel -> sinal dentro

  CERTO  (L57):     ligacao -> campo -> QUIMIOTAXIA COMUM (chi) organiza o
                    lipidio na geometria do campo -> membrana fecha ->
                    sinal dentro
```

A adaptacao de receptor (L49) e' fenomeno real mas e' um **desvio**: dispersa
o lipidio em anel em vez de concentra-lo, e o que fecha a membrana nao precisa
disso. A quimiotaxia comum, reagindo a um campo gerado pelas proprias ligacoes,
basta.

### Fisica: por que funciona sem adaptacao

O campo e' gerado pelas ligacoes. As ligacoes estao onde a membrana esta'.
Logo o campo tem maximos **onde a membrana esta'**. A quimiotaxia comum puxa o
lipidio livre para esses maximos -- ou seja, para junto das paredes que ja'
existem. O lipidio livre **solda a parede** em vez de flutuar no meio.

E' retroalimentacao positiva geometrica: **a estrutura emite o sinal que atrai
o material de que a estrutura e' feita.** Nao precisa de adaptacao, nao precisa
de anel, nao precisa de catalise.

### Estado do resultado

```
  f_in = 0.0711 +- 0.0313  (sem adapt, n=8, t=+6.4)   PRINCIPAL
  f_in = 0.1001 +- 0.0756  (com adapt, n=8)            AMPLIFICADO, fragil
  controle nulo            f_in 0.0000 exato, bit-a-bit reproduzivel
```

Populacao fixa, ligacoes 89-90, emissor injetado **zero**. O efeito nao pode
ser injecao -- a L55 continua fechada.

### O que ainda falta (e e' o teste honesto)

1. `f_in=0.0711` com `Nint=30.0`. Na L55, `Nint` alto vinha de fragmentacao
   (`sigma0` cai). Aqui `sigma0=0.3406` com `R=0.615` (MEMBRANA), nao
   CRESCENTE. Entao a fragmentacao da L55 nao explica este `Nint`. Mas nao
   provei isso -- falta correlacionar `Nint` com `sigma0` neste regime.
2. So' uma intensidade (8.0) com n=8. A monotonicidade da L56 (4 pontos) veio
   de n=6 com adapt. Falta a curva sem adapt.
3. 3000 passos e' arbitrario. Nao ha' teste de saturacao temporal.

O proximo teste deve ser a curva completa de `emit_bonds` SEM adaptacao, com
n=8, para saber se `f_in` cresce e satura ou cresce sem limite.

---

## L58. A curva tem PLATO (0.066) e um SEGUNDO REGIME em campo alto (0.113)

L57 deixou duas pendencias: (a) so' um ponto de intensidade, (b) `Nint=30` com
`sigma0` MEMBRANA quando a L55 dizia que `Nint` alto vinha de fragmentacao.

Curva completa: 8 intensidades x 8 seeds, **sem adaptacao**, populacao fixa.
64 tarefas em 212s (3.3s/tarefa), 1 falha (seed 9501, emit 4.0, step).

```
  emit   lig    sig0     sd      R  Nint     f_in      sd      t      G
  0.00    90  0.3566 0.2102  1.293   0.0   0.0000  0.0000    0.0  0.000
  0.25    90  0.4109 0.2278  0.744  11.6   0.0383  0.0293   +3.7  0.031
  0.50    90  0.3096 0.1835  0.553  21.2   0.0784  0.0360   +6.2  0.062
  1.00    90  0.4414 0.3000  0.707  19.0   0.0645  0.0464   +3.9  0.124
  2.00    90  0.3148 0.2496  0.790  20.5   0.0551  0.0245   +6.4  0.248
  4.00    87  0.3749 0.1588  0.580  20.4   0.0619  0.0304   +5.4  0.483
  8.00    89  0.3406 0.1863  0.615  30.0   0.0711  0.0313   +6.4  0.987
 16.00    85  0.7380 0.0889  0.854  40.1   0.1134  0.0385   +8.3  1.882
```

### A curva nao e' monotona -- e o mergulho e' ruido

```
  pico (0.50, 0.0784) vs vale (2.00, 0.0551): dif +0.0233, se 0.0154,
  t=+1.5 -> NAO SIGNIFICATIVO.

  PLATO  de 0.50 a 8.00:  f_in 0.0662 +- 0.0089
  SALTO  em 16.00:        f_in 0.1134 +- 0.0136
  salto vs plato:         dif +0.0472, se 0.0140, t=+3.4  SIGNIFICATIVO
```

Isso refuta a "monotonicidade limpa" que eu escrevi na L56. A L56 tinha 4
pontos medidos **com** adaptacao (n=6). Sem adaptacao e com 8 pontos, a curva
satura em ~0.066 e so' dispara num segundo regime.

### Por que satura (fisica)

O campo depositado por uma ligacao difunde com `D=0.35` e decai com 0.02. Uma
parede de lipidios ligados e' uma **linha de fontes**. A distancia entre fontes
vizinhas e' ~`l0=0.04`, e o comprimento de difusao e'
`sqrt(D/decay) = sqrt(0.35/0.02) = 4.18` celulas.

Como a separacao (0.04 em unidades de L=1, com W=96 => ~4 celulas) e' **menor**
que o comprimento de difusao, os campos das fontes vizinhas se somam e saturam:
o campo local ja' esta' alto independente de `emit_bonds`. Aumentar
`emit_bonds` so' engrossa o campo que ja' saturou o gradiente percebido.

O **gradiente** e' que move o lipidio, nao o valor. E o gradiente satura porque
a parede ja' e' uma linha continua de fontes.

### Por que 16 dispara -- e' um segundo regime, nao o mesmo com mais forca

Em `emit=16`, `sigma0` SOBE para **0.7380** (o MAIOR dos 8 pontos) e `Nint`
para 40.1 (o maior). `R=0.854`, MEMBRANA.

Isso e' o **oposto** do que a L55 achou. Na L55, `Nint` subia enquanto `sigma0`
caia (fragmentacao). Aqui `Nint` sobe **junto** com `sigma0`:

```
  Nint x sigma0 neste regime: rho=-0.095, p=0.8225
```

Sem correlacao. Portanto: **a fragmentacao da L55 era especifica da injecao de
emissores, nao propriedade geral de `Nint`.**

Isso fecha a pendencia (b): `Nint=30` com `sigma0` MEMBRANA nao era artefato. A
L55 estava certa sobre **aquele** desenho e errada em generalizar.

### O que muda no entendimento

Em campo alto a membrana fica **melhor**, nao pior. Explicacao fisica: com
`emit_bonds=16` o campo e' alto em toda a parede, o gradiente aponta para a
parede inteira, e o lipidio livre e' soldado em toda a extensao dela -- nao so'
nos pontos onde por acaso ha' ligacao. A parede engrossa uniformemente.

Em campo baixo (0.5) o campo e' fraco e so' o gradiente local perto das poucas
ligacoes age: fecha muitos compartimentos pequenos (`Nint 21.2`) mas com parede
fraca (`sigma0 0.3096`, a MENOR). Isso **e'** fragmentacao.

Logo ha' **dois regimes mecanicos distintos**:
```
  campo fraco (0.25-1.0): fecha muito, parede fraca -> Nint alto, sigma0 baixo
  plato medio (2.0-8.0):  fecha e parede medias, o compromisso
  campo forte (16.0):     fecha melhor, parede forte -> Nint alto, sigma0 alto
```

### Estado honesto

```
  f_in principal: 0.0662 +- 0.0089 (plato) e 0.1134 +- 0.0136 (campo alto)
  melhor t: +8.3 (emit=16)
  melhor sigma0: 0.7380 (emit=16) -- acima da REF sem campo (0.3566)
  controle nulo: f_in 0.0000 exato
```

**Ainda nao respondido**: 3000 passos e' arbitrario. Em `emit=16` o campo
`G=1.882` pode estar crescendo sem limite -- nao ha' teste de saturacao
temporal. Se crescer, `f_in=0.1134` em 3000 passos pode ser maior depois, e a
membrana pode romper. Esse e' o proximo teste.

---

## L59. O regime de campo alto NAO e' estavel -- f_in=0.11 era transitorio

L58 deixou em aberto: 3000 passos e' arbitrario e `G=1.882` podia estar
crescendo. Estava. O resultado de `f_in=0.1134` e' **transiente**.

### Janelas temporais

`emit_bonds {0,16} x {1000,2000,3000,5000,8000} x 6 seeds`, 60 tarefas em
308s (5.1s/tarefa), **zero divergencias**.

```
 emit=0.0 (SEM campo -- controle)
 steps   G_med    sig0      R  Nint     f_in    classe
  1000   0.000  0.4790  0.865   0.0   0.0000    MEMBRANA
  2000   0.000  0.5020  1.132   0.0   0.0000    MEMBRANA
  3000   0.000  0.3144  1.408   0.0   0.0000   CRESCENTE
  5000   0.000  0.3394  1.213   0.0   0.0000   CRESCENTE
  8000   0.000  0.3213  1.054   0.0   0.0000   CRESCENTE

 emit=16.0 (campo alto)
 steps   G_med    sig0      R  Nint     f_in      sd    classe
  1000   0.667  0.5519  0.735  30.0   0.0839  0.0284   MEMBRANA
  2000   1.305  0.4979  0.546  37.0   0.1117  0.0548   TRANSIÇÃO
  3000   1.883  0.7542  0.834  38.3   0.1184  0.0438   MEMBRANA
  5000   2.879  0.6589  0.706  41.7   0.1341  0.1048   TRANSIÇÃO
  8000   4.045  0.4192  0.540  47.7   0.1693  0.0924   MEMBRANA
```

`G` cresce **monotonicamente**: 0.667 -> 1.305 -> 1.883 -> 2.879 -> 4.045.
Nao satura. Em 8000 passos ainda sobe ~0.5 por 1000 passos.

### O campo nao tem equilibrio -- e isso e' bug, nao fisica

Medido direto na simulacao:
```
  n_bonds = 81, TODAS com lipidio
  fonte = 81 * 16 /passo = 1296 /passo
  equilibrio esperado = fonte*DT/decay = 1296*0.005/0.02 = 324
  G_total observado em t=6000: 29054  (90x o equilibrio)
  dG/dt medido = 610/passo, esperado fonte-decay = 1227/passo
```

A perda real (686/passo = 0.198 de G) e' 2000x maior que `decay*dt=1e-4`.
Causa: `_diffuse` faz `val if val > 0.0 else 0.0` na linha 1134. Perto das
fontes o gradiente e' ingreme (`G_max=33.5` com `G_med=4.0`) e o Laplaciano
negativo e' cortado em zero, **descartando massa**. A difusao e' conservativa
em campo uniforme (testado: razao 1.00000) mas nao em campo com pico.

Logo o "equilibrio" depende do corte, e o corte depende do grid. O campo nao
tem estado estacionario bem definido neste regime.

### O numero que decide

```
  t=3000:  f_in 0.118   MAS  sig0 0.754   (o melhor dos dois)
  t=5000:  f_in 0.134   MAS  sig0 0.659
  t=8000:  f_in 0.169   MAS  sig0 0.419   (membrana degradando)
```

`f_in` sobe enquanto `sigma0` CAI. O sinal "aprisionado" nos 8000 passos esta'
dentro de uma estrutura que ja' se desfez -- e' fragmentacao contando como
interior, exatamente o artefato da L55.

Normalizando: `f_in/sig0` = 0.157 (t=3000) -> 0.404 (t=8000). A razao piora
**2.6x**. O sistema nao esta' confinando mais; esta' se desintegrando em
pedacos que por acaso contem sinal.

### Veredito

O `f_in=0.1134` da L58 e' um **transiente em t=3000**. Nao e' estado
estacionario. Em 8000 passos o campo quadruplicou e a membrana caiu para
metade.

Isso **nao** refuta que a emissao por ligacao acopla estrutura e campo -- esse
acoplamento e' real e o controle nulo e' exato (`f_in=0.0000` bit-a-bit em
todas as 5 janelas sem campo). O que cai e' a afirmacao de que existe um
**regime estavel** com `f_in` alto.

O que a L59 estabelece, e e' util:

1. O acoplamento ligacao->campo->quimiotaxia e' real e reprodutivel (controle
   nulo exato, 5 janelas, 6 seeds, `G=0` sempre sem emit).
2. O regime forte e' **INSTAVEL**: o campo nao tem equilibrio porque o solver
   descarta massa nos picos. Antes de qualquer conclusao sobre "compartimento",
   o solver precisa ser corrigido.
3. `f_in` sozinho e' metrica enganosa: sobe quando a membrana degrada.
   Qualquer uso futuro tem de vir com `sigma0` e a razao `f_in/sig0`.

### Proximo passo (agora obrigatorio antes de mais fisica)

Corrigir `_diffuse` para conservar massa com fonte pontual: usar forma
conservativa de fluxo (somar o que sai de cada celula ao que entra nas
vizinhas) em vez de aplicar o Laplaciano com coeficiente do centro. O teste de
aceitacao e' o proprio balanco: `G_total` deve convergir para
`fonte*DT/decay = 324`, nao para 29054.

**Enquanto isso nao acontecer, todo numero de `f_in` em campo alto e' suspeito.**

---

## L60. Solver corrigido -- e a L59 estava ERRADA sobre "sem equilibrio"

A L59 declarou que o campo nao tinha estado estacionario e que `G_total`
crescia sem limite (90x o equilibrio). Duas afirmacoes, **uma certa e uma
errada**. Esta licao corrige as duas.

### O que a L59 acertou

`_diffuse` nao era conservativa quando `k_bar > 0`. A versao antiga aplicava
`coef * lap` com o coeficiente da celula **central**. Com condutividade
variando entre vizinhas, a parede recebia fluxo calculado com o coeficiente
dela e emitia com o das vizinhas -- fabricava campo do nada.

Corrigido para forma de **fluxo por face**: a condutividade e' a media das duas
celulas da face, e o mesmo fluxo e' somado a uma e subtraido da outra.
`decay` virou implicito local (`G/(1+decay*dts)`), que nao interfere na
conservacao do fluxo. Removido o `val if val>0 else 0`, que descartava massa
nos picos.

Teste de conservacao (campo uniforme, 200 passos):
```
  sem wall, sem decay        razao 1.00000000
  sem wall, decay=0.02       razao 0.98019892  (= exp(-0.02*200*0.005), exato)
  wall k_bar=1 (era o bug)   razao 1.00000000  (antes: fabricava massa)
```

### O que a L59 errou

Eu calculei o equilibrio **errado**. Usei `fonte*DT/decay = 324`. A formula
correta e' `fonte_por_passo / decay`:

```
  fonte_por_passo = n_bonds * emit_bonds * DT = 80 * 16 * 0.005 = 6.4
  decay_por_passo = decay * DT * G          = 0.02 * 0.005 * G
  equilibrio:      6.4 = 0.02 * 0.005 * G   =>   G = 64000
```

Eu tinha dividido por `decay` **e** multiplicado por `DT` no lugar errado,
obtendo 324 -- 200x menor que o valor real. Olhei `G_total=29054`, comparei
com 324 e conclui "90x acima, divergindo". O valor real caminhava para 64000.

### Medido (30000 passos, 1 seed, emit_bonds=16, n_bonds=80 constante)

```
  t=  2000  G_total= 11347.6  fracao do equilibrio 0.177
  t=  5000  G_total= 24993.3                      0.391
  t= 10000  G_total= 40340.0                      0.630
  t= 20000  G_total= 55294.0                      0.864
  t= 30000  G_total= 60795.2                      0.950
```

Convergencia monotonica e limpa para 64000. **Nao diverge.** O campo TEM
equilibrio termodinamico bem definido -- e' um sistema de fontes com difusao e
decaimento, e o equilibrio e' exatamente o balanco de fluxo.

### Calibracao 5/5 intacta apos a reescrita

```
  gas 0/0, cristal 0/0, intermediario 493/25, quimica_forte 515/49,
  membrana 493/27.   (Antes: 458/531/490 -- dentro do ruido de seed.)
```

### O que isso muda no resultado da L58/L59

O `f_in=0.1134` em t=3000 continua sendo um ponto numa curva que ainda sobe --
isso a L59 acertou. Mas a razao **nao** e' "campo sem equilibrio". E' que 3000
passos nao bastam para o campo chegar ao regime estacionario quando
`emit_bonds=16`: em t=3000 o campo esta' a 0.39 da saturacao.

Logo os numeros da L58 (curva de `emit_bonds` em 3000 passos) medem o sistema
num estado **transiente**, e comparam celulas em fases diferentes de
convergencia. A curva de 0.066 (plato) a 0.113 (salto em 16) pode ser
inteiramente artefato de tempos de relaxacao diferentes.

### A licao de metodo

**Antes de chamar um sistema de instavel, calcular o equilibrio com a formula
certa e MEDIR a convergencia.** Eu comparei um numero que cresce com um numero
que eu mesmo calculei errado, e escrevi uma licao inteira (L59) em cima disso.

O teste que decide se ha' instabilidade e' olhar a razao `G(t)/G_eq` ao longo
do tempo. Se sobe e satura, ha' equilibrio. Se sobe e passa de 1, diverge.
Medido: 0.177 -> 0.391 -> 0.630 -> 0.864 -> 0.950. **Satura abaixo de 1.**

### Proximo teste (agora sim o certo)

Repetir a curva de `emit_bonds` **medindo o tempo de relaxacao de cada celula**,
e comparar todas no MESMO estado estacionario (ex.: `G_total/G_eq > 0.95`), nao
no mesmo numero de passos. Se a curva mantiver o plato e o salto, o resultado
sobrevive. Se sumir, o plato era transiente.

---

## L61. O plato da L58 morreu -- e o culpado e' um bug de 16384x na difusao

Duas coisas foram medidas neste teste. Uma refuta a L58. A outra e' maior que
todas as licoes anteriores: **o campo nunca difundiu neste projeto.**

### 1. A curva no ESTADO ESTACIONARIO

A L58 mediu a curva de `emit_bonds` em 3000 passos. A L60 mostrou que 3000
passos era transiente: com `emit=16` o campo estava a 0.39 do equilibrio.
Comparar celulas em fases diferentes de relaxacao e' comparar coisas diferentes.

Aqui cada celula roda ate' `G_total/G_eq > 0.95`, com teto de 40000 passos.
48 tarefas, 2492s (52s/tarefa, 16 procs). 4 falhas preservadas (1+1+2).

```
  emit   n  fal  t_relax  conv   G_eq    sig0      R  Nint     f_in      sd      classe
  0.00   6    0    40000 0/6    0.00  0.4882  1.146   0.0   0.0000  0.0000    MEMBRANA
  0.25   5    1    30500 5/5    0.95  0.2267  0.441  13.4   0.0499  0.0168      ESPUMA
  0.50   5    1    30500 5/5    0.95  0.1846  0.474  12.0   0.0451  0.0223   TRANSIÇÃO
  1.00   4    2    30500 4/4    0.95  0.1616  0.564  12.0   0.0393  0.0112    MEMBRANA
  2.00   6    0    30500 6/6    0.95  0.2693  0.540  16.7   0.0434  0.0244   TRANSIÇÃO
  4.00   6    0    30500 6/6    0.95  0.4675  0.651  29.8   0.0785  0.0242    MEMBRANA
  8.00   6    0    30500 6/6    0.95  0.6696  0.761  45.0   0.1385  0.0377    MEMBRANA
 16.00   6    0    30500 6/6    0.95  0.5186  1.042  37.7   0.1196  0.0648    MEMBRANA
```

Todas as celulas com `emit>0` convergiram para `G_eq>0.95` em 30500 passos.
O valor e' identico para todas as intensidades, como a formula manda:
a constante de tempo e' `1/decay` e nao depende de `emit`.

### 2. O que sobreviveu e o que morreu

```
L58 (3000 passos)  0.0000 0.0383 0.0784 0.0645 0.0551 0.0619 0.0711 0.1134
L61 (estacionario) 0.0000 0.0499 0.0451 0.0393 0.0434 0.0785 0.1385 0.1196
```

**SOBREVIVEU** -- a tendencia monotonica:
```
  monotonia: rho=+0.762 p=0.028   (L58 tinha rho=+0.690 p=0.058, pior)
  emit 0.25-1.0: media 0.0448
  emit 4-16:     media 0.1122  (+151%)
```
`f_in` cresce com `emit_bonds`. Isso e' real e agora esta' medido no
regime estacionario, nao num transiente.

**MORREU** -- o PLATO. A L58 reportou patamar de `0.0662 +- 0.0089` entre
0.5 e 8. No estacionario, o mesmo intervalo tem media 0.0690 mas amplitude
0.0992, **4.26x maior**. E as celulas nao sao planas: 0.0451, 0.0393, 0.0434,
0.0785, 0.1385. Variacao de 3.5x dentro do suposto plato.

**MORREU** -- o pico em 0.50. A L58 dizia que `emit=0.50` era o maximo (0.0784).
Na L61 e' o **minimo local** (0.0451). O sinal entre 0.25 e 0.50 **inverteu**:
L58 `+0.0401`, L61 `-0.0048`.

**MORREU** -- o "segundo regime" em 16. A L58 viu salto em `emit=16`. Na L61,
`emit=8` (0.1385) **supera** `emit=16` (0.1196). Nao ha' segundo regime:
ha' saturacao e depois ruido. O `sd` de 16 e' 0.0648, o maior de todos.

### 3. O bug que explica tudo: `coef = D*dts` sem `/dx^2`

Enquanto media o gargalo (a difusao era 66% do `step`), comparei o solver
explicito contra um espectral exato e os picos divergiram 27x. Fui checar
quem estava certo e descobri que **o explicito quase nao difunde**:

```python
coef = D * dts        # a fisica pede D*dts/dx^2
```

Com `L=1`, `W=96`, `dx=1.04e-2`:
```
  D configurado            = 0.35
  "nsub" calculado          = 81   (a formula ASSUME unidades fisicas)
  coeficiente correto       = 0.1991  (perto do r_CFL=0.2, como esperado)
  coeficiente usado         = 2.16e-05
  fator faltando            = 1/dx^2 = 9216
  D_eff real                = D*dx^2 = 3.8e-05   -> 9216x menor
```

Comprimento de difusao `sqrt(4*D_eff*t)`:
```
  D=0.35, t=3000   : fisico 4.58 (440 celulas) | real 0.048 (4.6 celulas)
  D=0.02, t=10000  : fisico 2.00 (192 celulas) | real 0.021 (2.0 celulas)
```

**O campo nunca difundiu. Ele pinta a celula da ligacao e fica la.**
O `D=0.35` do probe e' 3.8e-05. O `_diffuse` faz 81 subpassos com uma
condutividade 9216x menor que a pretendida -- 81 subpassos para nada.

Verificacao corroborante: `nsub` calculado por `dt/dx^2` da' sempre
`r_CFL ≈ 0.18-0.20`. Se o `coef` fosse `D*dts/dx^2`, o r ficaria exatamente
em 0.2 -- o que prova que a formula do `nsub` assume a versao **correta**
e o `coef` e' que esta' errado. As duas metades do codigo discordam.

E o bug e' **original**, nao regressao: `git show 5f4b80b:genesis_v1.py`
("Fase 1") ja' tinha `coef = D * dts`. Passou por L29, L30, L60 sem ser visto.
A L29 escreveu "k_bar nao pode separar" -- investigacao inteira sobre um
campo que nao difundia.

### 4. O que isso invalida

Nao invalida as L53-L58 como **observacoes**: os numeros de `f_in`, `Nint`,
`sig0` foram gerados por um universo onde o sinal e' local. Nesse universo
limitado, a conclusao "sinal dentro do compartimento" continua sendo o que
foi medido.

O que **nao** se pode dizer mais:
- que o mecanismo e' quimiotaxia (nao ha' gradiente: o campo e' um pico local)
- que `emit_bonds=16` e' um segundo regime
- que existe plato de 0.066
- que a curva mede o balanco emissao-difusao (nunca houve difusao)

E a L60 (equilibrio `n_bonds*emit/decay=64000`) tambem precisa de revisao:
o equilibrio medido (60795 em 30000 passos) foi obtido **sem difusao**.
Com difusao real o balanco e' espacial e o valor muda.

### 5. A licao

**Um bug dimensional de uma linha sobreviveu a 61 licoes porque nunca foi
testado contra uma solucao analitica.**

O teste que teria pego isso em 5 minutos: injetar um modo de Fourier puro e
comparar a atenuacao com `exp(-D*k^2*t)`. O espectral acertou 0.00%; o
explicito deu 0.9999 quando o exato era 0.2514 -- erro de +298% no modo k=(1,1).

Regra: **todo operador de transporte precisa de um teste de modo proprio
contra a solucao exata antes de ser usado em qualquer experimento.** Nao
basta conservar massa -- o esquema anterior conservava massa (razao 1.0000)
e ainda assim fazia a fisica errada, porque com `D_eff` quase zero nao ha'
fluxo a violar.

### 6. Correcao pendente

`_diffuse` precisa de `k = D*dts/dx2` na condutividade de face. Mas isso
**ativa o CFL de verdade**: com `D=0.35` e `nsub=81` o r fica em 0.199, ainda
estavel. Com `D=0.02` e `nsub=5`, idem. A estrutura de `nsub` ja' esta' certa;
so' o coeficiente esta' errado.

Depois da correcao, **toda a linha L53-L61 tem de ser re-executada**. Os
numeros vao mudar, e a direcao da mudanca e' previsivel: o campo passa a
se espalhar por centenas de celulas em vez de 2, o que **destroi** as
estruturas locais que a metrica estava detectando num campo quase estatico.
A hipotese a testar: `f_in` cai para perto do nulo, porque um campo que
difunde de verdade nao respeita parede sem `k_bar`.

Ver `difusao_espectral.py` (operador exato, 26.4x mais rapido, usado como
oraculo de teste) e `probe_espectral_vs_explicito.py`.
## L62.  dois experimentos inválidos produzidos por "sucesso" silencioso

Data: 2026-12-14. Contexto: três processos em background "completaram com exit 0"
e entregaram resultados. Dois desses resultados eram inválidos. Nenhum dos dois
avisou.

## Bug A — o monkeypatch espectral nunca foi aplicado

`probe_espectral_vs_explicito.py` substitui `genesis_v1._diffuse` por um wrapper
espectral e compara os dois "solvers". O resultado entregue:

```
emit= 0.00: f_in exp=0.0000 esp=0.0000 delta=+0.0000 t=+nan  p=nan
emit= 1.00: f_in exp=0.0315 esp=0.0209 delta=-0.0106 t=+0.86 p=0.479
emit= 4.00: f_in exp=0.0045 esp=0.0045 delta=+0.0000 t=+0.00 p=1.000
emit=16.00: f_in exp=0.0201 esp=0.0201 delta=+0.0000 t=+0.00 p=1.000
```

Três de quatro intensidades com diferença **exatamente zero** e `p=1.000`.
Eu tinha escrito na conclusão da L61 que "o espectral e o explicito dao o mesmo
resultado, entao a fisica e a mesma". Isso era falso.

**Causa:** quando corrigi o bug de 9216x (commit `670cbaf`), `_diffuse` ganhou o
parametro `L` (12 parametros). O wrapper espectral continuou com 11:

```python
def _diffuse_espectral(G_, Gn, W, H, C, D, decay, dt, nsub, wall, k_bar):
```

O monkeypatch atribui a funcao nova ao modulo sem checar aridade. A chamada do
`step` passa 12 argumentos, o wrapper aceita 11 -> `TypeError` a cada passo...
que o probe engole no `except Exception` do worker e registra como `None`. Os
`n` da tabela (2 seeds) mostram que alguns passos rodaram; o resto caiu no
caminho de falha silenciosa.

**Fix:** assinatura com `L`, `L` propagado ao `DifusaoEspectral`, e `L` na chave
de cache. Prova de que agora funciona (`teste_patch_espectral.py`):

```
|espectral - espectral|  (sanidade, deve ser 0): 0.000e+00
|espectral - explicito|  (nsub=1, deve ser >0): 1.365e+00
VEREDITO: PATCH FUNCIONA
```

## Bug B — resultado "novo" era o arquivo antigo

`proc_14c5bd6ba305` reportou exit 0 para o L61 pos-fix. Mas
`/home/fabio/.hermes/cache/scratch/estac.txt` tem mtime **23:57:47**, e o commit
da L61 (`f7785a6`) e' de **00:01:21**. O arquivo e' anterior ao proprio fix.

Os numeros que eu iria reler como "L61 confirmada" sao os numeros pre-fix:
`rho=+0.762 p=0.0280`, amplitude 0.0992. O processo reportou sucesso sem
escrever nada.

## As duas licoes

**1. "Resultado identico" entre dois metodos diferentes e' um alarme, nao uma
confirmacao.** Se dois solvers deveriam diferir em algum regime (aqui, `nsub=1`
faz o explicito ser grosseiramente impreciso) e nao diferem, a hipotese correta
e' "o segundo metodo nunca rodou". Exigir uma diferenca conhecida — um controle
positivo de que o patch *faz algo* — antes de aceitar igualdade como evidencia.

**2. Exit 0 de processo em background nao prova que o artefato foi escrito.**
Antes de ler um arquivo de resultado, comparar `mtime` com o commit que ele
deveria refletir. Um arquivo mais velho que o fix e' resultado do codigo velho.

Ambas sao instancias do mesmo erro da L59/L60 e da Camada 3c: **medir uma coisa
e relatar outra**. O antidoto ja provou funcionar — um verificador que falha se
a condicao testada nao for a condicao pretendida.

## Verificacoes pendentes

Re-execucao lancada:
- `probe_espectral_vs_explicito.py` corrigido (`esp2.txt`)
- `probe_curva_estacionaria.py` pos-fix (`estac_posfix.txt`)

Nenhuma conclusao sobre L61 ou sobre equivalencia espectral-explicito vale ate
esses dois arquivos serem lidos e comparados com os antigos.
## L63.  espectral vs explícito: agora é uma medida, e a resposta é "indistinguíveis"

Data: 2026-12-14. Terceira tentativa. As duas primeiras eram inválidas (L62).

## O que estava errado nas duas primeiras

1. **Run 1:** o wrapper `_diffuse_espectral` tinha 11 parâmetros, mas `_diffuse`
   passou a ter 12 quando ganhou `L`. O monkeypatch era inerte; os dois "solvers"
   eram o mesmo código. `delta=0,0000 p=1,000` em 3 de 4 intensidades era a
   assinatura do bug, não física.

2. **Run 2:** o patch funcionava, mas `instalar_espectral()` é **global no
   módulo** e nunca era desinstalado. O pool reutiliza workers: uma tarefa
   "explícito" que caía num worker que já tinha rodado "espectral" rodava o
   solver errado. As linhas "explícito" eram mentira.

Corrigido com `try/finally` que restaura o original em volta de cada tarefa.

## O resultado válido

4 intensidades × 4 seeds × 2 solvers = 32 tarefas (707 s anterior, 32 tarefas aqui).

```
  emit     solver   n   G_med    sig0      R  Nint     f_in      sd
  0.00  explicito   4  0.0000  0.3333  0.812   0.0   0.0000  0.0000
  0.00  espectral   4  0.0000  0.3333  0.812   0.0   0.0000  0.0000
  1.00  explicito   4  0.4218  0.4339  0.922   5.0   0.0039  0.0038
  1.00  espectral   4  0.4230  0.4789  0.882   6.2   0.0124  0.0101
  4.00  explicito   4  1.6639  0.4462  1.052   6.8   0.0117  0.0111
  4.00  espectral   4  1.6872  0.5669  1.002   6.0   0.0059  0.0041
 16.00  explicito   4  6.8423  0.5355  0.769  12.2   0.0203  0.0099
 16.00  espectral   4  6.7489  0.5275  0.694  20.2   0.0388  0.0274
```

Diferenças:

```
emit= 0.00: f_in delta=+0.0000 t=nan   p=nan    (campo vazio, nada a diferir)
emit= 1.00: f_in delta=+0.0085 t=-1.58 p=0.165
emit= 4.00: f_in delta=-0.0058 t=+0.98 p=0.365
emit=16.00: f_in delta=+0.0185 t=-1.27 p=0.253
sig0 em todas: |t| <= 0.77, p >= 0.471
```

**Nenhuma diferença é significativa.** E, crucialmente, os valores agora
**variam** entre as condições — o que não acontecia quando o patch era inerte.
A variância dentro de cada condição (`sd` de 0,0038 a 0,0274) é da mesma ordem
que a diferença entre condições.

## A conclusão, e o que ela NÃO autoriza

`[FATO, com n=4]` Trocar o solver de difusão explícito pelo espectral (FFT)
**não muda** `f_in`, `sig0`, `R` ou `Nint` além do ruído, nas 4 intensidades
testadas, com 4 seeds.

O que isso **autoriza:** usar o espectral como drop-in mais rápido nos regimes
sem parede ativa (`k_bar = 0`, `wall = 0`), que é onde o operador é exato.

O que isso **NÃO autoriza:** dizer que "a física da L58/L61 é independente do
erro numérico". Duas razões:
1. a comparação é entre **dois solvers corretos** (o explícito com `nsub`
   derivado do CFL, `r = 0,1991`), não entre um correto e um quebrado;
2. `n = 4` seeds com `sd` ~ 0,01 detecta apenas efeitos grandes. Uma diferença
   de 20% em `f_in` passaria como não significativa se `sd` fosse alto o
   bastante.

Para afirmar independência do erro numérico seria preciso variar `nsub`
deliberadamente (10, 20, 40, 81) e ver se o resultado físico muda. Isso **não
foi feito** e é o teste que realmente importa.

## Lição

Duas execuções seguidas deram "os dois solvers são idênticos". A primeira era
mentira por assinatura de função desatualizada; a segunda, por estado global
vazando entre tarefas paralelas. Em ambos os casos o resultado tinha a
aparência exata de uma descoberta limpa ("equivalência perfeita!"). O que
distinguiu foi exigir que a diferença **aparecesse** num regime onde ela tem de
aparecer (`nsub=1`, onde o explícito é grosseiramente impreciso):

```
|espectral - espectral|  (sanidade): 0.000e+00
|espectral - explicito|  (nsub=1):   1.365e+00
```

Esse teste agora está no `.ci/run.sh`. **Igualdade suspeita pede controle
positivo, não comemoração.**
## L64.  L61 confirmada pós-fix: a curva f_in(emit) é monotônica, com Spearman rho=+0,833 p=0,0102

Data: 2026-12-14. `probe_curva_estacionaria.py` re-rodado **depois** da correção do
`_diffuse` (`670cbaf`). 8 intensidades × 6 seeds = 48 tarefas, 5715 s (119 s/tarefa),
**6/6 convergiram** em todas as intensidades exceto emit=0.

## Por que esta rodada vale e a anterior não

A L61 foi commitada às 00:01:21, e o `estac.txt` que eu iria reler tem mtime
**23:57:47** — anterior ao próprio commit. Ou seja: os números que eu ia usar
para "confirmar a L61" eram os números **pré-fix** (L62, Bug B). Esta rodada
(`estac_posfix.txt`) é a primeira medida da curva com a difusão correta.

## O resultado

```
  emit   n  conv   G_eq    sig0      R  Nint     f_in      sd      classe
  0.00   6  0/6    0.00  0.4882  1.146   0.0   0.0000  0.0000    MEMBRANA
  0.25   6  6/6    0.95  0.3106  1.638   6.0   0.0093  0.0079   CRESCENTE
  0.50   6  6/6    0.95  0.5384  0.928   6.0   0.0104  0.0064    MEMBRANA
  1.00   6  6/6    0.95  0.3637  0.839   5.7   0.0074  0.0130    MEMBRANA
  2.00   6  6/6    0.95  0.3517  1.151   6.5   0.0144  0.0183   CRESCENTE
  4.00   6  6/6    0.95  0.3237  1.345   8.0   0.0102  0.0059   CRESCENTE
  8.00   6  6/6    0.95  0.4404  0.944   7.8   0.0232  0.0154    MEMBRANA
 16.00   6  6/6    0.95  0.6043  0.905  15.2   0.0315  0.0176    MEMBRANA

Spearman emit x f_in: rho = +0.833   p = 0.0102
```

## O que é [FATO] e o que é [HEURÍSTICA]

`[FATO]` Com a difusão corrigida, a fração de massa confinada em compartimentos
internos **cresce monotonicamente** com a intensidade de emissão: de 0,0093
(emit=0,25) a 0,0315 (emit=16,00), rho=+0,833, p=0,0102, n=8 pontos × 6 seeds.

`[FATO]` A L58 mediu a mesma quantidade no **transiente** (3000 passos) e obteve
valores 5× a 10× maiores (0,0383 → 0,1134). A L61 mediu no **estado
estacionário** e obteve 0,0093 → 0,0315. O transiente infla o número, mas a
**tendência** é a mesma nos dois.

`[FATO]` O crescimento não é linear: `f_in` sobe de 0,0093 a 0,0315 (3,4×)
enquanto `emit` cresce 64×. Há saturação — coerente com um mecanismo em que a
massa depositada é produzida proporcionalmente a `emit` mas escapa por difusão
na mesma proporção.

`[HEURÍSTICA]` `Nint` (número de compartimentos internos) também cresce com
`emit` (0 → 6 → 15,2). Compartimentos mais numerosos e mais carregados andam
juntos. Não testei se a relação é causal.

## O que isso NÃO diz

- `p=0,0102` com **6 seeds e 8 pontos** é significativo, mas a variância dentro
  de cada condição (`sd` de 0,0059 a 0,0183) é da mesma ordem que as diferenças
  entre condições vizinhas. Pares como (0,25 → 0,50) e (0,50 → 1,00) têm
  diferenças de 0,001 e −0,003, bem dentro do ruído. **A tendência global é
  robusta; a forma exata da curva não é.**
- A classificação (`MEMBRANA` vs `CRESCENTE`) alterna sem padrão
  (M-C-M-M-C-C-M-M). A taxonomia por `R` não distingue regimes de forma
  estável aqui.
- `emit=0` tem `G_eq = 0`, então `f_in` é definido como 0 por construção. Não é
  uma medida — é ausência de campo. Incluí-lo no Spearman é discutível; sem ele
  rho cai (7 pontos).

## Comparação honesta com a L58

```
  L58: 0.0000 0.0383 0.0784 0.0645 0.0551 0.0619 0.0711 0.1134
  L61: 0.0000 0.0093 0.0104 0.0074 0.0144 0.0102 0.0232 0.0315
```

A L58 mediu com a difusão quebrada (9216× menor). Curiosamente a **forma** da
curva é parecida. Isso é um caso onde um bug grande não inverteu a conclusão
qualitativa — mas os valores absolutos estavam errados por 3-4×. Reforça a
regra: bug de fator constante pode preservar tendências e ainda assim invalidar
qualquer número citado.

## Próximo passo que importa

A pergunta aberta não é mais "existe tendência?" (existe). É **por que** existe,
e se ela sobrevive a:
1. variar `k_bar` (o campo deixa de ser puramente difusivo);
2. variar o grid (96 → 64 → 128), para excluir dependência do refinamento;
3. `decay` (0,45 vs 0,02) — muda `G_eq` e portanto a saturação.

Nenhum desses foi rodado.
## L65. 127× que não se generaliza: medir no regime do gargalo, nunca no conveniente

Data: 2026-12-14.

## O que aconteceu

Construí `girth_cli.c` (BFS por camadas em C, CSR, OpenMP) para atacar o
gargalo declarado pelo próprio autor do Leaps in Bounds:

> `notes/cage.md`, "Untried": "Faster compiled checking would make the
> remaining large generalized-polygon graphs certifiable."

O ganho medido parecia excelente:

```
      n   k  oficial  t_ofic   cli  t_cli   speedup
  20000   3        4    0.42     4   0.06      6.7x
  50000   3        3    3.26     3   0.08     39.6x
 100000   3        4   19.24     4   0.15    127.7x
```

Documentei "127×", escrevi que "o ganho cresce com n" e **extrapolei** para
"da ordem de minutos" no grafo do certificado (n = 2 072 062).

Depois rodei no grafo de verdade. Não terminou em 2 h de parede (3158 min de
CPU, ~18 núcleos). O cálculo do custo esperado deu **48,8 h-CPU** — pior que as
13,6 h do checker oficial.

## Por que o 127× era artefato

O BFS poda quando `2d + 1 >= best`.

- **Grafo aleatório, n = 100 000, k = 3–4:** girth 3–4. `best` cai para 3 no
  primeiro nível e a poda corta tudo. Custo vira `O(n·k)`.
- **Grafo do certificado, n = 2M, k = 16, girth 10:** `best = 11`, expansão até
  `d = 5`. Num expander 16-regular, a bola de raio 5 tem ~7,6×10⁵ vértices
  (> n). Cada raiz visita o grafo inteiro. Custo `O(n²·k) ≈ 6,9×10¹³`.

A economia que eu tinha era **memória** (CSR `O(n+m)` em vez de tabela `d×n`),
não operações. E o oficial, que gasta mais memória, processa **64 raízes por
palavra de 64 bits** — 64× de vantagem que eu não tinha.

## A regra que fica

**O benchmark tem de usar o regime do gargalo, não o regime onde o código novo
brilha.** Escolhi grafos aleatórios porque gerá-los era fácil (uma chamada de
`kregular`); o grafo do certificado exigia rodar um gerador de 6 min que imprime
60 MB. Essa diferença de conveniência produziu um número 3 ordens de grandeza
otimista.

Sintoma que devia ter me alertado: o girth medido nos grafos de benchmark era
3–4, enquanto o problema-alvo tem girth 10 e 2M vértices. **O benchmark não se
parecia com o alvo em nenhuma das duas dimensões que controlam o custo**
(tamanho e girth). Se as duas variáveis que determinam a complexidade diferem
entre benchmark e alvo, o benchmark não mede o alvo.

## O que sobrevive

- `girth_cli.c` é **correto**: 18/18 contra o checker oficial, em cages de girth
  5–8. Pegou um bug real (contagem de ciclo de comprimento 2 por backtrack).
- O `.s6` gerado tem SHA256 idêntico ao do certificado oficial — o grafo
  testado era o real.
- O caminho viável existe e está identificado: bit-paralelismo (64 raízes por
  palavra) **combinado** com OpenMP. O oficial já é bit-paralelo e single-thread;
  paralelizar seus blocos de 64 raízes é a mudança de menor risco. Estimativa
  (não medida): até ~36× neste host, levando 13,6 h a ~25 min.

## O que não sobrevive

A afirmação de que o `girth_cli` acelera o caso do certificado. Ela está
refutada pela execução. `docs/CAGE-CHECKER.md` foi reescrito com o veredito
negativo no topo.

## L66.  dois bugs em série, e a evidência que separa um do outro

Data: 2026-12-14.

## A sequência, com os dados na mão

O experimento "espectral vs explícito" foi rodado três vezes. As duas primeiras
deram resultados inválidos, e a comparação entre elas é o que permitiu
distinguir os dois bugs.

**Run 1 (`esp2.txt`) — assinatura corrigida, isolamento ainda quebrado:**

```
emit= 4.00: f_in exp=0.0045 esp=0.0045 delta=+0.0000 t=+0.00 p=1.000
emit=16.00: f_in exp=0.0201 esp=0.0201 delta=+0.0000 t=+0.00 p=1.000
```

**Run 2 (`esp3.txt`) — assinatura corrigida E isolamento corrigido:**

```
emit= 4.00: f_in exp=0.0117 esp=0.0059 delta=-0.0058 t=+0.98 p=0.365
emit=16.00: f_in exp=0.0203 esp=0.0388 delta=+0.0185 t=-1.27 p=0.253
```

A diferença entre os dois runs é **só** o `try/finally` que restaura
`_diffuse` em volta de cada tarefa. O `esp2` já tinha a assinatura de 12
parâmetros correta — e ainda assim dava `delta=0` exato em duas das quatro
intensidades. Isso prova que a aridade era apenas o **primeiro** bug, e que o
vazamento de estado global entre workers do pool era o **segundo**, independente.

Sem `esp2` no histórico, eu teria atribuído tudo à aridade e o segundo bug
sobreviveria — porque a correção do primeiro "consertou" dois dos quatro casos e
o resultado voltaria a parecer limpo.

## O padrão que aparece três vezes nesta sessão

| # | Sintoma | Causa real | O que parecia |
|---|---|---|---|
| 1 | `delta=0,0000 p=1,000` em 3/4 | wrapper de 11 params vs 12 | "equivalência perfeita" |
| 2 | `delta=0,0000 p=1,000` em 2/4 | estado global vazando no pool | "equivalência perfeita" |
| 3 | 127× de speedup | regime de poda (girth 3–4) | "aceleração real" |

Os três produziram números com aparência de descoberta. Os três eram artefato
de configuração, não de física nem de algoritmo.

## A regra operacional

**Bug de fator constante e bug de estado compartilhado não se anunciam — eles
produzem resultados que parecem bons.** Por isso:

1. Igualdade suspeita exige controle positivo. Se dois métodos deveriam diferir
   em algum regime, force esse regime e exija que a diferença apareça. O teste
   `|espectral - explicito| = 1,365` com `nsub=1` é o que faltava; agora está no
   `.ci/run.sh`.
2. Benchmark exige o regime do alvo. Se o tempo depende de `n` e do girth,
   medir num `n` pequeno com girth 3–4 e extrapolar para `n = 2M` com girth 10
   não é extrapolação — é outra pergunta.
3. Contar falhas descartadas. O probe original engolia exceções e reportava só
   as tarefas que sobreviveram. Agora imprime `FALHAS: nenhuma` ou a lista, e
   `esp3` mostra explicitamente que nenhuma tarefa foi perdida.

## O saldo honesto da sessão

- **Zero resultado matemático novo.** Nenhum recorde, nenhuma submissão.
- Duas refutações limpas: a equivalência espectral (L62) e o acelerador de
  girth (L65).
- Uma confirmação válida: `f_in` cresce com `emit`, rho = +0,833, p = 0,0102,
  medido pela primeira vez com a difusão correta (L64).
- Três bugs encontrados **porque** havia controle, não porque alguém desconfiou.

O gargalo do projeto não é gerar hipóteses — é que cada hipótese custa horas de
CPU para ser refutada, e a sessão refutou três em ~10 h de máquina. Esse é o
número que precisa crescer.

## L67. Auditoria de grid da L64: INCONCLUSIVA por falta de poder, nao por resultado

`probe_curva_estacionaria.py` ganhou `--D`, `--decay`, `--k-bar` (antes fixos no
codigo). Com `L=1.0` fixo e `N=1500` fixo, variar `W` e' refinamento genuino:
densidade constante, so' a resolucao do campo muda.

```
W    n  f_in(emit=0.25/0.5/1/2/4/8/16)                        conv  rho     p(exato)
 80  6  0.0065 0.0128 0.0224 0.0765 0.0198 0.0331 0.0284       6/6  +0.786  0.0279
 96  6  0.0093 0.0104 0.0074 0.0144 0.0102 0.0232 0.0315       6/6  +0.833  0.0154
```

Por intensidade, Welch com n=6/grid: **0/7 significativas** (|t| max = 1,61).

### Por que isso NAO e' invariante

As razoes W80/W96 vao de 0,70 a 5,31 (spread 7,6x). Mas o teste nao tem poder
para decidir: a minima diferenca detectavel a 80% de poder e'

```
emit   MDE      media W96   mudanca minima detectavel
0.25   0.0118   0.0093      127%
0.50   0.0258   0.0104      248%
1.00   0.0353   0.0074      477%
2.00   0.1077   0.0144      748%
4.00   0.0297   0.0102      291%
8.00   0.0259   0.0232      112%
16.00  0.0248   0.0315       79%
mediana: 248%
```

Com n=6 so' detectaria o grid mudando `f_in` em 79%-748%. Nenhum teste de
invariancia com esse poder pode dar veredito. O resultado correto e'
**INCONCLUSIVO**, nao "invariante".

### Regra
Antes de rodar um teste de invariancia, calcular o MDE a partir dos `sd` ja'
conhecidos. Se MDE/media > 50%, o teste nao vale a CPU -- aumentar n ou mudar
de metrica primeiro.

## L68. O p-value da L64 estava otimista: usar permutacao exata em n<=9

A L64 reportou `rho=+0.833 p=0.0102` (aproximacao assintotica, t de Student).
O teste exato por enumeracao das 40320 permutacoes da'

```
W=96: rho=+0.8333  p exato=0.0154   (620/40320 permutacoes com |rho|>=0.833)
W=80: rho=+0.7857  p exato=0.0279
```

A assintotica **subestima** o p em 1,5x com n=8. A conclusao sobrevive (ambos
< 0,05), mas o numero publicado estava errado.

### Regra
`n<=9`: p por permutacao exata (40320 ou 362880, instantaneo). `n>9`: reportar
que e' aproximacao. Nunca citar p assintotico de n=8 como se fosse exato.

### Corolario: remover o ponto de f_in=0 nao fortalece o resultado
Sem `emit=0` (que tem f_in=0 por construcao), o n cai para 7 e o p **piora**
para W=96 (0,136), embora melhore para W=80 (0,033). O `emit=0` e' ponto
legitimo -- nao e' outlier, e' o controle nulo. Mante-lo.


## L69. CPU/REAL separa "lento" de "bloqueado" -- e o diagnostico que eu dei primeiro estava errado

Um processo de calibracao (1 tarefa, `nproc=1`, 40000 passos) rodou 900 s de
parede queimando so' **3,41 s de CPU**. Concluí "lock do numba". Errado: rodei
os mesmos comandos com a maquina vazia e ambos computaram normalmente.

```
condicao                                     REAL     CPU    CPU/REAL  veredito
a) nproc=1,  2000 passos, maquina vazia     232,30s  244,0s    1,05    computa
b) nproc=1,   500 passos, maquina vazia      59,31s   70,9s    1,20    computa
c) nproc=1, 40000 passos, pool de 6 ativo      900s    3,41s   0,004    BLOQUEADO
```

`timeout` na frente do comando NAO foi a causa (b prova). O codigo NAO e' a
causa (a prova). A unica variavel que mudou em (c) foi o pool de 6 rodando.

### Regra
Antes de nomear um mecanismo ("lock", "cache miss", "GIL"), medir **CPU/REAL**:

- `CPU/REAL ~ 1` -> computando; o problema e' custo.
- `CPU/REAL ~ 0` -> bloqueado; o problema e' contencao ou espera.

Sem essa razao, "lento" e "travado" sao indistinguiveis e qualquer diagnostico
de mecanismo e' chute. Corolario: **nunca rodar um job de calibracao enquanto
outro pool do mesmo modulo esta' ativo** -- o numero que sai nao e' o custo da
tarefa, e' o custo da contencao.

### E o custo real de W=80 (medido, sem contencao)
`2000 passos -> 232 s`; extrapolando para 40000 passos: **~4640 s/tarefa**.
O pool de 6 fez 48 tarefas em 4604 s porque a maioria converge em 30500
passos e 6 rodam em paralelo. O smoke de 800 passos (0,8 s/tarefa) mediu
**outra coisa**: tarefas que convergem cedo abortam o loop, entao o custo por
tarefa nao e' linear no teto de passos.


## L70. `f_in` rodou sem barreira: `k_bar=0` desliga o mecanismo que a metrica deveria medir

Antes de gastar CPU num teste de `decay`, derivei o limite analitico. O limite
nao existe, e o motivo e' que **o mecanismo estava desligado**.

### A cadeia, lida no codigo

```
genesis_v1.py:1517   if c.k_bar > 0.0 or c.wall_probe:
                         self.wall[:] = 0.0
                         _wall_density(...)
genesis_v1.py:1140   ka = D * dts * (1.0 - k_bar * wall[a]) / dx2
```

Dois fatos:

1. Com `k_bar = 0` (default de `probe_curva_estacionaria.py`, e de L58/L61/L64),
   `wall[]` **nao e' nem preenchido** -- fica todo zero.
2. Mesmo preenchido, `(1 - 0*wall) = 1` em toda celula: a parede nao reduz nada.

Logo `D_eff = D` em todo lugar. **A membrana nao barra o campo.** `f_in`, que
conta massa em regioes internas, mede **geometria de fragmentacao**, nao
compartimentalizacao por barreira.

### E a escala de comprimento confirma

```
D=0.35, decay=0.02, L=1.0
ell = sqrt(D/decay) = 4.18        celulas por ell (W=80): 335
L   = 1.00                        celulas por caixa    :  80
ell/L = 4.2
```

O campo decai numa escala 4,2x **maior** que a caixa. Dentro de `L=1` ele e'
praticamente uniforme, entao a fonte nao cria estrutura espacial -- `f_in`
nao pode estar medindo um gradiente mantido por parede.

### Isso ja estava previsto na L55, mas ninguem ligou os pontos

L55 mediu `sigma0` caindo de 0.6008 (n_emit=0) para 0.2574 (n_emit=300) e
chamou de "parede piora com emissao". A L64 mediu `sigma0` **subindo** de volta
a 0.6043 em emit=16. Se a parede piorasse monotonamente, nao voltaria.

A contradicao nao esta' nos dados: esta' em interpretar `sigma0`/`f_in` como
medidas de barreira num sistema onde `k_bar=0` remove a barreira.

### Regra (reforco da L18, agora com nome)
Antes de rodar qualquer metrica de "confinamento", imprimir o coeficiente que
implementa o confinamento. Aqui: `1-k_bar*wall`, com `k_bar=0` -> 1.000.
**Se o parametro que liga o mecanismo esta' no valor que o desliga, a metrica
nao mede o mecanismo.** Nao e' suficiente o mecanismo "existir no codigo".

### O teste que decide
`k_bar=0.99` reduz a condutividade de face de 0.2000 para 0.0020 (fator 100,
estavel: k<=0.25). Rodando 8 intensidades x 3 seeds, W=80.

- Se `f_in` mudar: a metrica responde a barreira, e L64 sem barreira nao fala
  de compartimento.
- Se `f_in` nao mudar: "interior fechado" e' geometrico puro, independente
  de permeabilidade -- e a L55 estava certa por outro caminho.


## L71. `k_bar=0.99` NAO move `f_in` -- e isso fecha a questao do compartimento

O teste da L70. `k_bar=0.99` reduz a condutividade de face 100x (0.2000 ->
0.0020, estavel). 8 intensidades x 3 seeds, W=80, 24 tarefas, 2078 s,
0 falhas, 3/3 convergencia.

```
  emit   f_in k=0   f_in k=.99   razao   t_Welch   sig
  0.25     0.0065      0.0054     0.83    -0.23    nao
  0.50     0.0128      0.0061     0.48    -0.72    nao
  1.00     0.0224      0.0343     1.53    +0.55    nao
  2.00     0.0765      0.0648     0.85    -0.23    nao
  4.00     0.0198      0.0319     1.61    +0.86    nao
  8.00     0.0331      0.0479     1.45    +0.51    nao
 16.00     0.0284      0.0362     1.27    +0.77    nao
0/7 significativas; razoes entre 0.48 e 1.61 (spread 3.4x, sem direcao)
Spearman k99: rho=+0.679 p=0.1095  (mesma forma da curva, mesmo ruido)
```

Bloquear a barreira em 100x **nao muda** quanto sinal fica dentro. Portanto
`f_in` **nao mede barreira de permeabilidade**. Mede geometria: quantas regioes
fechadas a malha de ligacoes delimitou, e quanta massa cai nelas por estar o
campo praticamente uniforme (`ell/L = 4.2`).

### Mas `Nint` e `sig0` reagem -- e na ordem invertida

```
  emit   Nint k=0  Nint k=.99    sig0 k=0  sig0 k=.99
  0.25       3.3        3.0        0.3826     0.4775
  0.50       5.5        5.7        0.3775     0.2265
  1.00       6.5        8.7        0.5099     0.4775
  2.00      10.8        7.3        0.4981     0.4342
  4.00       6.8       12.3        0.4376     0.3484
  8.00      12.3       21.7        0.4306     0.3248
 16.00      13.2       25.7        0.6048     0.2798
media Nint:  8.3       12.1  (1.4x)      -- sig0 despenca de 0.60 para 0.28
```

`k_bar` alto **aumenta** `Nint` (1.4x) e **derruba** `sig0` no regime alto.
A leitura: a barreira impede o nutriente de circular, o sistema nao se
reorganiza, e fragmenta mais (mais regioes fechadas, piores). E' coerente com
a L55 ("Nint conta cacos"), agora com a causa: **Nint sobe porque o sistema
para de se organizar, nao porque aprendeu a compartimentalizar.**

### O que isto fecha

```
L53  compartimento com sinal dentro?    SIM em 1 braco (f_in=0.0325, 50% seeds)
L54  o que controla a magnitude?        Nint (bimodal, 50%)
L55  o que controla Nint?               n_emit -> GEOMETRICO, sem mecanismo
L70  o instrumento media barreira?      NAO: k_bar=0 desliga a barreira
L71  ligar a barreira muda f_in?        NAO (0/7, 100x de bloqueio)
```

A linha fecha **NEGATIVA e completa**. Nao ha' compartimento mediado por
permeabilidade neste sistema, e nao ha' como haver: o comprimento de difusao
(4.18) excede a caixa (1.0), entao o campo nao tem estrutura espacial para
ser confinada. Para que `f_in` significasse algo, seria preciso
`decay >= D/L^2 = 0.35`, isto e' ~18x o valor usado.

### Predicao falsificavel (nao testada)
Com `decay = 0.35` (ou seja `ell ~ L`), o campo passa a ter estrutura na escala
da caixa e `k_bar` deve mover `f_in` de forma mensuravel. Se mesmo la' nao
mover, a metrica e' geometrica em qualquer regime e deve ser descartada.

### Regra
Uma metrica de confinamento precisa de um **comprimento de confinamento menor
que o dominio**. Antes de medir `f_in`, calcular `sqrt(D/decay)` e comparar
com `L`. Se for maior, o campo nao esta' confinado por nada -- a metrica mede
recorte geometrico do campo uniforme.


## L72. `decay=0.35` nao salva `f_in`: a metrica esta' morta, e o pre-registro acertou

Previsao registrada ANTES (confianca H0 55% / H1 45%): com `ell/L = 1.00` o
campo ganha estrutura na escala da caixa e `f_in` passaria a responder a
`k_bar`. Criterio: >=3 de 7 significativas mantem a metrica; 0-1 aposenta.

```
decay=0.35, W=80, 3 seeds, ell/L=1.00
  emit   f_in k=0   f_in k=.99   razao      t   sig
  0.25     0.0078      0.0173     2.22   +0.75  nao
  0.50     0.0585      0.0277     0.47   -0.90  nao
  1.00     0.0024      0.0230     9.58   +1.48  nao
  2.00     0.0081      0.0078     0.96   -0.05  nao
  4.00     0.0167      0.0370     2.22   +0.61  nao
  8.00     0.0084      0.0259     3.08   +1.87  nao
 16.00     0.0330      0.0300     0.91   -0.66  nao
0/7 significativas.
```

A previsao especifica de H1 ("emit>=4 com efeito >= 2 sd") falhou nas tres
intensidades: emit=4 `FALHOU`, emit=8 `FALHOU`, emit=16 `FALHOU`.

### O que isto fecha, definitivamente

```
k_bar=0.02 (uniforme):  0/7   -> nao mede barreira (campo sem estrutura)
k_bar=0.99 (100x):      0/7   -> barreira ligada nao muda f_in
decay=0.35  (ell=L):    0/7   -> nem com estrutura espacial na escala certa
```

Tres regimes, tres vezes zero. **`f_in` nao mede confinamento em regime algum.**
E' uma razao de massa sobre uma particao geometrica; ela muda quando a
geometria muda e nao muda quando a fisica de transporte muda.

### Por que o pre-registro valeu a pena
Eu dei 45% para "a metrica se salva". Se eu tivesse escrito a conclusao depois
de ver os numeros, a tentacao de dizer "tendencia positiva em emit=1 (razao
9.58x!) e emit=8 (rho +0.667)" seria enorme. As razoes **sao** grandes em dois
pontos -- e sao ruido, com t=+1.48 e +1.87, porque o sd e' da mesma ordem da
media. O pre-registro e' o que impede essa leitura.

### Custo total da linha (para o registro de honestidade)


```
experimento                        tarefas   parede    veredito
L67  grid W=80                     48        4604 s    inconclusivo (MDE 248%)
L71  k_bar=0.99, decay=0.02        24        2078 s    negativo
L72  decay=0.35, k_bar=0 e 0.99    48        1416 s    negativo
total                              120       8098 s    ~2,25 h de maquina, 0 achado
```

### Regra final
Uma metrica sem verificador independente e' uma metrica que nao pode ser
refutada por construcao -- so' por acumulo de nulos. 120 tarefas para concluir
"nao mede nada" e' o preco de nao ter, desde o inicio, um criterio externo ao
proprio sistema.

