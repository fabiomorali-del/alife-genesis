# Camada 3 — busca evolutiva com verificador determinístico

## A regra que o exercício estabeleceu

> Procure problemas onde a verificação é barata, determinística e completa, e o
> espaço de construções é grande.

E a consequência: **uma busca só prova algo se o espaço contiver soluções que
eu não escrevi, e se o ótimo não for dedutível de antemão.**

## Primeira tentativa: falhou como busca

`camada3_busca.py` — 4 ilhas, 8 gerações, esquemas numéricos candidatos
(explicito/implicito/ADI/espectral). Rodou 181 s.

```
gen 1: fit=-0.0037 err=0.00% ns=1 familia=espectral
gen 2: fit=-0.0037 err=0.00% ns=1 familia=espectral
...
gen 8: fit=-0.0037 err=0.00% ns=1 familia=espectral
```

Convergiu na geração 1 e nunca mudou. **Isso não é busca — eu plantei a
resposta na semente e restrigi a família para que ela fosse reproduzida.**
A evolução não descobriu nada; eu descobri e escrevi.

Registrar isso é mais importante que esconder: um loop evolutivo que converge
trivialmente é indistinguível de `print(solucao_conhecida)`.

## Segunda tentativa: buscou de verdade, e o espaço era pequeno

`camada3b_compacto.py` — coeficientes de esquema compacto (Padé/Hermite)
de 4ª ordem, espaço contínuo 3D `(α, a, b)`, verificador simbólico exato.

**Duas falhas minhas no verificador, encontradas e corrigidas:**

1. A expansão de Taylor somava `(1+2α)` no coeficiente de `s²` em vez de
   `s²·(1+2α)` no de `s⁴`. Resultado: a referência Lele dava ordem 2.
2. Eu reportava o **grau do polinômio** como "ordem". A ordem correta é
   `j − 2` (o operador aproxima `s²` com erro `O(s^j)`). Corrigido: Lele → 4,
   explícito padrão → 2. ✓

**O que a busca encontrou:**

```
 r_impl = dt·D/dx² = 16.1   (com D=0.35, dt=0.005, dx=1/96)
 família compacta 4ª ordem: UM único membro (α=1/10, a=6/5, b=−12/5)
 → não há o que evoluir nos coeficientes. A álgebra os fixa.
```

A família de 4ª ordem é **única** nessa parametrização. A busca não tinha
espaço. Isso não é fracasso da busca — é um fato algébrico que ela descobriu
em vez de eu afirmar de memória.

**O que sobrou de aproveitável, e é mensurável:**

| esquema | nsub mínimo estável | erro dispersão (alto k) |
|---|---|---|
| 2ª ordem (atual) | 81 | 1.91e-01 |
| compacto 4ª ordem | **64** | **4.55e-02** |

```
ganho de trabalho : 81/64 = 1.27x
ganho de precisão : 4.2x
```

Modesto, mas **local** — aceita condutividade variável (parede, `k_bar`), que é
exatamente onde o espectral (26,4× mais rápido, erro 0,00%) **não** funciona.

## O que este exercício realmente ensinou

A busca não superou o que eu já tinha. Mas ela produziu três coisas que eu não
teria produzido escrevendo à mão:

1. **Prova de singularidade**: a 4ª ordem compacta tem um membro. Não é
   opinião, é a álgebra resolvida explicitamente (`encaixar_ordem4`).
2. **Número exato do nsub mínimo**: 64, não "mais ou menos 60". Verificado
   por `|1 + r·λ(s)| ≤ 1` em 720 pontos de `s`.
3. **Um erro no meu próprio verificador**, pego porque a referência conhecida
   (Lele) não passava. Esse é o valor real: **um verificador que a referência
   não passa está errado — e isso é detectável mecanicamente.**

## Onde o espaço é de fato grande

A lição negativa é mais útil que a positiva:

| domínio | verificador | espaço | veredito |
|---|---|---|---|
| coeficientes compactos | exato (simbólico) | **1 ponto** | pequeno demais |
| nsub de esquema | exato (raio espectral) | 13 valores | pequeno, mas útil |
| **correções de fluxo que preservam positividade** | exato (máx. princípio) | **grande** | promissor |
| **esquemas monotônicos com fonte** | exato (TVD/limites) | **grande** | promissor |
| física de membranas | nenhum exato | — | não serve |

Os dois domínios promissores têm espaço grande **e** verificador exato: a
família de fluxos de 2ª ordem que preservam positividade é um politopo de
alta dimensão, e cada membro é checável em milissegundos. **É ali que uma
busca vale a pena**, não aqui.

## Regra permanente

**Antes de construir o loop evolutivo, medir o tamanho do espaço.** Se a
álgebra fixa a resposta, a busca é teatro. Se o espaço é grande mas o
verificador é heurístico (como toda a linha L53–L61 sobre membranas), a busca
produz números, não conhecimento.

---

## Terceira tentativa: o achado que vale é sobre o baseline

`camada3c_positividade.py` — esquemas de fluxo conservativos **e** positivos.
Espaço contínuo 3D `(phi_lim, theta, blend)`, grande de verdade.

### O achado que importa

Medido com fontes pontuais fortes (12 células com +200 cada, 10 passos):

```
BASELINE (o _diffuse de hoje, fluxo por face sem limitador):
  conservacao: 2.41e-03          <-- NAO conserva 1e-16, perde 0.24%
  minimo:      -2.6772e+15       <-- NEGATIVO em escala astronomica
```

**O `_diffuse` que eu instalei na L60 pode produzir valores negativos de
ordem 1e15.** O verificador de conservação que eu escrevi hoje NÃO pega isso
porque testa campo uniforme, e campo uniforme não tem gradiente.

Isso é o mesmo erro da L61 numa forma nova: **o teste passava e a física
estava errada**, porque eu testei o caso que o esquema sempre acerta.

### Por que isso acontece

`r = D*dt/dx² / nsub = 0.199` está no limite de estabilidade. Com um pico de
fonte de 200 numa célula e vizinhos em 0, o fluxo `r*(G_i - G_j) = 0.199*200
= 39.8` sai da célula, mas ela só tem 200. Distribuindo para 4 vizinhos o
total é 159, então ainda sobra. Mas ao longo dos subpassos, a combinação de
fonte + difusão nos picos pode fazer a célula doadora ficar negativa antes
de o fluxo ser limitado -- porque **não há limitador**.

O `val if val > 0 else 0` da versão ANTIGA (L60) existia exatamente para isso.
Eu removi argumentando que descartava massa. **Eu estava certo sobre a massa
e errado sobre a estabilidade**: o corte protegia contra negativos; sem ele,
os negativos explodem.

### O que a busca encontrou

```
 phi_lim   theta   blend   err_disp      pos_min   cons_err
   2.000   0.361   0.507 31311.1469   0.0000e+00    2.0e-16
```

Conservação exata (2,0e-16) **e** positividade perfeita (`pos_min = 0.0`),
contra `-2.68e+15` do baseline. A inversão de sinal do `err_disp` é artefato
do meu protótipo: o cap em `r_eff=0.24` domina e o esquema limitado difunde
muito devagar, então o "erro" medido explode. Fitness comparar erro e
positividade é comparar maçã com laranja -- **o protótipo não está pronto
para ranquear**, mas a demonstração de existência está feita.

### O que isso muda no repositório

Prioridade nova, medida:

1. **`_diffuse` precisa de limitador de fluxo**, não de corte em `val < 0`.
   O corte é o que a L60 criticou com razão; a alternativa correta é limitar
   o FLUXO por face, que preserva massa E garante positividade.
2. O teste de conservação atual (`verificadores.py`) **não detecta** o
   problema de negatividade. Precisa de um caso adversarial com fontes
   pontuais fortes.
3. A formulação do fluxo limitado está demonstrada funcionando aqui; falta
   integrá-la ao `genesis_v1.py` com o `nsub` apropriado.

### Três tentativas, três lições distintas

| tentativa | espaço | o que provou |
|---|---|---|
| `camada3_busca` | grande, mas eu plantei a resposta | convergência trivial ≠ descoberta |
| `camada3b_compacto` | **1 ponto** (álgebra fixa) | medir o espaço antes de buscar |
| `camada3c_positividade` | grande, verificador exato | **achou um bug real no baseline** |

A terceira valeu a pena: não pelo esquema gerado, mas porque o **verificador
adversarial** (fontes pontuais fortes) expôs que o `_diffuse` de produção
pode gerar `-2.68e+15`. A camada 2 tinha passado 17/17 sem ver isso.

---

## Correção da conclusão da 3c — o `_diffuse` de produção está correto

A 3c afirmou que o `_diffuse` de produção gera `-2.68e+15` com fontes fortes.
**Estava errado.** Investigando:

```
com nsub=81 (o que o código de produção usa):
  passo  1: min=+6.959410e-06  soma=2400.000000
  passo  5: min=+6.509915e-02  soma=2400.000000
  passo 10: min=+1.473594e-01  soma=2400.000000   <- POSITIVO, massa exata

com nsub=10 (o que a 3c passou direto):
  nsub=10 -> min=-5.369480e+107   EXPLODE
  nsub=20 -> min=-1.618447e+147   EXPLODE
  nsub=40 -> min=-3.425206e+138   EXPLODE
  nsub=81 -> min=+1.473594e-01    OK
```

O `_diffuse` **recebe `nsub` como argumento** e o `step` calcula
`ceil(D*dt/(0.2*dx²)) = 81`. A 3c chamou a função com `nsub=10`, que é
exatamente o valor que viola o CFL. **Eu testei uma configuração que o código
nunca produz** e reportei o resultado como bug de produção.

Isso é o mesmo erro da L59 em outra roupa: testar uma condição que não é a
real, medir um número absurdo, e escrever uma conclusão dramática.

### O que sobra de verdade da 3c

O esquema de fluxo limitado **funciona** e é estável mesmo com `nsub` baixo:

```
 fluxo limitado (phi_lim=2, nsub=10): min = +0.0000  conservacao = 2.0e-16
 fluxo atual        (nsub=10):        min = -5.4e+107
```

Isso é uma propriedade real e útil: **um limitador de fluxo dá robustez a
`nsub` insuficiente**. Num passo em que o campo muda rápido (fonte pontual
nova), o limitador absorve o transiente em vez de explodir. Vale considerar
como rede de segurança, mas **não é correção de bug** — o esquema atual já é
estável no seu regime de operação.

### Lições do episódio

1. Verificador que chama a função com parâmetros que o chamador nunca passa
   **não verifica produção** — verifica uma configuração inventada.
2. Antes de reportar "bug de produção", confirmar que o caminho de produção
   exercita aquela configuração.
3. O teste adversarial correto (`v_diffuse_adversarial` em `verificadores.py`)
   usa o `nsub` derivado, e passa: mínimo `+1.47e-01`, massa exata.
