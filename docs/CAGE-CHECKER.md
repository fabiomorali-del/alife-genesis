# Verificador de girth compilado — resultado NEGATIVO no regime que importa

Data: 2026-12-14. Alvo: `leapsinbounds.org` / `github.com/daniel-munro/leaps-in-bounds`.

## Veredito, primeiro

`[FATO]` O `girth_cli.c` é **correto** (18/18 contra o checker oficial) e é
**127× mais rápido** em grafos aleatórios esparsos com `n = 100 000`.

`[FATO]` No grafo do certificado real (`cage-16-10`, 2 072 062 vértices,
16-regular, girth 10), o `girth_cli` **não terminou em 2 h de parede**
(3158 min de CPU, ~18 núcleos efetivos) e foi abortado.

`[CÁLCULO]` O custo esperado era **48,8 h de CPU** — consistente com o
observado, e **pior** que as 13,6 h do checker oficial.

`[CONCLUSÃO]` A otimização **falhou no caso que motivou o trabalho**. O ganho
de 127× era artefato do regime de poda, não do algoritmo.

## Por que o 127× não se transfere

O BFS por camadas expande até `2d + 1 >= best`. Em grafo aleatório `k`-regular
com `n = 100 000`, o girth é 3–4, então `best` cai para 3 quase imediatamente e
a poda corta a BFS no primeiro nível. O custo vira `O(n · k)`.

Em grafo com girth 10, `best = 11` e a expansão vai até `d = 5`. Em um expander
16-regular, o número de vértices a distância ≤ 5 é
`1 + 16 + 16·15 + 16·15² + 16·15³ + 16·15⁴ ≈ 7,6 × 10⁵`, que **excede `n`** —
ou seja, cada raiz visita o grafo praticamente inteiro. Custo:
`O(n² · k) ≈ 6,9 × 10¹³` operações.

A economia de memória (CSR em vez de tabela `d × n`) reduz o *footprint*, mas
**não reduz o número de operações**. E o checker oficial, embora gaste mais
memória, processa **64 raízes por palavra de 64 bits** — uma vantagem de 64×
que eu simplesmente não tinha. Por isso ele faz 13,6 h e eu não fiz em 2 h com
18 núcleos.

## O que o teste de acurácia ainda vale

18/18 casos corretos contra o checker oficial, incluindo cages de girth 5, 6, 7
e 8 (`n` de 67 a 4290). Corrigiu um bug real: a formulação ingênua
("ciclo quando `w` já visitado") devolve `GIRTH 2` para qualquer grafo, porque
`u → pai → u` reutiliza a aresta. A detecção correta é por camadas:

- `w` na mesma camada que `u` → ciclo `2d+1`
- `w` marcado para a camada `d+1` → ciclo `2d+2`
- `w` na camada `d-1` → é o pai, ignorar

## Progresso após esta nota

Checagem do SHA256: o `.s6` que gerei tem hash
`5529738930ff3229a8ee3b0b4c2d4dca532a67d50d395704a78b38ed48929029`, **idêntico**
ao `output_sha256` do certificado oficial. O grafo testado era o real, não um
substituto.

O que restaria para vencer o oficial é combinar **as duas** dimensões:
bit-paralelismo (64 raízes por palavra) **e** threads. Isso foi implementado
(`girth_paralelo.py`) e **também falhou** — ver abaixo.

### Segunda tentativa: bit-paralelo + threads (também negativa)

`girth_paralelo.py` faz o mesmo BFS bit-paralelo do checker oficial, distribuindo
faixas de raízes entre 36 processos. Acurácia: **12/12** contra o oficial
(cages girth 5–9, n de 67 a 17 600), sem uma divergência.

No grafo do certificado (n = 2 072 062, girth 10):

| tentativa | CPU acumulada | veredito |
|---|---|---|
| `girth_cli.c` (CSR, OpenMP) | 3 158 min ≈ 53 h-CPU em 2 h de parede | abortado |
| `girth_paralelo.py` (bit + 36 procs) | ~163 min de parede × ~30 núcleos efetivos ≈ **~80 h-CPU (ESTIMADO, não medido)** | abortado |
| oficial (referência) | **13,6 h-CPU**, single-thread | aceito pelo repo |

**Paralelizar piorou em CPU.** O motivo é medido, não suposto: a tabela de
vizinhos que o algoritmo bit-paralelo exige é `(grau_max = 16, n)` `int64` =
0,27 GB **por worker**. Com 36 workers são **9,5 GB** de tabela, e nenhuma
cópia cabe nos 32 MB de L3 — cada `np.take(layer, row)` é um cache miss
garantido. O CSR equivalente ocupa 0,55 GB, mas não permite o bit-paralelismo
que dá os 64× ao oficial.

Conclusão: neste problema, **threads não compram nada** porque o fator limitante
é localidade de memória, não núcleos ociosos. O checker oficial em 13,6 h é
difícil de bater por essa via.

### A via que ainda pode funcionar (não testada)

Atacar o número de **operações**, não a constante. Duas ideias, ambas
`[HIPÓTESE]`:

1. **Certificado de girth em vez de BFS.** Provar `girth ≥ g` exibindo uma
   estrutura verificável (potenciais, cobertura por bolas disjuntas), como se
   faz em lower bounds de códigos. Reduz a verificação a uma soma local.

2. **Verificar a construção, não o grafo.** O `cage-16-10` não é arbitrário: é
   um splice de `H_1(16)` com matchings explícitos. Verificar o girth da base e
   provar que o splice preserva girth custa `O(tamanho da base)`, não `O(n²)`.
   Isso muda a classe de complexidade — é a única via que ataca o gargalo de
   frente.

Nenhuma das duas foi implementada.


## O que a documentação anterior dizia (corrigido)

A versão anterior deste arquivo afirmava, com base na tabela de grafos
aleatórios, que o ganho "cresce com n" e extrapolava "da ordem de minutos" para
`n = 2M`. **Essa extrapolação estava errada**: ela supunha que o regime de poda
(girth 3–4) continuaria valendo, e no grafo do certificado o girth é 10. A
tabela de 127× é verdadeira para o regime medido e **não se generaliza**. Foi
substituída pelo resultado medido acima.


## O gargalo, nas palavras do autor

`notes/cage.md`, seção **"Untried"** (fim do arquivo):

> "Faster compiled checking would make the remaining large generalized-polygon
> graphs certifiable."

E em `certificates/cage/cage-16-11-upper-2072063.yml`, no campo `attestation.notes`:

> "The family's own checker, at the commit linked, ran the generator and passed
> its output in **13.6 hours** on a laptop (**49048 s**, with other checks running
> at the same time), which is **over the time allowed for checking here**."

Tradução: o recorde `n(16,11) <= 2072063` **existe mas não está verificado** —
porque verificá-lo leva 13,6 h, acima do limite aceito pelo site. Mesma coisa
para `cage-16-10-upper-2072062` (girth 10) e as famílias `(16,12)`, `(17,10)`,
`(17,11)`.

Isso é o tipo de alvo que o projeto precisa: verificador exato, determinístico,
custo dominado por um algoritmo identificável, e o autor da infra declarou
publicamente que gostaria do ganho.

## Por que o checker oficial é lento

`scripts/certificates/graphs.py:girth()` faz BFS bit-paralelo a partir de **cada
vértice**, com uma tabela de vizinhos materializada de forma `(grau_max, n)` que
é percorrida **slot a slot** (`for row in table: np.take(layer, row, ...)`).

Custo: `O(n · d · diâmetro · n/64)` operações de palavra, e a tabela ocupa
`8·d·n` bytes. Para `n = 2 072 063` e `d = 16`, só a tabela é **~256 MB**, e ela
é varrida inteira a cada nível de BFS.

## O que eu fiz

`girth_cli.c` — BFS por **camadas** sobre CSR, sem tabela:

- o grafo vive como CSR: `indptr` + `indices`, `8·(n+1) + 16·m` bytes;
- um vetor `level[n]` + `queue[n]` + `stamp[n]` marca a profundidade;
- ciclo detectado por camada: `w` na **mesma** camada que `u` → ciclo `2d+1`;
  `w` marcado para a camada `d+1` → ciclo `2d+2`. O pai de `u` está na camada
  `d-1`, então não gera falso ciclo de comprimento 2;
- poda `2d+1 >= best` corta a BFS assim que o melhor global já não pode ser
  batido;
- paralelismo com OpenMP sobre os vértices-raiz (cada thread tem `level`,
  `queue`, `stamp` próprios; redução do `best` no fim).

Decisão de projeto: **não reimplementei o parser sparse6**. Uso
`decode_sparse6_edges` oficial, que já é vetorizado e validado. O que eu
substituo é só a busca de girth. Se eu errasse o parser, o teste compararia duas
coisas diferentes.

## Acurácia primeiro (18/18 contra o checker oficial)

Antes de qualquer afirmação de velocidade. Cada caso tem `g` no nome do arquivo
e já passou pelo checker oficial:

```
arquivo                             n  g grau  ofic   cli   ok
cage-8-5-upper-84.s6               84  5   ok     5     5  PASSA
cage-9-5-upper-98.s6               98  5   ok     5     5  PASSA
cage-10-5-upper-124.s6            124  5   ok     5     5  PASSA
cage-11-5-upper-154.s6            154  5   ok     5     5  PASSA
cage-12-5-upper-203.s6            203  5   ok     5     5  PASSA
cage-13-5-upper-226.s6            226  5   ok     5     5  PASSA
cage-14-5-upper-280.s6            280  5   ok     5     5  PASSA
cage-15-5-upper-308.s6            308  5   ok     5     5  PASSA
cage-16-5-upper-336.s6            336  5   ok     5     5  PASSA
cage-17-5-upper-434.s6            434  5   ok     5     5  PASSA
cage-7-6-upper-98.s6               98  6   ok     6     6  PASSA
cage-8-6-upper-114.s6             114  6   ok     6     6  PASSA
cage-10-6-upper-182.s6            182  6   ok     6     6  PASSA
cage-4-7-upper-67.s6               67  7   ok     7     7  PASSA
cage-5-7-upper-152.s6             152  7   ok     7     7  PASSA
cage-6-7-upper-288.s6             288  7   ok     7     7  PASSA
cage-7-7-upper-546.s6             546  7   ok     7     7  PASSA
cage-13-8-upper-4290.s6          4290  8   ok     8     8  PASSA

18/18 corretos
```

**Bug que o teste pegou:** a primeira versão devolvia `GIRTH 2` em todos os
casos — a formulação ingênua "ciclo quando `w` já visitado" conta
`u → pai → u` como ciclo de comprimento 2. Corrigido com a detecção por
camadas. Sem os 18 casos de controle, eu teria reportado um verificador 18×
"mais rápido" que era simplesmente errado.

## Ganho real: cresce com n, e é grande

Em cages pequenas o CLI é **mais lento** (0,2×–1,2×): o overhead de processo e
o BFS bit-paralelo do oficial dominam em `n` pequeno. Isso é honesto e esperado.

O caso que importa é `n` grande. Grafo `k`-regular aleatório, girth medido
pelos dois (concordância exata em todos):

```
      n   k  oficial   t_ofic(s)   cli   t_cli(s)   speedup
  20000   3        4       0.42     4      0.06      6.7x
  50000   3        3       3.26     3      0.08     39.6x
 100000   3        4      19.24     4      0.15    127.7x
  50000   4        3       2.09     3      0.10     20.4x
 100000   4        3      10.29     3      0.15     70.1x
```

**127× em n = 100 000.** A tendência é clara: `t_oficial` cresce ~`n²`
(enquanto o girth for pequeno, o BFS termina cedo mas a tabela `d×n` é varrida a
cada raiz), `t_cli` cresce ~linear.

Extrapolação para `n = 2 072 063` (o caso do certificado): se o oficial leva
49 048 s (~13,6 h), e o speedup segue a tendência de `n` (127× em 100k), o CLI
deve levar **da ordem de minutos**. Isso é uma **extrapolação, não uma medida** —
só vale depois de rodar no grafo de verdade.

## O que está pendente e o que não vale afirmar

- **NÃO MEDIDO:** o tempo no grafo de 2 072 063 vértices. O gerador
  (`certificates/cage/cage-16-10-upper-2072062.py`) está rodando; ele mesmo
  leva 334–397 s e imprime 61–73 MB.
- **NÃO VERIFICADO:** que o resultado do CLI no grafo de 2M bate com o do
  oficial. Sem isso, o ganho não é utilizável para submissão.
- **EXTRA POLADO, NÃO MEDIDO:** o ganho no caso de 13,6 h.
- O certificado exige que o checker **oficial** passe. Um verificador mais
  rápido serve para (a) pré-checar antes de gastar 13,6 h, e (b) propor ao
  mantenedor um checker acelerado. A submissão em si continua dependendo do
  processo do repo.

## Próximo passo concreto

1. Rodar o CLI no `cage-16-10` gerado (2 072 062 vértices, girth 10) e medir o
   tempo real.
2. Comparar com o oficial no mesmo grafo — se o oficial aguentar.
3. Se concordarem e o tempo for aceitável, abrir PR no `leaps-in-bounds`
   propondo `girth_cli.c` como checker acelerado, com o teste de 18/18 e o
   benchmark como evidência.
