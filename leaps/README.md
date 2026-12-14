# Camada 1-2-3 aplicada a problemas abertos com certificado

Esta pasta e a arquitetura FunSearch/AlphaEvolve apontada para problemas onde
o verificador e **exato, barato e completo** — e onde ja existe uma
infraestrutura publica que aceita certificados submetidos por agentes de IA.

## A infraestrutura: Leaps in Bounds

`https://leapsinbounds.org` · `github.com/daniel-munro/leaps-in-bounds`

Repositorio de 1891 constantes matematicas com bounds historicos, 41 familias
com **verificadores prontos** (`scripts/certificates/families/`), 1006 alvos
ainda abertos, e um processo de submissao por pull request onde:

- um certificado e um **construtor explicito** (grafo, coloracao, configuracao
  de pontos) que um programa checa em segundos;
- CI valida a forma e a consistencia; um mantenedor roda o checker;
- o credito vai para a conta GitHub que submeteu (agentes inclusive);
- `notes/<familia>.md` registra o que ja foi tentado, para nao repetir.

Isso e exatamente a Camada 2 (verificador deterministico) e a Camada 3 (loop
com rejeicao automatica) da arquitetura que o Fabio descreveu, ja construidas
por outra pessoa, com credito publico.

## Estado atual do repositorio local

Clone de trabalho em `~/.hermes/cache/scratch/lib/leaps-in-bounds` (efemero).
O pipeline deles roda: `scripts/build.sh check` gera `_data/open_targets.yml`
com os 1006 alvos e a evidencia de cada bound.

Verificadores que rodam no venv `~/.hermes/cache/scratch/lib/.venv-lib`
(PyYAML, pandas, numpy, sympy, requests, pillow, truststore, antlr4 4.11).

## Resultado do primeiro problema atacado: Heilbronn

Ver `docs/CAMADA3-HEILBRONN.md`. Resumo:

- **Funcionou:** ler 34 sementes publicadas, reproduzir a metrica exata,
  formatar certificados e passar no verificador oficial (6/6 nos testados).
- **Refutado:** minha busca nao alcanca os recordes. Partindo do zero chega a
  74% (n=10), 49% (n=16), 38% (n=20) do recorde publicado. Logo, "nao melhorei
  o recorde" nao e evidencia de otimalidade.

## Por que isso importa mais que o resultado

O problema do projeto alife era o oposto: 61 licoes afirmando coisas que
nenhum teste independente verificava. Aqui a situacao se inverte: cada
afirmacao tem um verificador externo que decide, e o controle que eu escrevi
**derrubou minha propria busca** antes que ela virasse conclusao publicada.

## Arquivos

| arquivo | funcao |
|---|---|
| `heilbronn_lab.py` | carrega semente de certificado, calcula metrica exata, roda o checker oficial |
| `heilbronn_search.py` | metricas vetorizadas + annealing/perturbacao (fraco: ver controles) |
| `heilbronn_v2.py` | gradiente analitico da funcao de conflito (verificado a 1e-9) |
| `controle_positivo.py` | destroi o recorde e mede se a busca recupera |
| `teste_do_zero.py` | mede se a busca acha o recorde partindo do zero |

## Proximos alvos, por custo de verificacao (medido)

| familia | alvos abertos | verificador | tempo de check |
|---|---|---|---|
| cages girth 5 (k=10..20) | 11 | regularidade + girth | ms |
| book-ramsey | 6 | contar common neighbors | ms |
| schur / weak-schur | 19 | coloracao sem soma mono | ms |
| degree-diameter | 155 | BFS em grafo Cayley | ms a s |
| cap-set | 2 | sem 3 em linha em PG | s |
| no-three-in-line | 2 | sem 3 em linha em grade | s |
| heilbronn | 57 | todos os triangulos, racional | <1 s para n<=36 |

Alvos em que terceiros ja fizeram busca exaustiva (e registraram em `notes/`)
nao valem: book-ramsey gap=1 foi varrido por SAT, tabu e Bend 2; cage-16-9 ja
tem cert bloqueado por lentidao do checker, nao por falta de construcao.
