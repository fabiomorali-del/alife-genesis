# Camada 2 — verificadores determinísticos

## O diagnóstico

Antes de hoje: **61 lições em `docs/LICOES.md`, zero testes.**

Toda "verificação" era comparação entre dois números de simulação. Isso detecta
erro de *calibração de expectativa*, não erro de *implementação*. Os dois erros
mais graves da sessão passaram por esse filtro:

| erro | por que passou |
|---|---|
| L59: equilíbrio errado por fator 200 | nada podia detectar — a fórmula errada era comparada com o resultado que ela mesma previa |
| L61: `coef = D*dts` sem `/dx²` | o solver **conservava massa exatamente** (razão 1.000000000000000) |

O segundo é o caso de estudo: com `D_eff ≈ 3.8e-05` não há fluxo, e sem fluxo
não há nada a violar. O invariante era verdadeiro **e vazio**. Um teste que o
bug também passa não verifica nada.

## O que existe agora

`verificadores.py` — 17 verificadores, todos contra fórmula fechada, todos
baratos (segundos), todos determinísticos. **17/17 passam.**

| operador | certificado | tolerância | controle negativo |
|---|---|---|---|
| `_diffuse` | `exp(-(D k² + decay)t)` por modo | 5% | versão bugada dá erro 298% |
| `_diffuse` | `r_CFL ≤ 0.2` | exato | — |
| `_integrate` | `<v²> = 2T` (equipartição 2D) | 10% | independe de γ |
| `_bond_dynamics` | sem banho não cria energia | 10× | — |
| `_field_emit_bonds` | massa `= n·emit·dt` | 1e-9 | `n=0` não deposita |
| `_field_gradient` | `d/dx sin(kx) = k cos(kx)` | 5% | campo uniforme → 0 |
| `_wall_density` | cobertura `≈ comprimento/célula` | 10% | ligação inativa não marca |

## Medições (execução real)

```
diffuse: r_CFL = 0.199111                                  (limite 0.2)
diffuse k=(1,1):  exato 2.511400e-01  medido 2.509678e-01  err  0.07%
diffuse k=(2,3):  exato 1.257343e-04  medido 1.225071e-04  err  2.57%
diffuse decay k=0: razao 0.990049840  exato 0.990049834    err  0.000%
diffuse CONTROLE NEGATIVO: versão bugada dá err=298.1%     (>100%, detecta)
integrate: <v²> = 0.10038  exato 0.10000                   err  0.38%
integrate gamma=0.2: 0.10043 (err 0.43%)  gamma=1.5: 0.10303 (err 3.03%)
emit_bonds: 8.000000000000e-02 vs 8.000000000000e-02       err  0.00e+00
gradient: erro_rel_max = 0.0036                            (< 0.05)
wall: marcadas 26 vs 25.6                                  err  1.6%
```

## Um erro que o verificador pegou (no próprio teste)

A primeira versão do teste do gradiente acusou 7.37% de erro. Investigando:

```
k·0.5·dx = 0.073631     erro medido = 0.0737
```

O `_field_gradient` indexa o campo por **nó de grade** em `ix·dx`. Meu teste
construía o campo analítico em **centro de célula** em `(xx+0.5)·dx`. A
defasagem de meio passo de grade produz exatamente `k·0.5·dx`. **O código
estava certo; o teste estava errado.**

Isso é a assinatura de um verificador com poder de detecção: ele acusou antes
de decidir quem estava errado. Um teste que só confirma o que se espera não
serve.

## Regra permanente

**Todo operador de transporte precisa de um teste de modo próprio contra a
solução exata antes de ser usado em qualquer experimento.**

Não basta conservar massa. Não basta o número parecer razoável. O certificado
tem de ser construído e checado contra fórmula fechada, com controle negativo
que prove que ele falha quando o bug volta.

## Como usar

```bash
.venv/bin/python verificadores.py       # roda tudo, exit 1 se falhar
.venv/bin/python verificadores.py -v    # mostra cada caso
```

A saída é o portão da camada 3: qualquer programa gerado pela busca evolutiva
só entra na população se passar aqui primeiro.
