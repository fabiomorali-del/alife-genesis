# Camada 3 — Heilbronn: o que os controles provaram

Data: 2026-12-14. Ferramenta: verificador oficial do Leaps in Bounds
(`scripts/certificates/families/heilbronn.py`) + certificados publicados como sementes.

## O que funcionou (verificado)

O pipeline inteiro roda e certifica:

| n | area publicada | minha metrica | checker oficial |
|---|---|---|---|
| 10 | 0.04653741958 | 0.04653741958 | PASSA |
| 11 | 1/27 | 1/27 | PASSA |
| 16 | 7/341 | 7/341 | PASSA |
| 20 | 0.01293819671 | 0.01293819671 | PASSA |
| 25 | 0.008261594546 | 0.008261594547 | PASSA |
| 30 | 0.006072416303 | 0.006072416303 | PASSA |

Isso significa: (a) sei ler e reproduzir a metrica exata; (b) sei formatar
certificados que o verificador aceita; (c) tenho 34 sementes lower-bound reais
por n. Nada disso existia antes.

## O que os controles refutaram (o achado importante)

**Controle 1 — a busca recupera um alvo conhecido?** Parte do recorde, destroi
com ruido, mede se volta:

    n=10: alvo 0.04653741958 -> recuperou 0.0321  (-30.9%)
    n=11: alvo 0.03703703704 -> recuperou 0.0285  (-23.1%)
    n=12: alvo 0.03259885869 -> recuperou 0.0277  (-15.0%)
    n=16: alvo 0.02052785924 -> recuperou 0.0093  (-54.9%)

**Controle 2 — a busca acha o recorde partindo do zero?** (hill climbing,
40k iters, aceita so melhora)

    n=10: aleatorio -> 73.7% do recorde | grade -> 0%
    n=16: aleatorio -> 48.6% do recorde | grade -> 0%
    n=20: aleatorio -> 37.9% do recorde | grade -> 0%

## Consequencia (falsificabilidade)

**Otimizador e o gargalo, nao os recordes.** Qualquer frase do tipo "o recorde
de n=20 e otimo porque minha busca nao melhorou" e falsa: minha busca nem
alcanca o que ja existe. Antes de usar essa busca para qualquer pergunta sobre
otimalidade, ela tem de passar em:

  1. controle 1: recuperar >=99% do alvo apos ruido;
  2. controle 2: chegar >=95% do recorde partindo do zero em n>=16;
  3. mesmo resultado em 3 seeds distintas.

Sem os 3, nenhuma conclusao sobre recordes vale.

## Otimizacao continua (Heilbronn) e intrinsecamente dificil

A funcao objetivo (min sobre ~10^3-10^4 triangulos) e nao suave: os trios
criticos mudam a cada passo, e configs boas ficam em variedades onde varios
triangulos empatam no minimo (a nota do Leaps chama isso de "tie-system
polishing", denotando que o gradiente simples nao basta). Isso explica por que
o recorde n=20 esta estavel desde 2002 (Comellas-Yebra) mesmo com busca
AI-assisted recente.

## Proximo passo honesto

Nao insistir no otimizador ingenuo. As opcoes que restam para este problema:

- buscar no formato que a literatura usa (SLP com ties explicitos), custo alto;
- usar o pipeline como **verificador de novas configs de terceiros** (util:
  qualquer proposta de melhoria pode ser checada em <1s exato);
- mudar de problema para um onde verificacao e igualmente barata mas a busca
  e discreta e guiada por SAT/CP (book-ramsey foi exaustivamente atacado por
  terceiros; cages e degree-diameter tem construcoes algebricas a testar).

## Nota de higiene

Três defeitos meus capturados nesta sessao pelos proprios testes:
1. derivada com sinal invertido (`d_areas2_dP`, erro relativo 2.0 medido);
2. formato de certificado `p/q` em vez de `\frac{p}{q}` (parser rejeita);
3. "ganho 0% e restarts identicos" = sintoma de metrica sem gradiente util,
   nao de otimalidade.
Nenhum foi publicado como descoberta.
