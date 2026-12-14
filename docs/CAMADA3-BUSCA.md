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
