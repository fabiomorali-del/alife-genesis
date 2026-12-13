# PRIOR ART — o que já existia e o que é nosso

Regra do projeto: **a cada descoberta, buscar na web antes de reivindicar
novidade.** Este arquivo registra o resultado dessas buscas, com o que é
conhecido e o que (se algo) é específico deste programa.

Data da rodada: 2026-12-13.

---

## 1. N = 360/(180−β) — seleção geométrica do anel por curvatura espontânea

**STATUS: CONHECIDO há décadas. Não é nosso.**

Um filamento com curvatura espontânea κ₀ e comprimento de contorno L fecha em
anel quando `L·κ₀ = 2π`. Com ângulo de repouso β entre ligações sucessivas e
passo a, isso dá exatamente `N = 2π / (π − β) = 360/(180−β)`.

Referências encontradas:
- "Crunching Biofilament Rings" (arXiv:1408.6787) — anéis de biofilamento com
  curvatura intrínseca; a condição de fechamento `θ(L) = 2π + θ(0)` é o mesmo
  enunciado.
- "Coupling between Phase Separation and Geometry on a Closed Elastic Curve"
  (arXiv:2602.22977) — restrição geométrica de fechamento em curva elástica
  fechada; polígonos regulares, `N ≥ 6`.
- "Spontaneous Curvature Sculpts Filament–Vesicle Morphogenesis" — curvatura
  espontânea seleciona morfologia de laço de filamento.

**Consequência para nós:** a predição da L39 falhou (correlação −0.230) **não
porque a lei está errada, mas porque nosso sistema não está no regime dela.**
A lei exige uma cadeia isolada que possa fechar livremente. Nossos "anéis" são
laços acidentais numa rede densa e ramificada. A lei é de polímero único, não
de gel.

---

## 2. G(0;L) = 896.32 (l_p/L)⁵ exp(−14.054 l_p/L + 0.246 L/l_p) — fechamento de anel

**STATUS: CONHECIDO. Fórmula clássica. Não é nossa.**

- Yamakawa & Stockmayer (1973); Shimada & Yamakawa (1984) — probabilidade de
  fechamento de anel para cadeia worm-like.
- "Ring closure in actin polymers" (arXiv:1701.03520) — reanálise moderna;
  confirma **máximo em L ≈ 3·l_p**.
- "The dynamics of loop formation in a semiflexible polymer" (arXiv:0912.4779)
  — cita a forma `G(0;L)=896.32(l_p/L)⁵exp(−14.054 l_p/L+0.246 L/l_p)`.
- Wilhelm & Frey (cond-mat/9609150) — l_p = 2κ/k_BT em d=2 (a conversão que
  usamos).

**Por que isso importa mais que tudo o que medimos:** a probabilidade de fechar
anel é **não-monotônica** em L/l_p, com máximo em ~3. Isso significa que existe
um comprimento ÓTIMO de cadeia para formar anel — nem curto, nem longo.

Nosso sistema, medido: cadeia máxima 108 nós, l_p estimado ~12 ligações →
**L/l_p ≈ 9**, ou seja **3× além do ótimo**. Estamos no flanco onde o fechamento
é exponencialmente suprimido. Isso explica 17 lições de fracasso sem invocar
"teto físico".

**Não é teto. É um ótimo que nunca procuramos.**

---

## 3. Separação por dualidade planar (muralha vs espaço livre)

**STATUS: CONHECIDO como matemática. A métrica específica é nossa.**

- Dualidade planar e o par árvore-geradora / dual: Wikipedia "Dual graph";
  o exemplo do labirinto (paredes e espaço livre formando duas árvores
  entrelaçadas) é exatamente a estrutura que `geometria_separacao.py` mede.
- "Duality and Outermost Boundaries in Generalized Percolation Lattices"
  (arXiv:2108.07653) — ciclos de células vazias cercando componentes ocupados.
- "Dual communities in spatial networks" (Nature Comms 2022) — comunidades
  definidas no grafo dual.

**O que é nosso:** a escolha de medir compartimento como
`σ = 1 − |maior componente livre| / |espaço livre|`, com nulo de muralha
aleatória do mesmo tamanho. Não encontramos essa métrica específica na
literatura de artificial life. Buscas por "compartmentalization metric free
space connected components artificial life" trouxeram modelos que *produzem*
compartimentalização (Wang & Doursat 2014, autopoiese; polar oscillators
arXiv:2307.03993) mas não uma métrica dual com controle nulo.

Nota importante: Wang & Doursat (ALife 14) medem topologia de membrana por
**distribuição de buracos na cadeia de monômeros** — que é exatamente a métrica
primal que nós usávamos e que falhou. O approach dual é uma correção real.

---

## 4. O erro primal/dual que cometemos por 17 lições

**STATUS: nosso erro. Não é novidade científica, é novidade para nós.**

Contávamos ciclos de LIGAÇÃO (b1 do grafo de ligações) e perguntávamos se
"cercavam área". Pela dualidade planar esse é o objeto errado: um ciclo de
material não separa o plano; um ciclo de MURALHA separa. Uma fresta de 1 célula
anula a separação e nenhuma métrica de área do polígono percebe.

Isso é elementar em topologia (Jordan) e é o motivo pelo qual as L24–L34
falharam. Está registrado como erro de método, não como descoberta.

---

## 5. O que sobrou como possivelmente novo

Nada disso é reivindicado como descoberta até ser medido e comparado:

| Item | Situação |
|---|---|
| Métrica σ dual com nulo de muralha aleatória | possivelmente nova na forma; precisa medir |
| Checklist de 5 itens (mecanismo→nulo→variância→controle→**grid**) | nosso, metodológico |
| Dependência de grid de `k_bar` (1 célula) | nosso achado, um defeito |
| Dose-resposta de afinidade em W fixo (t=−9.12) | nosso, mas magnitude inválida (L35) |

**Não escrever "descobrimos" antes de o número sobreviver ao checklist.**

---

## Lição de método registrada

A busca de prior art **corrigiu o programa** duas vezes nesta rodada:

1. Mostrou que a lei de curvatura espontânea existe e é exata — então a falha
   da L39 é de regime, não de física.
2. Mostrou a fórmula de Yamakawa–Stockmayer com máximo em L/l_p ≈ 3 — o que
   transforma "teto misterioso" em "ótimo nunca procurado".

Sem a busca eu teria registrado "a lei de curvatura falhou". Com a busca, o
registro correto é "estamos 3× fora do regime onde a lei vale".
