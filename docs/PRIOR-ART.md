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

---

## 6. Espectro de dilatação (L42) — escrutínio honesto

### O que JÁ EXISTE, e é próximo

**Dilatação/erosão + funcionais de Minkowski.** Medir volume, área,
curvatura integral e característica de Euler-Poincaré sob erosões/dilatações
sucessivas de uma estrutura binária é técnica estabelecida em física
estatística e meios porosos: Mecke (introdução), hoje família padrão de
descritores de meios porosos, solos, etc.

**Persistência morfológica.** "A multi-parameter persistence framework for
mathematical morphology" (Sci. Rep. s41598-022-09464-7) — operações
morfológicas formam uma filtração multiparâmetro e persistent homology extrai
topologia e geometria. "MMPersistence" (arXiv:2602.15502) — filtração por
dilatação/fechamento mede robustez de redes (mitocôndrias).

**Robustez de poro por persistência.** Herring et al. (Water Resources
Research 2019) — persistência de nascimento/morte de features β0/β1 relaciona
microestrutura e retenção capilar em arenitos.

Ou seja: **dilatar e medir robustez não é novo. É padrão em análise de imagem
porosa.**

### O que a busca NÃO encontrou

1. Usar **area isolada** (não classe topológica) como o funcional
   transportado pela filtração, para **distinguir membrana de espuma**.
   A literatura mede poros, fibras, canais em imagens reais; não classifica
   "isto é membrana" contra controle nulo em dinâmica simulada.

2. A formulação explícita da diferença:
   ```
   homologia H1 vê "havia um laço"        -> verdade, irrelevante
   Sigma(r)   vê "havia área isolada"     -> falso, não havia
   ```
   Esse enunciado — de que a classe topológica e a medida isolada respondem
   de forma diferente ao mesmo furo — não apareceu escrito nas buscas.

3. A classificação ternária MEMBRANA / ESPUMA / ABERTO por (R, τ) com
   validação em formas de resposta conhecida e controle pareado de mecanismo.

### Veredito de novidade, sem inflar

```
Componente                              Status
dilatação + Minkowski sob filtro        CONHECIDO (Mecke)
persistência morfológica                CONHECIDO (s41598-022-09464-7)
robustez de poro por persistência       CONHECIDO (Herring 2019)
área isolada como funcional             NÃO ENCONTRADO — possivelmente novo
distinção laço vs área isolada          NÃO ENCONTRADO — formulação nossa
classificação membrana/espuma/aberto    NÃO ENCONTRADO — nosso
```

**Não é "matemática nova" no sentido de um ramo novo.** É uma **escolha
diferente de funcional** dentro de uma moldura existente, com uma consequência
conceitual específica (a distinção laço/área) e uma aplicação que a literatura
não faz (classificar compartimento emergente em vida artificial contra
controle nulo de mecanismo).

Dizer mais que isso seria inflar. Dizer menos seria esconder que a distinção
laço/área é real e que ela resolveu o que 17 lições não resolveram.

### O que ainda falta para virar resultado

O controle pareado (mesma densidade, `k_bend` on/off, n=8) está rodando.
Sem ele, `σ=0.0014` vs `0.7611` é uma diferença entre duas execuções, não um
efeito medido. **Nada aqui entra como resultado antes desse t.**

---

## §7. Anel auto-gerado e bistabilidade de compartimento (L49, L53-L55)

Escrutinio das duas afirmacoes que sobreviveram ate' a L54 e da que a L55
derrubou.

### O anel de lipidio em volta do maximo do campo

**CONHECIDO, e antigo.** Nao e' nosso.

| achado | referencia | o que e' |
|---|---|---|
| **Adler rings** | Adler, J. (1966), *Science* 153:708 -- e a literatura de quimiotaxia bacteriana que o segue | Bacteria formam um anel discreto ao redor de uma fonte de alimento que elas mesmas depletam. Fora do anel ha' comida; dentro esta' esgotada. E' exatamente a geometria que medimos. |
| **self-generated gradients** | *Trends in Cell Biology* 2022, S0962-8924(22)00058-7 | Revisao: celulas criam o proprio gradiente degradando o atrativo, ou secretando repelente, ou por "relay". Anel/borda e' a assinatura. |
| **volcano effect** | Egbert, Barandiaran & Di Paolo, *Behavioral Metabolution*, Artificial Life 18(1), MIT 2012 | Bacterias se acumulam num anel em volta do maximo de recurso. |
| saturacao de receptor chi(c)=K/(K+c)^2 | arXiv:2603.29807, 2409.20090, 2507.19341, 0709.4171 | Forma padrao da desensitizacao em Keller-Segel. A nossa `_chemotaxis_adapt` e' essa mesma saturacao. |

**O que NAO encontramos:** anel de **lipidio ligado** (polimero com quimica de
ligacao) em vez de anel de **agentes**. A diferenca fisica e' real -- lipidio
ligado nao pode nadar, entao o anel so' se forma nos que estao livres, e a
parte ligada tem de fechar em volta. Mas a geometria do anel nao e' nova, e
nao reivindicamos.

### Bistabilidade de compartimento (L54)

**CONHECIDO, e a literatura e' mais pessimista que nossos dados.**

| achado | referencia | o que muda para nos |
|---|---|---|
| bistabilidade exige volume pequeno e difusao rapida | *Bistability: Requirements on Cell-Volume, Protein Diffusion, and Thermodynamics*, PMC4398428 | Bistabilidade e' **fragil**. Para volumes grandes o sistema perde a comutacao e vira transicao de primeira ordem. Nossos 50/50 sao consistentes com "fragil", nao com "robusto". |
| dois compartimentos -> multiplos estados estaveis | *Biophysical Journal* S0006-3495(11)00607-2 | 16% dos sistemas de sinalizacao com trafego sao bistaveis; estado e' previsto por balanco de fluxo entre compartimentos. |
| taxa de troca controla estados estaveis | *Biophysical Journal* S0006-3495(24)00099-7 | Com k_EX=0 os compartimentos evoluem independentes; aumentando k_EX so' dois estados persistem. |

**Nao encontramos:** uma **lei espacial** ligando topologia (numero de regioes
fechadas) a fracao de sinal preso. Mas veja a L55 -- a nossa tambem nao existe,
porque `Nint` mede fragmentacao.

### A afirmacao que a L55 mata

`f_in = -0.004 + 0.00237*Nint` com r2=0.49 parecia uma lei. O fatorial 3x3
mostrou que `Nint` responde a `n_emit` 7.4x mais que a `g_ref` (fisica do
receptor), e que `sigma0` **cai** enquanto `Nint` sobe. Logo `Nint` conta
particionamento, nao confinamento -- e a "lei" e' a injecao de emissores
disfarcada de topologia.

**Nao publicamos isso como lei de escala.** Publicar seria vender uma
correlacao de proxy como mecanismo.

### Resumo do que e' nosso neste bloco

```
afirmacao                                    status
-------------------------------------------  ---------------------------
anel de lipidio em volta do maximo            CONHECIDO (Adler 1966,
                                              volcano effect 2012)
anel de LIPIDIO LIGADO (nao de agentes)       nao encontrado -- mas e'
                                              variacao de material
saturacao de receptor como adaptacao          CONHECIDO (Keller-Segel)
bistabilidade de compartimento                 CONHECIDO (e fragil)
f_in ~ Nint como lei de escala                 REFUTADO pela L55
espectro de dilatacao + R como classif.        nosso (L42/L44), ferramenta
membrana robusta sem campo (t=+13.4)           nosso (L43), resultado solido
```

O unico resultado deste bloco que sustentaria publicacao e' o **L43** -- e ele
nao envolve campo nenhum. O resto e' ou conhecido, ou refutado, ou ferramenta.

---

## §8. O bug do clipping na difusao (L59/L60) -- e' conhecido, e tem nome

O erro que a L59 cometeu e a L60 corrigiu nao e' original em nenhum sentido.
E' um classico de metodos numericos, documentado desde os anos 1990.

### O que era o bug

`_diffuse` fazia `val if val > 0.0 else 0.0` na escrita. Perto de fontes
pontuais o gradiente fica ingreme (`G_max=33.5` com `G_med=4.0`) e o
Laplaciano negativo e' cortado em zero -- **descartando massa**. O campo
entao nao tinha equilibrio previsivel: `G_total` chegava a 90x o valor
teorico que eu mesmo havia calculado errado.

### A literatura

| achado | referencia | o que diz |
|---|---|---|
| **clipping destroi invariantes lineares** | Sandu, A. (2001), *Positive Numerical Integration Methods for Chemical Kinetic Systems*, J. Comput. Phys. 175:589 | "Clipping destroys the preservation of linear invariants. Moreover, all clipping errors act in the same direction, namely, increase mass (artificially); therefore they accumulate over time and may lead to significant global errors over longer simulation intervals." |
| clipping nao e' correcao valida para sistemas difusivo-reativos | *A numerical framework for diffusion-controlled bimolecular-reactive systems to enforce maximum principles and the non-negative constraint*, arXiv:1210.5290 | "the clipping procedure (which is considered as a variational crime) is not a viable fix" |
| limitadores de fluxo tambem clipam picos | *Algebraic Flux Correction I. Scalar Conservation Laws* (Kuzmin) | "existing peaks lose a little bit of amplitude during each time step" -- e com termos de fonte a definicao de maximo local muda |
| perda de massa aparente muda expoentes de escala | *Scalar dissipation rates in non-conservative transport systems*, PMC4065795 | "mass loss appears to be the cause for scaling other than t^-3/2" |
| conservacao exige forma de fluxo por face | qualquer texto de volumer finitos | o fluxo tem de ser calculado uma vez por face, com a mesma condutividade dos dois lados, e aplicado com sinais opostos |

### O que a L60 fez (e nao e' novo)

Trocou o Laplaciano com coeficiente do centro por **fluxo por face** com
condutividade media das duas celulas, removeu o clipping, e tornou o `decay`
implicito local (`G/(1+decay*dts)`), que nao interfere na conservacao do fluxo.

Teste de aceitacao: campo uniforme, 200 passos.
```
  sem wall, sem decay        razao 1.00000000
  sem wall, decay=0.02       razao 0.98019892  (= exp(-0.02*200*0.005), exato)
  wall k_bar=1 (era o bug)   razao 1.00000000
```

Isso e' implementacao correta de algo padrao. **Nao reivindicamos nada.**

### E o meu segundo erro, que nao e' da literatura

Eu calculei o equilibrio como `fonte*DT/decay` quando a formula correta e'
`fonte_por_passo/decay`. Errei por um fator de 1/DT = 200. Comparei o numero
medido (29054) com o meu numero errado (324), vi "90x", e escrevi a L59
inteira afirmando que o campo nao tinha equilibrio.

O valor real era 64000, e o campo estava em 0.39 dele -- caminhando certo para
a saturacao. Medido depois: 0.177 -> 0.391 -> 0.630 -> 0.864 -> 0.950.

**A licao nao e' sobre difusao. E' sobre conferir a formula antes de chamar um
sistema de instavel.**

### Resumo

```
afirmacao                                    status
-------------------------------------------  ----------------------------
clipping descarta massa e acumula erro        CONHECIDO (Sandu 2001)
forma de fluxo por face conserva massa        CONHECIDO (texto padrao)
bug no nosso _diffuse                         instancia do classico
formula de equilibrio errada (fator 200)      erro meu, nao de literatura
solver corrigido                              implementacao correta
```
