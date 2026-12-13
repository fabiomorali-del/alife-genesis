# PESQUISA EXTERNA — o que existe e o que muda no Genesis

Varredura feita em dez/2026 (arXiv, PRR/PRL, Nat. Phys., Commun. Phys., GitHub).
Organizado por **o que muda no nosso código**, não por cronologia.

---

## 0. O achado que muda a Fase 2: isotropic particles não fazem membrana

Nosso motor atual usa interação isotrópica (radial): `A[sp_i, sp_j]` depende só das
espécies. Isso gera aglomerado, micela e gel — e **não** gera bicamada fechada.

Duas fontes independentes confirmam:

- **Cabaret (arXiv:2311.10761)**, vesículas autopoiéticas que crescem/reparam/se
  reproduzem. O único perfil de força não trivial do modelo é o do surfactante, e é
  **cuidadosamente construído como anisotrópico**: mínimo de energia quando duas
  moléculas ficam lado a lado, cauda do mesmo lado, quase paralelas com leve ângulo.
- **MesoMem (arXiv:2602.24123)**: modelo de membrana de uma partícula de espessura
  precisa de termos **aditivos de tilt e splay** (elasticidade orientacional) para
  vesiculação espontânea. Só isotrópico não basta.
- **Miller & Cacciuto (arXiv:0905.4236)**: partículas anfifílicas esféricas com região
  hidrofóbica de tamanho variável → micela, worm, **bicamada planar**, gaiola, FCC.
  A transição é controlada pela **razão entre regiões** (packing parameter).
- **Janus ativos (arXiv:2102.11765)**: 2000 partículas patchy 2D, fração 0.1, com
  **dinâmica rotacional acoplada** — é o formato mínimo que produz agregados
  morfologicamente ricos.
- **Dynamic surfactants (arXiv:2405.08936)**: até coloide isotrópico gera vesícula,
  mas porque a superfície reorganiza patches (anisotropia *emergente*). O parâmetro
  de empacotamento crítico decide micela vs bicamada.

**Implicação de engenharia:** adicionar orientação `θ_i` ao lipídio + potencial que
depende de `θ_i, θ_j` e do ângulo do par. Custo: um grau de liberdade a mais e um
kernel de torque. É o pré-requisito real para "vesícula", não um ajuste de matriz.

---

## 1. Química artificial: o que já foi feito e qual é o caminho

| Trabalho | Mecanismo | Lição para nós |
|---|---|---|
| Cabaret 2311.10761 | 4 espécies, 2 regras de transmutação, conservação de matéria, surfactante anisotrópico | Autocatalise mínima: Precursor→Intermediário (com catalisador) e Precursor+Intermediário→Catalisador+Surfactante. Membrana fina impede reação entre lados opostos. |
| Ishida 2204.09680 / PMC10808344 | *multiset chemical lattice*: difusão, reação, polimerização por célula | Fronteira, metabolismo, replicação e evolução emergem só de reação+difusão. Base para validar nosso modelo contra um benchmark publicado. |
| khem (GitHub) | átomos reais, energias de ligação reais, Boltzmann, geometria VSEPR | K2: "lipídios em água aglomeram cabeça-fora, sem nenhuma regra 'forme membrana'". Bom teste de aceitação. |
| Hash Chemistry (arXiv:2607.28219) | função hash determinística dá score a entidades de tamanho arbitrário | "Cardinality leap": espaço combinatório vasto sem hardcode de fitness. Alternativa ao nosso Φ contínuo. |
| Fellermann (DPD, protocell) | DPD + rede de reações | DPD é o pai do nosso esquema: forças conservativas + dissipativas + ruído. |

**Nosso diferencial honesto:** não temos transmutação de espécie. Temos ligação
reversível com valência. Isso é química *estrutural* (polímero), não *metabólica*.
Para haver autopoiese falta **produzir** o surfactante de dentro — reação química.

---

## 2. O outro caminho para compartimento: gotas ativas (sem membrana)

Se membrana é caro, a literatura oferece um atalho respeitável: **gotas ativas**.

- **Zwicker et al., Nat. Phys. 13, 408 (2017)** — crescimento e divisão de gotas
  ativas como modelo de protocélula. É a referência canônica.
- **arXiv:2503.09581** — Cahn–Hilliard com termos de reação: sem coarsening, as gotas
  crescem até um tamanho e **se dividem**. Surgem também estruturas tipo casca.
- **arXiv:2503.11604** — gota ativa com duas reações: bifurcação pitchfork no volume,
  e depois **excitabilidade e oscilação auto-sustentada** (forma/desfaz).
- **arXiv:2511.23425** — gotas cataliticamente ativas geram interação **não-recíproca
  mediada quimicamente** entre gotas: perseguição, clusters metaestáveis, autopropulsão
  mesmo com interação atrativa (devido a não-localidade).
- **arXiv:2505.20028** — emulsions conservadas: coarsening travado, domínios
  autopropelidos, e **ejeção repetida de gotas filhas** de uma "mãe" = divisão.

**Implicação:** nosso campo de sinal já é reação-difusão. Se a espécie que consome
nutriente também modular a própria atração (feedback), temos gota ativa — compartimento
sem membrana, emergente da mesma física. **É o caminho mais curto para "célula" aqui.**

---

## 3. Formalismo de não-reciprocidade: o que nosso `A` assimétrico já é

- **Saha, Agudo-Canalejo, Golestanian, PRX 10, 041009 (2020)** — Non-Reciprocal
  Cahn–Hilliard (NRCH). É o modelo de campo médio do que fazemos a nível de partícula.
- **You, Baskaran, Marchetti, PNAS 117, 19767 (2020)** — não-reciprocidade como rota
  genérica para estados viajantes. A transição é quebra de simetria **PT**.
- **arXiv:2503.07579** — diagrama de estados completo do NRCH, com efeito da simetria.
  Estados: separação estática, ondas viajantes, chasing.
- **arXiv:2408.06242 (PRL 134, 148301)** — muitas espécies com acoplamento não-recíproco
  aleatório **estabilizam** a mistura e geram condensados caóticos. Relevante: temos 6
  espécies; o resultado sugere que não devemos esperar separação limpa.
- **arXiv:2005.07684** — não-reciprocidade em difusão pura (conservativa) → padrões
  viajantes. Quebra de PT.
- **PRR 7, 013055 (2025)** — "scattered waves fuel emergent activity": partículas
  individualmente passivas ficam **coletivamente ativas** por forças não-recíprocas.
  Especula papel na origem da vida antes da atividade biológica.
- **arXiv:2505.02672** — metamorfose de padrões coletivos conforme o grau de
  não-reciprocidade; diferentes topologias e transporte.
- **2025 motile active matter roadmap (J. Phys. Condens. Matter)** — referência de
  estado da arte; NRCH como modelo padrão de ordem espaço-temporal.

**Implicação:** nosso `A_asym` mede exatamente o parâmetro de controle desses
diagramas. Deveríamos plotar o estado do universo em função de `A_asym` — é a figura
que a literatura espera.

---

## 4. Métricas: o nosso Φ é fraco comparado ao que existe

Nosso fitness é um ad hoc ponderado. A literatura oferece métricas com validação:

- **MODES toolbox** (Dolson, Vostinar, Wiser, Ofria, *Artificial Life* 25(1):50–73):
  quatro potenciais — *change*, *novelty*, *complexity*, *ecological*. Baseadas em
  evolutionary activity statistics, com implementação C++ de referência. Classifica
  sistemas em classes de abertura (classes 1–4).
- **Assembly Theory** (Sharma et al., *Nature* 622, 321–328, 2023): *assembly index*
  = número mínimo de passos recursivos para construir o objeto; combinado com
  *copy number* dá **Assembly**. Mede seleção. Versão 2025 em npj Complexity discute
  relação com complexidade computacional. **Aplicável diretamente ao nosso grafo
  molecular**: o índice de montagem do maior polímero é uma métrica de "quão
  improvável é essa estrutura por acaso".
- **Evolutionary activity** (Bedau & Packard) e **Flow-Lenia** (Plantec et al.,
  *Artificial Life* 2025, arXiv:2506.08569) usam essa estrutura para detectar
  dinâmica evolutiva emergente.
- **AI scientist curioso** (arXiv:2505.15998): descoberta automatizada de dinâmica
  de ecossistema em Flow-Lenia usando curiosidade como sinal — **é exatamente o papel
  do "Arquiteto"**, e já foi feito com rigor.

**Implicação:** trocar Φ por uma combinação de (*assembly index* do maior componente,
copy number, change potential) dá comparabilidade com a literatura. Nosso Φ atual não
é publicável; MODES + Assembly são.

---

## 5. Performance: onde estamos e o que trocar

Medido aqui: ~223 passos/s com N=1500 (CPU, scipy cKDTree + numba).

- **41yannik/Particle-Life (GitHub)**: spatial hashing próprio + Numba → 127× sobre
  O(n²). 1000 partículas de 22.7 ms → 0.18 ms por passo. Ou seja: **hash próprio
  bate cKDTree** para este caso.
- **leochilds/particle-life (GitHub)**: engine vetorizada + `discovery.py` que faz
  *busca de universos interessantes* por score. Tem versão JS rodando 2k partículas
  a 60 fps. O "universe discovery" é o nosso Arquiteto em versão leve.
- **Taichi vs Numba** (docs Taichi; benchmark HF de N-body N=5000): Numba 1.54 s,
  Taichi 1.62 s em CPU — empatados. Mas Taichi em GPU "passa de 300 fps onde Numba
  faz 30 fps". Com RTX 3050 disponível, Taichi é o caminho para N≥20k.
- **Warp** (NVIDIA) aparece nas comparações como alternativa madura a Taichi.

**Decisão para nós:** com N=1500 e ligações + campo, o gargalo é o campo 64×64
(kernel com sub-passos, Python-side `nsub` cálculo) e o par de colisão. Medir antes
de trocar. Taichi só compensa se formos para N≥10k.

---

## 6. Benchmarks contra os quais podemos nos medir

1. **Cabaret 2311.10761** (código: github.com/ThomasCabaret/SimulationSkeleton,
   branch `arxiv`): vesícula autopoiética. Alvo: fechar membrana e reproduzir.
2. **khem (GitHub)**: K1 estabilidade, K2 auto-montagem de lipídios cabeça-fora,
   K3 replicação de RNA por geometria de pareamento. Alvos declarados e testáveis.
3. **Ishida (GitHub Takeshi-Ishida)**: fronteira + metabolismo + replicação em
   lattice. Comparável se migrarmos para grade.
4. **Flow-Lenia** (arXiv:2506.08569): conservação de massa + localização de parâmetros.
   Não é particle-based, mas as métricas de atividade evolutiva são reaproveitáveis.

---

## 7. Prioridades que a pesquisa impõe

1. **Orientação no lipídio** (θ, torque, potencial dependente de ângulo). Sem isso
   não há membrana, e toda a narrativa de vesícula é falsa. → Fase 2, bloqueante.
2. **Transmutação química** (A+B→C com conservação). Sem isso não há autopoiese,
   só estrutura. → Fase 2b.
3. **Gotas ativas via feedback campo↔atração**: caminho alternativo mais curto para
   compartimento, usando a infraestrutura que já existe.
4. **Métricas de verdade** (assembly index, MODES) no lugar do Φ ad hoc.
5. **Curiosidade como sinal do Arquiteto** (arXiv:2505.15998) em vez de só Φ.
6. **Só depois**: Taichi/GPU para escala.

---

## 8. Repositórios e links

- arXiv:2311.10761 — Cabaret, vesículas autopoiéticas (código disponível)
- arXiv:2602.24123 — MesoMem, membrana com tilt/splay (LAMMPS)
- arXiv:0905.4236 — Miller & Cacciuto, partículas anfifílicas
- arXiv:2102.11765 — Janus ativos, self-assembly
- arXiv:2405.08936 — dynamic surfactants, vesícula de coloide isotrópico
- arXiv:2503.09581 — Cahn–Hilliard com reação, crescimento e divisão
- arXiv:2503.11604 — excitabilidade e oscilação de gotas ativas
- arXiv:2511.23425 — interações não-recíprocas entre gotas ativas
- arXiv:2505.20028 — emulsions conservadas, ejeção de gotas filhas
- arXiv:2407.09859 — Zwicker, lecture notes de gotas ativas (melhor entrada)
- arXiv:2503.07579 — diagrama de estados do NRCH
- arXiv:2408.06242 — multi-espécie não-recíproco, condensados caóticos
- arXiv:2005.07684 — não-reciprocidade → estados viajantes (PT)
- PRR 7, 013055 (2025) — scattered waves fuel emergent activity
- arXiv:2506.08569 — Flow-Lenia
- arXiv:2505.15998 — AI scientist curioso em Flow-Lenia
- MODES toolbox — Dolson et al., Artificial Life 25(1)
- Assembly Theory — Nature 622, 321 (2023); npj Complexity 2, 27 (2025)
- arXiv:2607.28219 — Hash Chemistry
- arXiv:2204.09680 — Ishida, multiset chemical lattice
- GitHub 41yannik/Particle-Life — spatial hashing + Numba
- GitHub leochilds/particle-life — discovery de universos
- GitHub ThomasCabaret/SimulationSkeleton — vesícula
- GitHub funkybooboo/khem — química artificial com energia real
