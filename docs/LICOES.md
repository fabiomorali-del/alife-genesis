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
