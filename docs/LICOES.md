## L11. "maior componente" grande não é emergência — corrigido

**Sintoma.** O relatório de referência (seed 11, 3000 passos) rotulou
`maior=22` como `BORDA DO CAOS (emergência detectada)`. Vinte e duas partículas
em 1500 é **1.5% da massa**. O próprio documento L5 diz que chamar isso de
emergência é autopromoção — e o código estava fazendo exatamente isso.

**Causa.** O critério era `largest >= 12 and cv > 1.6*P`. Só isso. Um polímero
de 22 unidades num universo com 531 ligações difusas passava no teste.

**Correção.** Além do tamanho, exige-se **integração** — uma das duas:
- `MI_corr > 5e-4` (acoplamento sensorial real), ou
- `largest/N >= 0.20` (uma macromolécula que domina a massa do sistema).

Se tem polímero grande mas nenhuma das duas, o rótulo passa a ser
`QUIMICA DIFUSA (polímeros sem compartimento)` com a nota
`MI=0.0000=sem acoplamento`.

**Verificação.** Os 5 regimes de calibração não mudaram em nenhuma casa decimal
(`gas 0.180`, `cristal 0.248`, `intermediario 0.434`, `quimica_forte 0.544`,
`membrana 0.541`). O relatório de referência passou de "BORDA DO CAOS" para
"QUIMICA DIFUSA".

**Regra:** o critério mais perigoso de um sistema de ALife é aquele que o faz
parecer vivo. Todo limiar de "emergência" precisa de um termo de integração,
não só de tamanho.
