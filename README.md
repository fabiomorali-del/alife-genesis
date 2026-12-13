# Projeto Gênese

Universo 2D contínuo de **vida artificial aberta**: matéria ativa não-recíproca
+ química de ligações reversíveis + campo de sinalização reação-difusão, com
telemetria matemática de emergência.

**Nenhuma regra de vida está programada.** Não existe `if celula.fome`.
Toda estrutura emerge de forças, ligações e dissipação.

## Estado atual: Fase 1 concluída

| | |
|---|---|
| Partículas | 1500, 6 espécies, toro 2D |
| Performance | 241 passos/s headless · 58 passos/s com HUD ao vivo |
| Ligações químicas | sim (valência, barreira de ativação, mola harmônica) |
| Polímeros | sim, até 38 unidades |
| Micelas de lipídio | sim |
| Membrana fechada | **não** (isotropia não fecha bicamada — ver L9) |
| Acoplamento sinal→movimento | **não** (MI corrigida = 0.0000) |
| Autopoiese / replicação | **não** |

O diagnóstico do sistema classifica honestamente o universo como
`QUIMICA DIFUSA (polímeros sem compartimento)` — não como vida.

## Rodar

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install numpy numba scipy pygame

# HUD ao vivo em http://127.0.0.1:8777
python3 genesis_hud.py --port 8777 --seed 3

# universo headless com relatório JSON
python3 genesis_v1.py --headless --steps 5000 --seed 7 --out relatorios/r.json

# calibração contra 5 regimes de controle
python3 probe_calibra.py
```

## Documentação

| arquivo | conteúdo |
|---|---|
| `docs/DOSSIE.md` | especificação formal, fórmulas, tabela de calibração, Fase 2 |
| `docs/LICOES.md` | 10 lições medidas — inclui as métricas que estavam erradas e por quê |
| `docs/PESQUISA-EXTERNA.md` | literatura (arXiv/PRL/Nat. Phys.) mapeada para decisões de engenharia |

## Arquivos

| arquivo | papel |
|---|---|
| `genesis_v1.py` | motor: física, química, campo, telemetria, CLI |
| `genesis_hud.py` | servidor HTTP + HUD científico (para portal/navegador) |
| `genesis_render.py` | renderer pygame headless → MP4 |
| `probe_calibra.py` | calibração: 5 universos de comportamento conhecido |
| `probe_membrana.py` | teste de aceitação: isotropia consegue fechar membrana? |

## Métricas (todas com controle nulo)

- `H_norm` — entropia espacial normalizada pelo gás ideal. 1.0 = gás.
- `LZ` — LZ76 da ocupação, normalizado por controle de **mesma densidade**.
- `cv` — agrupamento `std/mean`; Poisson = 0.62.
- `MI` — informação mútua sinal↔velocidade **menos o viés** (5 shuffles).
- `NE` — potência não-recíproca / dissipação (módulo, não soma assinada).

## Próximo passo

Fase 2 está bloqueada por dois mecanismos ausentes por construção:
**anisotropia orientacional do lipídio** e **transmutação de espécies**.
Ambos especificados em `docs/PESQUISA-EXTERNA.md` §0 e §1.
