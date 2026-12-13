#!/usr/bin/env python3
"""HEURISTICA NOVA: Indice de Autopoiese Temporal (IAT).

INVENCAO, nao literatura
------------------------
Todas as metricas que temos medem ESTADO: quantas ligacoes existem agora,
qual o maior componente agora, qual a entropia agora. Nenhuma mede o que
define um sistema vivo: **persistir como processo apesar do turnover**.

Um cristal tem estrutura e nao e' vivo. Uma chama tem turnover e nao e' vivo.
Vida e' a combinacao: estrutura que se reconstroi enquanto seus constituintes
mudam.

Definicao proposta
------------------
Seja M(t) o conjunto de ligacoes ativas no passo t. Defina:

  persistencia   P = |M(t) ∩ M(t-Δ)| / |M(t)|        (fracao que sobrevive)
  renovacao      R = |M(t) - M(t-Delta)| / |M(t)|    (fracao que e' nova)
  identidade     I = |M(t) ∩ M(t-Δ)| / |M(t-Δ)|      (o passado continua?)

Note P + R = 1 por construcao, entao P sozinho nao distingue:
  - cristal:  P ≈ 1 (nada muda)      -> morto por congelamento
  - gas:      P ≈ 0 (nada persiste)  -> morto por dissolucao
  - vivo:     0 < P < 1 E a estrutura AGREGADA se mantem

O que falta e' a parte crucial: medir se a estrutura AGREGADA (componentes
grandes, nao ligações individuais) persiste enquanto as ligacoes individuais
turnam. Isso e' o analogo do metabolismo: moleculas entram e saem, o corpo fica.

  macro_persistencia  PM = |C_big(t) ∩ C_big(t-Δ)| / |C_big(t)|
      onde C_big = conjunto de PARTÍCULAS que estao em componentes >= min_size

  IAT = PM * (1 - PM) * 4 * R
      O fator PM*(1-PM)*4 e' maximo em PM=0.5: nem congelado nem dissolvido.
      O fator R exige turnover -- sem renovacao nao e' processo, e' cristal.

IAT ~ 0 : morto (congelado OU dissolvido OU sem turnover)
IAT ~ 1 : candidato a vida (estrutura agregada persiste E se renova)

Previsao falsificavel: um universo com IAT alto deve tambem mostrar
componentes com tamanho em estado estacionario nao-trivial. Se IAT for alto
mas o maior componente for 0 ou todos, a heuristica esta errada.

Uso:
    python3 probe_autopoiese.py --steps 4000 --seed 5
"""
import argparse
import json
import os
from collections import defaultdict

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import genesis_v1 as G


def particle_set_in_big_components(bi, bj, n, min_size=4):
    """Conjunto de particulas pertencentes a componentes conexos >= min_size."""
    if bi.size == 0:
        return frozenset()
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    big = np.nonzero(sizes >= min_size)[0]
    if big.size == 0:
        return frozenset()
    keep = np.isin(lab, big)
    return frozenset(np.nonzero(keep)[0].tolist())


def bond_set(bi, bj):
    """Conjunto de ligacoes como pares ordenados (i<j)."""
    if bi.size == 0:
        return frozenset()
    lo = np.minimum(bi, bj)
    hi = np.maximum(bi, bj)
    return frozenset(zip(lo.tolist(), hi.tolist()))


def autopoiesis_index(prev, cur, delta=50):
    """IAT entre duas amostras espacadas de `delta` passos.

    prev, cur: dicts com 'bonds' (frozenset de pares) e 'big' (frozenset de
    particulas em componentes grandes).
    """
    B0, B1 = prev["bonds"], cur["bonds"]
    if len(B1) == 0 or len(B0) == 0:
        return dict(IAT=0.0, P=0.0, R=0.0, PM=0.0, note="sem ligacoes")
    persist = len(B0 & B1) / len(B1)
    renewal = len(B1 - B0) / len(B1)
    ident = len(B0 & B1) / len(B0)

    S0, S1 = prev["big"], cur["big"]
    if len(S1) == 0 or len(S0) == 0:
        pm = 0.0
    else:
        pm = len(S0 & S1) / len(S1)

    # fator de equilibrio: maximo em pm=0.5
    bal = 4.0 * pm * (1.0 - pm)
    iat = bal * renewal
    return dict(IAT=round(iat, 4), P=round(persist, 4), R=round(renewal, 4),
                ident=round(ident, 4), PM=round(pm, 4))


def sample(u, min_size=4):
    bi, bj, _ = u.active_bonds()
    return dict(bonds=bond_set(bi, bj),
                big=particle_set_in_big_components(bi, bj, u.cfg.N, min_size),
                n_bonds=int(bi.size))


def run(cfg, steps, delta=50, min_size=4, verbose=True):
    u = G.Universe(cfg)
    samples = []
    marks = []
    for s in range(steps):
        u.step()
        if s % delta == 0:
            samples.append(sample(u, min_size))
            marks.append(s)
    rows = []
    for k in range(1, len(samples)):
        m = autopoiesis_index(samples[k - 1], samples[k])
        m["step"] = marks[k]
        m["n_bonds"] = samples[k]["n_bonds"]
        m["big_size"] = len(samples[k]["big"])
        rows.append(m)
    if verbose:
        for r in rows[:8]:
            print(f"  passo {r['step']:5d}  lig={r['n_bonds']:4d} "
                  f"grandes={r['big_size']:4d}  P={r['P']:.3f} R={r['R']:.3f} "
                  f"PM={r['PM']:.3f}  IAT={r['IAT']:.4f}  [{r.get('note','')}]")
    iats = np.array([r["IAT"] for r in rows]) if rows else np.zeros(1)
    stats = dict(mean=round(float(iats.mean()), 4),
                 max=round(float(iats.max()), 4),
                 bonds=round(float(np.mean([r["n_bonds"] for r in rows])), 1)
                 if rows else 0.0,
                 mean_R=round(float(np.mean([r["R"] for r in rows])), 4)
                 if rows else 0.0,
                 note=rows[-1].get("note", "?") if rows else "?")
    return rows, stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=5)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    print("=" * 78)
    print("VALIDACAO DO IAT -- incluindo o caso GEL (o unico que discrimina)")
    print("=" * 78)
    print("Previsao: gel->IAT~0 por congelamento, quimica->IAT alto, gas->0")

    regimes = {
        "gas": dict(T_bath=0.5, form_prob=0.0, A=np.zeros((6, 6))),
        # GEL: quimica ligada ao maximo com temperatura ~0. Centenas de ligacoes,
        # nenhuma quebra => P~1, R~0 => IAT deve ser ~0 POR CONGELAMENTO.
        #
        # Duas correcoes aprendidas ao montar este regime:
        # 1) a primeira versao nao tinha gel nenhum: gas e cristal usavam
        #    form_prob=0.0, logo davam IAT=0 por vacuidade ("sem ligacoes") e
        #    nao testavam a heuristica.
        # 2) a segunda tentativa (T_bath=0.002 + form_prob=1.0) tambem deu 0
        #    ligacoes, por um motivo fisico: _bond_formation exige
        #    0.5*|dv|^2 >= Eact, e com T=0.002 as velocidades termicas sao
        #    ~0.045 => 0.5*v^2 ~ 1e-3 << Eact=0.020. Ou seja: FRIO IMPEDE A
        #    FORMACAO, nao cria gel. Para congelar de verdade e' preciso
        #    Eact=0 (ligacao sem barreira) e temperatura baixa (sem quebra).
        "gel": dict(T_bath=0.002, form_prob=1.0, rbind=0.045,
                    bond_energy_cost=0.0, A=np.full((6, 6), 0.35),
                    Eact=np.zeros((6, 6)), rbreak=0.20),
        "quimica": dict(form_prob=0.8),
    }
    results = {}
    for name, over in regimes.items():
        cfg = G.CosmologyConfig(**over)
        cfg.seed = args.seed
        print(f"\n[{name}]")
        rows, stats = run(cfg, args.steps)
        results[name] = dict(rows=rows, stats=stats)
        print(f"  -> IAT medio={stats['mean']} max={stats['max']} "
              f"R medio={stats['mean_R']} lig med={stats['bonds']} "
              f"[{stats['note']}]")

    print("\n" + "=" * 78)
    print("VEREDITO")
    print("=" * 78)
    gel = results["gel"]["stats"]
    qui = results["quimica"]["stats"]
    gas = results["gas"]["stats"]
    print(f"gas    : IAT={gas['mean']:.4f}  lig={gas['bonds']}  R={gas['mean_R']:.3f}")
    print(f"gel    : IAT={gel['mean']:.4f}  lig={gel['bonds']}  R={gel['mean_R']:.3f}")
    print(f"quimica: IAT={qui['mean']:.4f}  lig={qui['bonds']}  R={qui['mean_R']:.3f}")
    # criterio honesto: o gel tem de ter ligacoes E IAT baixo
    gel_ok = gel["bonds"] > 50 and gel["mean"] < 0.10
    qui_ok = qui["mean"] > max(gel["mean"], gas["mean"]) + 0.15
    if gel_ok and qui_ok:
        verdict = ("IAT DISCRIMINA: distingue gel congelado (com ligacoes) "
                   "de quimica com turnover")
    elif not gel_ok:
        verdict = (f"IAT FALHA NO GEL: {gel['bonds']} ligacoes mas IAT="
                   f"{gel['mean']:.4f} -- nao mede congelamento")
    else:
        verdict = "IAT NAO SEPARA quimica de gel"
    print(f"\n{verdict}")
    json.dump(results, open("relatorios/autopoiese.json", "w"),
              indent=2, default=str)
    print("salvo em relatorios/autopoiese.json")


if __name__ == "__main__":
    main()
