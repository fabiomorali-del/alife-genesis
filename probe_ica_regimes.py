#!/usr/bin/env python3
"""O ICA discrimina os 5 regimes? Se nao, nao serve como fitness.

Antes de mudar o que o universo OTIMIZA, a metrica tem de separar os regimes
que a calibracao ja' classifica corretamente. Caso contrario eu estaria
construindo um fitness sobre ruido -- o mesmo erro da autopromoção (LICOES L05).

O ICA ja' foi validado contra controle nao-vacuo (L17: real +0.00054 vs
efemero +0.00003, 18x). A pergunta aqui e' distincta: ele ORDENA os regimes
de forma interpretavel?

Tabela alvo (de probe_calibra.py, 5/5 corretos):
    gas              sem ligacoes       -> ICA deve ser ~0 (sem corpo)
    cristal          congelado          -> corpo estatico; ICA ~0 ou negativo
    intermediario    quimica difusa     -> ICA > 0
    quimica_forte    quimica difusa     -> ICA > 0
    membrana         quimica difusa     -> ICA > 0

Previsao falsificavel: se o ICA nao ordenar cristal < quimica, ele nao mede
"coletivo governa individuo" e sim outra coisa.

Uso:
    python3 probe_ica_regimes.py --steps 1200
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G

REGIMES = {}


def _reg(name, **kw):
    base = dict(seed=11)
    base.update(kw)
    REGIMES[name] = base


# mesmos regimes de probe_calibra.py
_reg("gas", T_bath=0.20, form_prob=0.0, Eact=np.full((6, 6), 1e9),
     energy_yield=0.0, rad_base=0.0)
_reg("cristal", T_bath=0.002, form_prob=0.0, Eact=np.full((6, 6), 1e9),
     energy_yield=0.0, rad_base=0.0, kcore=8.0)
_reg("intermediario", form_prob=0.30, Eact=np.full((6, 6), 0.020))
_reg("quimica_forte", form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045)
_reg("membrana", form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045,
     Ebond=np.full((6, 6), 0.9), rbreak=0.075)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--window", type=int, default=64)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    print("=" * 78)
    print("O ICA DISCRIMINA OS REGIMES?")
    print("=" * 78)
    print(f"steps={args.steps}  janela={args.window}\n")
    print(f"{'regime':>16s} {'lig':>5s} {'maior':>6s} {'ICA':>10s} "
          f"{'ICA<0?':>7s}  diag")
    rows = {}
    for name, kw in REGIMES.items():
        cfg = G.CosmologyConfig(**kw)
        cfg.ica_window = args.window
        u = G.Universe(cfg)
        tel = G.TelemetryEngine(cfg)
        # burn-in sem gravar, depois grava e mede
        for _ in range(max(0, args.steps - args.window - 200)):
            u.step()
        for _ in range(200):
            u.step()
            tel.record(u)
        rep = tel.measure(u)
        ica = tel.ica()
        rows[name] = dict(ica=ica, bonds=rep["bonds"],
                          largest=rep["largest_component"],
                          diag=rep["diagnosis"])
        print(f"{name:>16s} {rep['bonds']:5d} {rep['largest_component']:6d} "
              f"{ica:+10.6f} {str(ica < 0):>7s}  {rep['diagnosis'][:28]}")

    print()
    print("=" * 78)
    print("ORDENACAO")
    print("=" * 78)
    order = sorted(rows, key=lambda k: rows[k]["ica"])
    for i, k in enumerate(order):
        print(f"  {i+1}. {k:16s} ICA={rows[k]['ica']:+.6f}")

    print()
    print("-" * 78)
    print("TESTES DE ACEITACAO")
    print("-" * 78)
    ok = 0
    tot = 0

    tot += 1
    cond = abs(rows["gas"]["ica"]) < 2e-4
    print(f"  [{ 'OK' if cond else 'FALHA'}] gas ~0 "
          f"(ICA={rows['gas']['ica']:+.6f})")
    ok += cond

    tot += 1
    cond = rows["cristal"]["ica"] < rows["quimica_forte"]["ica"]
    print(f"  [{'OK' if cond else 'FALHA'}] cristal < quimica_forte "
          f"({rows['cristal']['ica']:+.6f} < {rows['quimica_forte']['ica']:+.6f})")
    ok += cond

    tot += 1
    cond = rows["quimica_forte"]["ica"] > 1e-4
    print(f"  [{'OK' if cond else 'FALHA'}] quimica_forte > 1e-4 "
          f"({rows['quimica_forte']['ica']:+.6f})")
    ok += cond

    tot += 1
    cond = rows["intermediario"]["ica"] > 0
    print(f"  [{'OK' if cond else 'FALHA'}] intermediario > 0 "
          f"({rows['intermediario']['ica']:+.6f})")
    ok += cond

    print(f"\n  {ok}/{tot} testes de aceitacao")
    print()
    if ok >= 3:
        print("VEREDITO: ICA discrimina. Candidato a fitness.")
    else:
        print("VEREDITO: ICA NAO discrimina os regimes. Nao usar como fitness;")
        print("         investigar se a janela temporal e' adequada a cada regime")

    json.dump(rows, open("relatorios/ica_regimes.json", "w"), indent=2)
    print("\nsalvo em relatorios/ica_regimes.json")


if __name__ == "__main__":
    main()
