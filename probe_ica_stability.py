#!/usr/bin/env python3
"""REFUTACAO DO ICA: a variabilidade dentro do regime engole o efeito.

O QUE ACONTECEU
---------------
Em LICOES L17 eu reportei o ICA como "primeira metrica que distingue corpo de
nao-corpo", com razao 18x contra um controle. Duas execucoes posteriores do
MESMO regime deram sinais OPOSTOS:

  probe_ica_regimes.py : quimica_forte = +0.002357, intermediario = -0.000825
  varredura manual     : quimica_forte NEGATIVO em 20/20 pontos,
                         intermediario POSITIVO em 15/15 pontos

Isso so' pode significar uma de duas coisas:
  (a) o ICA depende de ONDE no tempo se mede (nao e' propriedade do regime), ou
  (b) esta' sendo calculado sobre ruido.

ESTE SCRIPT MEDE (b) E (a) DIRETAMENTE
--------------------------------------
Para cada regime, com a mesma configuracao e a mesma semente:
  - coleta o ICA em N janelas consecutivas ao longo do tempo
  - reporta media, desvio, min, max e fracao de sinal trocado (sign flips)
  - compara o EFEITO (diferenca entre regimes) com o RUIDO (desvio dentro)

Criterio de aceitacao (o que faltou na L17):
    |media(A) - media(B)| > 3*max(sd_A, sd_B)   => efeito real
    caso contrario                              => indistinguivel de ruido

Uso:
    python3 probe_ica_stability.py --steps 3000 --window 64 --reps 40
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G

REGIMES = {
    "gas": dict(T_bath=0.20, form_prob=0.0, Eact=np.full((6, 6), 1e9),
                energy_yield=0.0, rad_base=0.0),
    "intermediario": dict(form_prob=0.30, Eact=np.full((6, 6), 0.020)),
    "quimica_forte": dict(form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045),
    "membrana": dict(form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045,
                     Ebond=np.full((6, 6), 0.9), rbreak=0.075),
}


def sample_ica(name, kw, seed, burn, window, reps, lag):
    """N valores consecutivos de ICA, um por janela deslizante."""
    cfg = G.CosmologyConfig(seed=seed, **kw)
    cfg.ica_window = window
    u = G.Universe(cfg)
    tel = G.TelemetryEngine(cfg)
    for _ in range(burn):
        u.step()
    out = []
    for _ in range(reps):
        for _ in range(window):
            u.step()
            tel.record(u)
        out.append(tel.ica(lag=lag))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--burn", type=int, default=800)
    ap.add_argument("--window", type=int, default=64)
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--lag", type=int, default=16)
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    print("=" * 78)
    print("ESTABILIDADE DO ICA: efeito vs ruido")
    print("=" * 78)
    print(f"janela={args.window} lag={args.lag} reps={args.reps} "
          f"burn={args.burn} seed={args.seed}\n")
    print(f"{'regime':>16s} {'media':>11s} {'desvio':>10s} {'min':>11s} "
          f"{'max':>11s} {'trocas':>7s}")
    data = {}
    for name, kw in REGIMES.items():
        v = sample_ica(name, kw, args.seed, args.burn, args.window,
                       args.reps, args.lag)
        data[name] = dict(mean=float(v.mean()), sd=float(v.std()),
                          lo=float(v.min()), hi=float(v.max()),
                          flips=int(np.sum(np.diff(np.sign(v)) != 0)),
                          n=int(v.size))
        d = data[name]
        print(f"{name:>16s} {d['mean']:+11.6f} {d['sd']:10.6f} "
              f"{d['lo']:+11.6f} {d['hi']:+11.6f} {d['flips']:5d}/{v.size-1}")

    print()
    print("=" * 78)
    print("EFEITO vs RUIDO (o criterio que faltou na L17)")
    print("=" * 78)
    print(f"{'par':>34s} {'efeito':>11s} {'3*ruido':>11s} {'veredito':>14s}")
    pairs = [("quimica_forte", "intermediario"), ("quimica_forte", "gas"),
             ("intermediario", "gas"), ("membrana", "quimica_forte")]
    n_sig = 0
    for a, b in pairs:
        if a not in data or b not in data:
            continue
        eff = abs(data[a]["mean"] - data[b]["mean"])
        noise = 3.0 * max(data[a]["sd"], data[b]["sd"])
        sig = eff > noise
        n_sig += sig
        print(f"{a+' vs '+b:>34s} {eff:11.6f} {noise:11.6f} "
              f"{'REAL' if sig else 'ruido':>14s}")

    # variabilidade relativa: o desvio dentro de cada regime comparado ao
    # proprio valor medio
    print()
    print("-" * 78)
    print("AMPLITUDE DENTRO DE CADA REGIME")
    print("-" * 78)
    for name, d in data.items():
        amp = d["hi"] - d["lo"]
        print(f"  {name:16s} amplitude = {amp:.6f}  "
              f"(media {d['mean']:+.6f}, entao a amplitude e' "
              f"{amp/max(1e-9,abs(d['mean'])):.0f}x o valor medio)")

    print()
    print("=" * 78)
    print("VEREDITO")
    print("=" * 78)
    print(f"  {n_sig}/{len(pairs)} pares separam efeito de ruido")
    if n_sig == 0:
        print("  -> O ICA NAO E' UMA MEDIDA: a variabilidade temporal dentro do")
        print("     regime e' maior que a diferenca entre regimes.")
        print("     Nao usar como fitness. A L17 estava errada.")
    else:
        print("  -> Ha separacao em alguns pares; usar apenas os que passaram.")

    json.dump(dict(args=vars(args), data=data, n_sig=n_sig),
              open("relatorios/ica_stability.json", "w"), indent=2)
    print("\nsalvo em relatorios/ica_stability.json")


if __name__ == "__main__":
    main()
