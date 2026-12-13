"""TETO DE RESOLUCAO: a cobertura de 98% e' fisica ou e' espessura de 1 celula?

Achado L29/L30: com W=64 a parede cobre 98% do grid. Mas a parede tem
exatamente 1 celula de espessura. Se a cobertura for dominada por resolucao,
refinar o grid tem de derrubar a cobertura sem mudar nada na fisica.

Predicao falsificavel: cobertura ~ 1 - exp(-comprimento/(W*dx)) aproximadamente
escala como 1/W para comprimento fixo. Se W dobra e cobertura nao cai, o teto
e' fisico (o corpo realmente ocupa o espaco) e refinar nao ajuda.
"""
import argparse
import math
import sys
import time

import numpy as np

import genesis_v1 as G


def one(seed, W, steps=500, l0=0.045, k_bend=0.15, k_wall=4.0,
        r_wall=0.035, beta=120.0, k_bar=0.9):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, W=W, H=W)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 3.0)
    cfg.rbind = 0.045
    cfg.rbreak = 0.090
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta)
    cfg.k_wall = k_wall
    cfg.r_wall = r_wall
    cfg.k_bar = k_bar
    u = G.Universe(cfg)
    t0 = time.time()
    for _ in range(steps):
        u.step()
    dt = time.time() - t0
    bi, bj, _ = u.active_bonds()
    wall = (u.wall[:cfg.W*cfg.H] > 0)
    # comprimento de parede em unidades de comprimento
    compr = bi.size * l0 if bi.size else 0.0
    return dict(W=W, lig=int(bi.size), cob=float(wall.mean()),
                compr=float(compr), tps=steps / dt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=500)
    a = ap.parse_args()
    print("TETO DE RESOLUCAO: cobertura cai com grid mais fino?")
    print(f"{'W':>5s} {'lig':>5s} {'compr':>7s} {'cobertura':>10s} "
          f"{'cob*W':>7s} {'passos/s':>9s}")
    res = []
    for W in (64, 96, 128, 192):
        d = one(11, W, steps=a.steps)
        res.append(d)
        print(f"{d['W']:5d} {d['lig']:5d} {d['compr']:7.2f} "
              f"{100*d['cob']:9.1f}% {d['cob']*d['W']:7.2f} {d['tps']:9.1f}")
        sys.stdout.flush()
    print()
    c64 = res[0]["cob"]
    c192 = res[-1]["cob"]
    print(f"cobertura W=64 {100*c64:.1f}%  ->  W=192 {100*c192:.1f}%")
    # lei de escala: para barreira de espessura fixa num grid de lado W,
    # a fracao coberta escala como 1/W se o comprimento for constante.
    pred = [d["cob"] * d["W"] for d in res]
    espalhamento = np.std(pred) / max(np.mean(pred), 1e-9)
    print(f"cob*W (deveria ser constante se for resolucao): "
          f"{[round(p, 2) for p in pred]}  cv={espalhamento:.3f}")
    print()
    if c192 < c64 - 0.25 and espalhamento < 0.35:
        print("TETO DE RESOLUCAO CONFIRMADO: cobertura escala ~1/W.")
        print("A malha de 98% era espessura de 1 celula, nao estrutura fisica.")
        print("Refinar o grid libera o k_bar para separar dentro/fora.")
    elif c192 < c64 - 0.25:
        print("Cobertura cai com W mas nao pela lei 1/W -- ha' efeito fisico")
        print("junto com o de resolucao.")
    else:
        print("TETO FISICO: cobertura resiste ao refinamento.")
        print("O corpo realmente ocupa o espaco; refinar nao quebra o teto.")


if __name__ == "__main__":
    main()
