"""A predicao da L29: cobertura cai proporcionalmente ao numero de ligacoes?

Se cob ~ comprimento/(perimetro do dominio), entao reduzir ligacoes reduz
cobertura na mesma proporcao -- e existe um regime com corpo pequeno o
bastante para ser membrana em vez de malha.

Controla o numero de ligacoes por VIA FISICA (probabilidade de formacao e
barreira), nao desligando quimica no meio.
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G


def one(seed, form_prob, steps=600, W=128, l0=0.045, k_bend=0.15,
        k_wall=4.0, r_wall=0.035, beta=120.0, k_bar=0.9, eact=0.0):
    cfg = G.CosmologyConfig(seed=seed, form_prob=form_prob, W=W, H=W)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.full((6, 6), eact)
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
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    wall = (u.wall[:cfg.W * cfg.H] > 0)
    compr = bi.size * l0
    return dict(fp=form_prob, lig=int(bi.size), cob=float(wall.mean()),
                compr=float(compr))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=600)
    a = ap.parse_args()
    print("COBERTURA vs NUMERO DE LIGACOES (W=128)")
    print(f"{'form_prob':>10s} {'lig':>5s} {'compr':>7s} {'cobertura':>10s} "
          f"{'cob*W/compr':>12s}")
    res = []
    for fp in (0.05, 0.15, 0.30, 0.50, 0.75, 0.95):
        d = one(11, fp, steps=a.steps)
        res.append(d)
        k = d["cob"] * 128 / max(d["compr"], 1e-9)
        print(f"{fp:10.2f} {d['lig']:5d} {d['compr']:7.2f} "
              f"{100*d['cob']:9.1f}% {k:12.3f}")
        sys.stdout.flush()
    print()
    ligs = np.array([d["lig"] for d in res], dtype=float)
    cobs = np.array([d["cob"] for d in res], dtype=float)
    ok = ligs > 0
    if ok.sum() >= 3:
        # correlacao de Spearman entre ligacoes e cobertura
        rl = np.argsort(np.argsort(ligs[ok]))
        rc = np.argsort(np.argsort(cobs[ok]))
        rho = float(np.corrcoef(rl, rc)[0, 1])
        print(f"Spearman(ligacoes, cobertura) = {rho:+.3f}")
        # a lei: cob ~ ligacoes*l0/lado  (fracao de comprimento por unidade)
        lei = ligs * 0.045 / 1.0 / 128
        print(f"cobertura observada vs prevista (lig*l0/(W*dx)) na maior:")
        print(f"  obs {cobs[ok][-1]:.3f}  prev {min(1.0, lei[ok][-1]):.3f}")
        if rho > 0.9:
            print("PREDICAO CONFIRMADA: cobertura cresce monotonica com ligacoes.")
            men = res[0]
            print(f"Com form_prob={men['fp']:.2f}: {men['lig']} ligacoes, "
                  f"cobertura {100*men['cob']:.1f}%")
            print("Existe regime de corpo pequeno; o teto da malha e' de")
            print("QUANTIDADE de materia ligada, nao principio fisico.")
        else:
            print("PREDICAO FALHOU: cobertura nao acompanha ligacoes.")


if __name__ == "__main__":
    main()
