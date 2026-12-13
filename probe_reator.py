"""O interior do anel e' um reator? Mede o CAMPO dentro vs fora, com nulo.

Predicao da L28: sem reator, a concentracao de nutriente dentro do anel e'
indistinguivel da vizinhanca (z < 3), por mais parede que se adicione.
Controle nulo: mesma forma, mesma area, posicao aleatoria.
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles
from probe_parede import mask_of

L = 1.0


def field_stats(u, cfg, mask):
    """Media de nutriente (canal 1) e sinal (canal 0) dentro/fora da mascara."""
    nut = u.G[1::cfg.C]
    sig = u.G[0::cfg.C]
    W, H = cfg.W, cfg.H
    grid = np.arange(W * H).reshape(H, W)
    # celula de cada particula
    ix = (u.x[:, 0] * W).astype(np.int64) % W
    iy = (u.x[:, 1] * H).astype(np.int64) % H
    cell = grid[iy, ix]
    # celulas cobertas pelas particulas dentro da mascara
    inside_cells = np.unique(cell[mask])
    all_cells = np.arange(W * H)
    out_cells = np.setdiff1d(all_cells, inside_cells)
    if inside_cells.size < 3 or out_cells.size < 10:
        return None
    return dict(
        nut_in=float(nut[inside_cells].mean()),
        nut_out=float(nut[out_cells].mean()),
        sig_in=float(sig[inside_cells].mean()),
        sig_out=float(sig[out_cells].mean()),
        n_cells=int(inside_cells.size),
    )


def run(seed=11, l0=0.045, k_bend=0.15, k_wall=4.0, r_wall=0.035,
        steps=1200, nnul=150, beta=120.0):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, Eact=np.zeros((6, 6)),
                            Ebond=np.full((6, 6), 3.0), rbreak=0.090,
                            rbind=0.045)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta)
    cfg.k_wall = k_wall
    cfg.r_wall = r_wall
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    if bi.size < 10:
        print(f"lig={bi.size}: sem corpo")
        return
    cy = cycles(u, bi, bj, cfg.N, l0)
    if not cy:
        print("sem ciclo")
        return
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    m_in = mask_of(u, P, cfg.N)
    print(f"anel: {nn} nos, area {A:.5f} ({100*A:.2f}% caixa), "
          f"{int(m_in.sum())} particulas dentro")

    obs = field_stats(u, cfg, m_in)
    if obs is None:
        print("mascara degenerada")
        return
    print(f"\nCAMPO dentro vs fora (observado):")
    print(f"  nutriente: dentro {obs['nut_in']:.6f}  fora {obs['nut_out']:.6f}"
          f"  razao {obs['nut_in']/max(obs['nut_out'],1e-12):.4f}")
    print(f"  sinal:     dentro {obs['sig_in']:.6f}  fora {obs['sig_out']:.6f}"
          f"  razao {obs['sig_in']/max(obs['sig_out'],1e-12):.4f}")

    # NULO DE POSICAO: mesma forma/area colocada ao acaso
    c = P.mean(axis=0)
    rel = P - c
    rng = np.random.default_rng(7)
    nr, nr_s = [], []
    for _ in range(nnul):
        Q = (rel + rng.uniform(0, L, size=2)) % L
        m = mask_of(u, Q, cfg.N)
        if m.sum() < 5:
            continue
        st = field_stats(u, cfg, m)
        if st is None:
            continue
        nr.append(st["nut_in"] / max(st["nut_out"], 1e-12))
        nr_s.append(st["sig_in"] / max(st["sig_out"], 1e-12))
    nr = np.array(nr)
    nr_s = np.array(nr_s)
    if nr.size < 10:
        print("nulo insuficiente")
        return

    r_obs = obs["nut_in"] / max(obs["nut_out"], 1e-12)
    z = (r_obs - nr.mean()) / max(nr.std(), 1e-9)
    print(f"\nNULO DE POSICAO (n={nr.size}):")
    print(f"  razao nutriente: media {nr.mean():.4f}  desvio {nr.std():.4f}  "
          f"p95 {np.percentile(nr,95):.4f}")
    print(f"  z = {z:+.2f}")
    zs = (obs["sig_in"] / max(obs["sig_out"], 1e-12) - nr_s.mean()) / max(
        nr_s.std(), 1e-9)
    print(f"  sinal: media {nr_s.mean():.4f}  desvio {nr_s.std():.4f}  "
          f"z = {zs:+.2f}")
    print()
    if abs(z) < 3.0:
        print("VEREDITO: o interior NAO e' reator. Concentracao de nutriente")
        print("dentro do anel e' indistinguivel de uma janela vazia do mesmo")
        print("tamanho. Confirma a predicao da L28.")
    else:
        print("VEREDITO: o interior difere do nulo em |z|>=3.")
        print("Ha' assinatura de reator (deplecao ou acumulo).")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--l0", type=float, default=0.045)
    ap.add_argument("--k_bend", type=float, default=0.15)
    ap.add_argument("--k_wall", type=float, default=4.0)
    ap.add_argument("--r_wall", type=float, default=0.035)
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--nnul", type=int, default=150)
    a = ap.parse_args()
    run(seed=a.seed, l0=a.l0, k_bend=a.k_bend, k_wall=a.k_wall,
        r_wall=a.r_wall, steps=a.steps, nnul=a.nnul)


if __name__ == "__main__":
    main()
