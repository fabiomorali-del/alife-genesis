"""Reator v2: metrica ROBUSTA (p-valor empirico, mediana/MAD).

A razao nut_in/nut_out da v1 explodia quando nut_out -> 0 (desvio nulo 0.81
contra media 0.92). A razao e' uma estatistica instavel, nao um efeito fraco.

Aqui uso tres medidas robustas:
  1. p-valor empirico: fracao de nulos mais extremos que o observado
  2. diferenca normalizada (in-out)/(in+out), sempre em [-1,1]
  3. mediana e MAD do nulo, nao media e desvio
"""
import argparse
import math

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles
from probe_parede import mask_of

L = 1.0


def cells_of(u, cfg, mask):
    W, H = cfg.W, cfg.H
    ix = (u.x[:, 0] * W).astype(np.int64) % W
    iy = (u.x[:, 1] * H).astype(np.int64) % H
    cell = iy * W + ix
    inside = np.unique(cell[mask])
    out = np.setdiff1d(np.arange(W * H), inside)
    if inside.size < 3 or out.size < 10:
        return None
    return inside, out


def contrast(nut, inside, out):
    """Diferenca normalizada: -1 = interior vazio, +1 = interior cheio."""
    a = nut[inside].mean()
    b = nut[out].mean()
    s = a + b
    return (a - b) / s if s > 1e-15 else 0.0, a, b


def run(seed=11, l0=0.045, k_bend=0.15, k_wall=4.0, r_wall=0.035,
        steps=1200, nnul=300, beta=120.0):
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
    nut = u.G[1::cfg.C]
    r = cells_of(u, cfg, m_in)
    if r is None:
        print("mascara degenerada")
        return
    inside, out = r
    obs, a, b = contrast(nut, inside, out)
    print(f"anel: {nn} nos, area {A:.5f} ({100*A:.2f}% caixa), "
          f"{int(m_in.sum())} particulas dentro")
    print(f"nutriente: dentro {a:.6f}  fora {b:.6f}  razao {a/max(b,1e-12):.4f}")
    print(f"contraste normalizado observado = {obs:+.4f}  "
          f"(-1 interior vazio, +1 cheio)")

    c = P.mean(axis=0)
    rel = P - c
    rng = np.random.default_rng(7)
    nul = []
    for _ in range(nnul):
        Q = (rel + rng.uniform(0, L, size=2)) % L
        m = mask_of(u, Q, cfg.N)
        if m.sum() < 5:
            continue
        rr = cells_of(u, cfg, m)
        if rr is None:
            continue
        nul.append(contrast(nut, rr[0], rr[1])[0])
    nul = np.array(nul)
    if nul.size < 20:
        print("nulo insuficiente")
        return

    med = float(np.median(nul))
    mad = float(np.median(np.abs(nul - med)))
    # p-valor empirico bilateral
    p_lo = float((nul <= obs).mean())
    p_hi = float((nul >= obs).mean())
    p = 2.0 * min(p_lo, p_hi)
    p = min(1.0, max(p, 1.0 / nul.size))
    print(f"\nNULO (n={nul.size}): mediana {med:+.4f}  MAD {mad:.4f}  "
          f"min {nul.min():+.4f}  max {nul.max():+.4f}")
    print(f"p-valor empirico bilateral = {p:.4f}")
    if mad > 1e-9:
        print(f"z robusto = {(obs - med) / (1.4826*mad):+.2f}")
    print()
    if p < 0.01:
        print(f"VEREDITO: interior difere do nulo (p={p:.4f} < 0.01).")
        print(f"Contraste {obs:+.3f}: o anel {'esvazia' if obs<0 else 'enche'}"
              f" o proprio interior.")
    elif p < 0.05:
        print(f"VEREDITO: marginal (p={p:.4f}). Repetir com mais nulos/seeds.")
    else:
        print(f"VEREDITO: NAO difere do nulo (p={p:.4f}).")
        print("Confirma a L28: o interior nao e' um reator distinguivel.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--l0", type=float, default=0.045)
    ap.add_argument("--k_bend", type=float, default=0.15)
    ap.add_argument("--k_wall", type=float, default=4.0)
    ap.add_argument("--r_wall", type=float, default=0.035)
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--nnul", type=int, default=300)
    a = ap.parse_args()
    run(seed=a.seed, l0=a.l0, k_bend=a.k_bend, k_wall=a.k_wall,
        r_wall=a.r_wall, steps=a.steps, nnul=a.nnul)


if __name__ == "__main__":
    main()
