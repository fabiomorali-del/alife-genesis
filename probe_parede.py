"""Barreira de permeabilidade: o interior do anel passa do controle nulo?

Vetorizado: ray casting em numpy (sem loop Python por particula). O gargalo
anterior era o mascaramento, nao a fisica.
"""
import sys
import numpy as np
import math
import genesis_v1 as G
from probe_anel_dentro import cycles

L = 1.0


def pip_mask(pts, poly):
    """Ray casting vetorizado para TODAS as particulas de uma vez."""
    x = pts[:, 0][:, None]
    y = pts[:, 1][:, None]
    xi = poly[:, 0][None, :]
    yi = poly[:, 1][None, :]
    xj = np.roll(poly[:, 0], -1)[None, :]
    yj = np.roll(poly[:, 1], -1)[None, :]
    cond = (yi > y) != (yj > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xint = (xj - xi) * (y - yi) / (yj - yi) + xi
    return ((cond & (x < xint)).sum(axis=1) % 2) == 1


def mask_of(u, poly, N):
    m = np.zeros(N, dtype=bool)
    for dx in (-L, 0.0, L):
        for dy in (-L, 0.0, L):
            m |= pip_mask(u.x[:, :2], poly + np.array([dx, dy]))
    return m


def tvd(a, b):
    pa, pb = a / max(a.sum(), 1), b / max(b.sum(), 1)
    return 0.5 * float(np.sum(np.abs(pa - pb)))


def hist(sp, mask):
    return np.bincount(sp[mask], minlength=6).astype(float)


def run(k_wall, r_wall, k_bend=0.15, l0=0.045, steps=1200, seed=11, nnul=150):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, Eact=np.zeros((6, 6)),
                            Ebond=np.full((6, 6), 3.0), rbreak=0.090,
                            rbind=0.045)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(120.0)
    cfg.k_wall = k_wall
    cfg.r_wall = r_wall
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    out = dict(lig=int(bi.size), nos=0, area=0.0, obs=0.0, nul=0.0, sd=0.0,
               z=0.0, dentro=0)
    if bi.size < 10:
        return out
    cy = cycles(u, bi, bj, cfg.N, l0)
    if not cy:
        return out
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    m_in = mask_of(u, P, cfg.N)
    out.update(nos=int(nn), area=float(A), dentro=int(m_in.sum()))
    if m_in.sum() < 5 or (~m_in).sum() < 5:
        return out
    obs = tvd(hist(u.sp, m_in), hist(u.sp, ~m_in))
    c = P.mean(axis=0)
    rel = P - c
    rng = np.random.default_rng(7)
    nulos = []
    for _ in range(nnul):
        Q = (rel + rng.uniform(0, L, size=2)) % L
        m = mask_of(u, Q, cfg.N)
        ni, no = m.sum(), (~m).sum()
        if ni < 5 or no < 5:
            continue
        nulos.append(tvd(hist(u.sp, m), hist(u.sp, ~m)))
    nulos = np.array(nulos)
    if nulos.size < 10:
        return out
    out.update(obs=obs, nul=float(nulos.mean()), sd=float(nulos.std()),
               z=float((obs - nulos.mean()) / max(nulos.std(), 1e-9)))
    return out


def main():
    print("BARREIRA DE PERMEABILIDADE (k_wall): o interior passa do nulo?")
    print(f"{'k_wall':>7s} {'r_wall':>7s} {'lig':>5s} {'nos':>4s} {'area':>8s} "
          f"{'dentro':>7s} {'TVD':>7s} {'nulo':>7s} {'sd':>7s} {'z':>7s}")
    for k_wall, r_wall in ((0.0, 0.020), (1.0, 0.020), (4.0, 0.020),
                           (1.0, 0.035), (4.0, 0.035), (10.0, 0.035)):
        d = run(k_wall, r_wall)
        print(f"{k_wall:7.2f} {r_wall:7.3f} {d['lig']:5d} {d['nos']:4d} "
              f"{d['area']:8.5f} {d['dentro']:7d} {d['obs']:7.4f} "
              f"{d['nul']:7.4f} {d['sd']:7.4f} {d['z']:+7.2f}")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
