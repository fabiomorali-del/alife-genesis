"""TESTE DECISIVO: k_bar sobre parede CONCENTRADA (razao 1.544).

A L29 tinha concluido "o corpo e' malha, k_bar nao pode funcionar" com base em
cobertura 97.8%. Aquele numero era artefato de um bug: _wall_density nao
checava act[], entao desenhava parede para ligacoes MORTAS e saturava o grid.
Corrigido, a cobertura real e' 45.5% e a razao dentro/fora e' 1.544 --
a parede E' concentrada. O veredito da L29 estava morto.

Aqui: parede concentrada + k_bar bloqueando a difusao. Passa do nulo?
Fatorial: k_bar (campo) x reator (lipidio nao consome).
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles
from probe_parede import mask_of
from probe_reator2 import cells_of, contrast

L = 1.0


def one(seed, k_bar, reator, steps=900, W=96, l0=0.045, k_bend=0.15,
        k_wall=4.0, r_wall=0.035, beta=120.0, nnul=100):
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
    if reator:
        cm = np.ones(6)
        cm[1] = 0.0
        cfg.cons_mult = cm
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    out = dict(lig=int(bi.size), nos=0, dentro=0, obs=0.0, p=1.0, wn=0.0,
               rat=0.0)
    if bi.size < 10:
        return out
    cy = cycles(u, bi, bj, cfg.N, l0)
    if not cy:
        return out
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    m_in = mask_of(u, P, cfg.N)
    nut = u.G[1::cfg.C]
    r = cells_of(u, cfg, m_in)
    if r is None:
        return out
    ins, outs = r
    obs = contrast(nut, ins, outs)[0]
    wall = u.wall[:cfg.W * cfg.H]
    wf = wall[ins].mean() / max(wall[outs].mean(), 1e-9)
    out.update(nos=int(nn), dentro=int(m_in.sum()), obs=float(obs),
               wn=float(wall[ins].mean()), rat=float(wf))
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
    if len(nul) >= 20:
        nul = np.array(nul)
        p = 2.0 * min((nul <= obs).mean(), (nul >= obs).mean())
        out["p"] = float(min(1.0, max(p, 1.0 / nul.size)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=900)
    ap.add_argument("--seeds", type=int, default=2)
    a = ap.parse_args()
    print("k_bar SOBRE PAREDE CONCENTRADA (razao ~1.5). Passa do nulo?")
    print(f"{'k_bar':>6s} {'reator':>6s} {'seed':>4s} {'lig':>5s} {'nos':>4s} "
          f"{'dentro':>6s} {'w_in':>6s} {'rat':>6s} {'contr':>8s} {'p':>6s}")
    acc = {}
    for kbar in (0.0, 0.9, 0.99):
        for rt in (False, True):
            vs = []
            for s in range(a.seeds):
                d = one(11 + s, kbar, rt, steps=a.steps)
                vs.append(d)
                print(f"{kbar:6.2f} {str(rt):>6s} {11+s:4d} {d['lig']:5d} "
                      f"{d['nos']:4d} {d['dentro']:6d} {100*d['wn']:5.1f}% "
                      f"{d['rat']:6.2f} {d['obs']:+8.4f} {d['p']:6.3f}")
                sys.stdout.flush()
            acc[(kbar, rt)] = vs
    print()
    for k, vs in acc.items():
        ok = [d for d in vs if d["nos"] > 0]
        if not ok:
            continue
        c = float(np.mean([d["obs"] for d in ok]))
        sig = sum(1 for d in ok if d["p"] < 0.05)
        print(f"k_bar={k[0]:.2f} reator={str(k[1]):>5s}: contraste {c:+.4f}  "
              f"significativos {sig}/{len(ok)}")
    print()
    bk = [k for k in acc if k[1] and k[0] == 0.0]
    bf = [k for k in acc if k[1] and k[0] == 0.99]
    if bk and bf:
        c0 = np.mean([d["obs"] for d in acc[bk[0]] if d["nos"] > 0] or [0])
        c1 = np.mean([d["obs"] for d in acc[bf[0]] if d["nos"] > 0] or [0])
        print(f"reator sozinho: {c0:+.4f}  ->  com k_bar=0.99: {c1:+.4f}")
        if c1 < c0 - 0.15:
            print("k_bar AGRAVA o esvaziamento: a barreira de campo funciona")
            print("sobre a parede concentrada. O veredito da L29 era bug.")
        else:
            print("k_bar nao muda: campos ainda muito permeaveis.")


if __name__ == "__main__":
    main()
