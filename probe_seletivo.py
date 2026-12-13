"""SELETIVIDADE DE LIGACAO: o teto da malha e' quebravel?

O achado da L29: com Eact=0 global, todas as 6 especies ligam com todas, o
corpo vira uma malha que cobre 97.8% do grid, e k_bar congela o campo em vez
de separar. Nenhum valor de k_bar funciona.

HIPOTESE (falsificavel): a malha nao e' um principio fisico, e' consequencia
de Eact ser uniforme. Se o lipidio so' ligar com lipidio -- quimica de
afinidade, que e' o que uma membrana real e' -- entao:
  1. a parede fica CONCENTRADA nos corpos lipidicos (20% das particulas)
  2. a razao dentro/fora pode passar de 1.5
  3. e so' entao k_bar tem chance de separar

Mede cobertura antes/depois. Se a cobertura nao cair, a hipotese morre.
"""
import argparse
import math

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles
from probe_parede import mask_of

L = 1.0
ESP = ["solvente", "lipidio", "catalisador", "MonA", "MonB", "sensor"]


def build(seed, modo, l0=0.045, k_bend=0.15, k_wall=4.0, r_wall=0.035,
          beta=120.0, k_bar=0.9):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    E = np.zeros((6, 6))
    if modo == "seletivo":
        # Lipidio liga SO' com lipidio (Eact 0 nesse par). Todas as outras
        # combinacoes com barreira alta: nao ligam. Isso e' afinidade quimica.
        E[:, :] = 1.0e3
        E[1, 1] = 0.0
    elif modo == "lip_solv":
        # Lipidio liga com lipidio e com solvente (bicamada + agua).
        E[:, :] = 1.0e3
        E[1, 1] = 0.0
        E[1, 0] = E[0, 1] = 0.0
    cfg.Eact = E
    cfg.Ebond = np.full((6, 6), 3.0)
    cfg.rbind = 0.045
    cfg.rbreak = 0.090
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta)
    cfg.k_wall = k_wall
    cfg.r_wall = r_wall
    cfg.k_bar = k_bar
    return cfg


def one(seed, modo, steps=800, nnul=100):
    cfg = build(seed, modo)
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    W, H = cfg.W, cfg.H
    wall = (u.wall[:cfg.W*cfg.H] > 0).reshape(H, W)
    out = dict(modo=modo, seed=seed, lig=int(bi.size), nos=0, dentro=0,
               cob=float(wall.mean()), w_in=0.0, w_out=0.0, rat=0.0,
               obs=0.0, p=1.0)
    if bi.size < 10:
        return out
    # fracao de ligacoes que envolvem lipidio
    spb = u.sp[bi]
    out["frac_lip"] = float(((spb == 1) | (u.sp[bj] == 1)).mean())
    cy = cycles(u, bi, bj, cfg.N, 0.045)
    if not cy:
        return out
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    m_in = mask_of(u, P, cfg.N)
    ix = (u.x[:, 0] * W).astype(np.int64) % W
    iy = (u.x[:, 1] * H).astype(np.int64) % H
    cell = iy * W + ix
    ins = np.unique(cell[m_in])
    outs = np.setdiff1d(np.arange(W * H), ins)
    out.update(nos=int(nn), dentro=int(m_in.sum()))
    if ins.size < 3 or outs.size < 10:
        return out
    wf = wall.reshape(-1)
    wi, wo = float(wf[ins].mean()), float(wf[outs].mean())
    out.update(w_in=wi, w_out=wo, rat=wi / max(wo, 1e-9))
    # contraste de nutriente com nulo de posicao
    from probe_reator2 import contrast
    nut = u.G[1::cfg.C]
    obs = contrast(nut, ins, outs)[0]
    c = P.mean(axis=0)
    rel = P - c
    rng = np.random.default_rng(7)
    nul = []
    for _ in range(nnul):
        Q = (rel + rng.uniform(0, L, size=2)) % L
        m = mask_of(u, Q, cfg.N)
        if m.sum() < 5:
            continue
        cc = iy * W + ix
        i2 = np.unique(cc[m])
        o2 = np.setdiff1d(np.arange(W * H), i2)
        if i2.size < 3 or o2.size < 10:
            continue
        nul.append(contrast(nut, i2, o2)[0])
    if len(nul) >= 20:
        nul = np.array(nul)
        p = 2.0 * min((nul <= obs).mean(), (nul >= obs).mean())
        out.update(obs=float(obs), p=float(min(1.0, max(p, 1.0 / nul.size))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=800)
    ap.add_argument("--seeds", type=int, default=2)
    a = ap.parse_args()
    print("SELETIVIDADE DE LIGACAO: quebra o teto da malha (97.8% de cobertura)?")
    print(f"{'modo':>10s} {'seed':>4s} {'lig':>5s} {'%lip':>6s} {'cob':>6s} "
          f"{'anos':>4s} {'dentro':>6s} {'w_in':>6s} {'w_out':>6s} {'rat':>6s} "
          f"{'contr':>7s} {'p':>6s}")
    acc = {}
    for modo in ("uniforme", "seletivo", "lip_solv"):
        for s in range(a.seeds):
            d = one(11 + s, modo, steps=a.steps)
            acc.setdefault(modo, []).append(d)
            print(f"{modo:>10s} {11+s:4d} {d['lig']:5d} "
                  f"{100*d.get('frac_lip',0):5.1f}% {100*d['cob']:5.1f}% "
                  f"{d['nos']:4d} {d['dentro']:6d} {100*d['w_in']:5.1f}% "
                  f"{100*d['w_out']:5.1f}% {d['rat']:6.3f} {d['obs']:+7.4f} "
                  f"{d['p']:6.3f}")
    print()
    for modo, ds in acc.items():
        cob = np.mean([d["cob"] for d in ds])
        rat = np.mean([d["rat"] for d in ds])
        sig = sum(1 for d in ds if d["p"] < 0.05)
        print(f"{modo:>10s}: cobertura {100*cob:5.1f}%  razao {rat:5.3f}  "
              f"significativos {sig}/{len(ds)}")
    print()
    cob_u = np.mean([d["cob"] for d in acc["uniforme"]])
    cob_s = np.mean([d["cob"] for d in acc["seletivo"]])
    if cob_s < cob_u - 0.15:
        print(f"TETO QUEBRADO: cobertura caiu de {100*cob_u:.1f}% para "
              f"{100*cob_s:.1f}%. A malha nao era principio, era Eact uniforme.")
    else:
        print(f"HIPOTESE MORTA: cobertura {100*cob_s:.1f}% vs {100*cob_u:.1f}%. "
              f"Seletividade nao concentra a parede.")


if __name__ == "__main__":
    main()
