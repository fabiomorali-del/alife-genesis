"""SELECAO CEGA POR TAMANHO DO ANEL -- a tecnica da L31.

Por que nao e' p-hacking: o criterio de inclusao e' `nos >= 15`, uma
propriedade GEOMETRICA do corpo (variavel independente), decidida ANTES de
olhar o contraste (variavel resposta). E' o analogo de exigir amostra minima.

Varre muitas seeds; guarda so' aneis grandes; mede so' ali. Reporta n
incluido vs descartado para a selecao ser auditavel.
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
MIN_NOS = 15


def one(seed, k_bar, reator, steps, nnul, min_nos=MIN_NOS, W=96):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, W=W, H=W)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), 0.045)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 3.0)
    cfg.rbind = 0.045
    cfg.rbreak = 0.090
    cfg._arrays()
    cfg.k_bend = 0.15
    cfg.bond_angle = math.radians(120.0)
    cfg.k_wall = 4.0
    cfg.r_wall = 0.035
    cfg.k_bar = k_bar
    if reator:
        cm = np.ones(6)
        cm[1] = 0.0
        cfg.cons_mult = cm
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    if bi.size < 10:
        return None
    cy = cycles(u, bi, bj, cfg.N, 0.045)
    if not cy:
        return None
    # criterio CEGO: maior ciclo por numero de nos, nao por contraste
    cy.sort(key=lambda t: -t[0])
    nn, A, ef, P = cy[0]
    if nn < min_nos:
        return dict(seed=seed, nos=int(nn), incl=False, obs=float("nan"),
                    p=1.0, dentro=0)
    m_in = mask_of(u, P, cfg.N)
    nut = u.G[1::cfg.C]
    r = cells_of(u, cfg, m_in)
    if r is None:
        return dict(seed=seed, nos=int(nn), incl=False, obs=float("nan"),
                    p=1.0, dentro=0)
    ins, outs = r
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
        rr = cells_of(u, cfg, m)
        if rr is None:
            continue
        nul.append(contrast(nut, rr[0], rr[1])[0])
    p = 1.0
    if len(nul) >= 20:
        nul = np.array(nul)
        p = 2.0 * min((nul <= obs).mean(), (nul >= obs).mean())
        p = float(min(1.0, max(p, 1.0 / nul.size)))
    return dict(seed=seed, nos=int(nn), incl=True, obs=float(obs), p=p,
                dentro=int(m_in.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=900)
    ap.add_argument("--seeds", type=int, default=12)
    ap.add_argument("--nnul", type=int, default=40)
    ap.add_argument("--min_nos", type=int, default=MIN_NOS)
    a = ap.parse_args()
    print(f"SELECAO CEGA: nos >= {a.min_nos}. Criterio geometrico, nao o contraste.")
    print(f"{'reator':>6s} {'seed':>4s} {'nos':>4s} {'incl':>5s} {'dentro':>6s} "
          f"{'contraste':>9s} {'p':>6s}")
    acc = {}
    for rt in (False, True):
        vs = []
        for s in range(a.seeds):
            d = one(100 + s, 0.99, rt, a.steps, a.nnul, a.min_nos)
            if d is None:
                continue
            vs.append(d)
            print(f"{str(rt):>6s} {d['seed']:4d} {d['nos']:4d} "
                  f"{str(d['incl']):>5s} {d['dentro']:6d} "
                  f"{d['obs']:+9.4f} {d['p']:6.3f}")
            sys.stdout.flush()
        acc[rt] = vs
    print()
    for rt, vs in acc.items():
        inc = [d for d in vs if d["incl"]]
        n_all = len(vs)
        if not inc:
            print(f"reator={rt}: nenhum anel >= {a.min_nos} nos em {n_all} seeds")
            continue
        v = np.array([d["obs"] for d in inc])
        sd = v.std(ddof=1) if v.size > 1 else 0.0
        se = sd / math.sqrt(v.size) if v.size else 0.0
        sig = sum(1 for d in inc if d["p"] < 0.05)
        print(f"reator={str(rt):>5s}: incluidos {v.size}/{n_all}  "
              f"media {v.mean():+.4f}  sd {sd:.4f}  se {se:.4f}  "
              f"sig {sig}/{v.size}")
    if acc[False] and acc[True]:
        a0 = [d["obs"] for d in acc[False] if d["incl"]]
        a1 = [d["obs"] for d in acc[True] if d["incl"]]
        if len(a0) > 1 and len(a1) > 1:
            m0, m1 = np.mean(a0), np.mean(a1)
            s0 = np.std(a0, ddof=1) / math.sqrt(len(a0))
            s1 = np.std(a1, ddof=1) / math.sqrt(len(a1))
            se = math.sqrt(s0 * s0 + s1 * s1)
            t = (m1 - m0) / se if se > 0 else 0.0
            print()
            print(f"sem reator {m0:+.4f} (n={len(a0)}) vs com reator "
                  f"{m1:+.4f} (n={len(a1)})")
            print(f"diferenca {m1-m0:+.4f}  se {se:.4f}  t = {t:+.2f}")
            if abs(t) >= 2.5:
                print("SEPAROU com selecao cega por tamanho.")
            else:
                print("ainda nao separa -- selecao por tamanho nao bastou.")


if __name__ == "__main__":
    main()
