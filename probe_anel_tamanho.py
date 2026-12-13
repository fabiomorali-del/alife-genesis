"""DISTRIBUICAO DO TAMANHO DO ANEL -- a medida que a L34 mandou fazer.

Pergunta: o anel pequeno (5-20 nos) e' limite do motor ou da quantidade de
materia? Aumenta o numero de lipidios (valencia 2 = cadeia) mantendo N=1500 e
mede a distribuicao do maior ciclo.

Se o maior anel cresce com o numero de lipidios, o teto era MATERIA (e da'
para quebrar). Se nao cresce, ha' limite estrutural na polimerizacao.
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles


def one(seed, n_lip, steps=900, W=96, l0=0.045):
    n_sol = 1500 - n_lip - 60 - 90 - 90 - 90
    if n_sol < 50:
        return None
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, W=W, H=W)
    cfg.pop = np.array([n_sol, n_lip, 60, 90, 90, 90], dtype=np.int64)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 3.0)
    cfg.rbind = 0.045
    cfg.rbreak = 0.090
    cfg._arrays()
    cfg.k_bend = 0.15
    cfg.bond_angle = math.radians(120.0)
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    if bi.size < 10:
        return dict(n_lip=n_lip, seed=seed, lig=int(bi.size), max_nos=0,
                    n_ciclos=0, med_nos=0, maior=None)
    cy = cycles(u, bi, bj, cfg.N, l0)
    if not cy:
        return dict(n_lip=n_lip, seed=seed, lig=int(bi.size), max_nos=0,
                    n_ciclos=0, med_nos=0, maior=None)
    nos = np.array([c[0] for c in cy])
    # fracao de lipidios ligados
    lip_lig = float(((u.sp[bi] == 1) | (u.sp[bj] == 1)).mean())
    return dict(n_lip=n_lip, seed=seed, lig=int(bi.size),
                max_nos=int(nos.max()), n_ciclos=int(nos.size),
                med_nos=float(np.median(nos)), maior=int(nos.max()),
                lip_lig=lip_lig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=900)
    ap.add_argument("--seeds", type=int, default=3)
    a = ap.parse_args()
    print("DISTRIBUICAO DO TAMANHO DO ANEL vs NUMERO DE LIPIDIOS")
    print(f"{'n_lip':>6s} {'seed':>4s} {'lig':>5s} {'ciclos':>6s} "
          f"{'max_nos':>7s} {'med_nos':>7s} {'%lip_lig':>8s}")
    acc = {}
    for n_lip in (150, 300, 450, 600, 750, 900):
        vs = []
        for s in range(a.seeds):
            d = one(800 + s, n_lip, steps=a.steps)
            if d is None:
                continue
            vs.append(d)
            print(f"{n_lip:6d} {800+s:4d} {d['lig']:5d} {d['n_ciclos']:6d} "
                  f"{d['max_nos']:7d} {d['med_nos']:7.1f} "
                  f"{100*d.get('lip_lig',0):7.1f}%")
            sys.stdout.flush()
        if vs:
            acc[n_lip] = vs
    print()
    print(f"{'n_lip':>6s} {'max_nos':>8s} {'sd':>6s} {'ciclos':>7s} "
          f"{'med_nos':>8s}")
    for n_lip, vs in acc.items():
        m = np.array([d["max_nos"] for d in vs], dtype=float)
        c = np.array([d["n_ciclos"] for d in vs], dtype=float)
        mm = np.array([d["med_nos"] for d in vs], dtype=float)
        print(f"{n_lip:6d} {m.mean():8.1f} {m.std(ddof=1) if m.size>1 else 0:6.1f} "
              f"{c.mean():7.1f} {mm.mean():8.2f}")
    print()
    ks = sorted(acc)
    if len(ks) >= 3:
        m = [np.mean([d["max_nos"] for d in acc[k]]) for k in ks]
        print(f"maior anel por n_lip: {[round(x,1) for x in m]}")
        cresce = m[-1] > m[0] * 1.5
        if cresce:
            print("O ANEL CRESCE com materia: o teto era QUANTIDADE, nao")
            print("estrutura. Existe regime com anel grande o bastante para")
            print("cercar 5% da caixa (>=18 nos com l0=0.045).")
        else:
            print("O ANEL NAO CRESCE: ha' limite estrutural na polimerizacao.")
            print("Mais lipidio vira mais cadeias curtas, nao anel maior.")
            print("O teto do anel pequeno e' FISICO.")


if __name__ == "__main__":
    main()
