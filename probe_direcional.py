#!/usr/bin/env python3
"""VALENCIA DIRECIONAL v3 -- o que fechou ciclos (LICOES L22).

RESUMO DO QUE FOI VALIDADO
--------------------------
Tres mudancas, em ordem de importancia:

1. theta GRAVADO NA FORMACAO da ligacao (nao recomputado do grafo a cada
   passo). Os indices de ligacao mudam na compactacao, entao re-ancorar fazia
   theta girar sem parar (angulo interno medido 100 graus em vez de 60).
2. angulo de ligacao beta=120 graus com quiralidade global (chir=+1).
3. ligacao mais forte e duradoura (Ebond=3.0, rbreak=0.090), porque o corpo
   precisa viver tempo suficiente para fechar antes de desmontar.

RESULTADO (4 sementes): componente maior 57-73 nos com 2-4 lacos.
Isotropico: 26 nos, max_laco=2, zero componentes com >=3 lacos.

O QUE NAO FUNCIONOU (registrado para nao repetir)
- sitio livre em theta+pi (180 graus): cadeia reta, nunca fecha.
- torque ancorado na SOMA dos vetores de ligacao: numa cadeia os vizinhos sao
  opostos, a soma e' zero, o torque morre.
- torque com 1/gamma_rot = 100 passos contra vida de ligacao de 32 passos:
  theta nunca alinha (medido com k=20000).
- cone estreito (cos>=0.85): a taxa de ligacao e' o PRODUTO das duas fracoes
  de alinhamento; fechar o cone mata a quimica antes de criar ordem.

Uso:
    python3 probe_direcional.py --steps 1500 --seeds 11 23 37 51
"""
import argparse
import json
import math
import os

import numpy as np

import genesis_v1 as G
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def topologia(bi, bj, n):
    """b1 por componente: a metrica exata que importa."""
    if bi.size == 0:
        return dict(E=0, C=0, maior=0, max_laco=0, laco_maior=0, n_ge3=0)
    verts = np.union1d(bi, bj)
    remap = -np.ones(n, dtype=np.int64)
    remap[verts] = np.arange(verts.size)
    ei, ej = remap[bi], remap[bj]
    g = coo_matrix((np.ones(ei.size), (ei, ej)), shape=(verts.size, verts.size))
    ncomp, lab = connected_components(g, directed=False)
    per, sizes = [], []
    for c in range(ncomp):
        m = lab == c
        ec = int(np.sum(m[ei] & m[ej]))
        per.append(ec - int(m.sum()) + 1)
        sizes.append(int(m.sum()))
    per = np.array(per)
    big = int(np.argmax(sizes))
    return dict(E=int(bi.size), C=int(ncomp), maior=int(max(sizes)),
                max_laco=int(per.max()), laco_maior=int(per[big]),
                n_ge3=int(np.sum(per >= 3)))


def angulos_internos(u, bi, bj):
    """Angulo entre ligacoes sucessivas ao longo das cadeias (grau 2)."""
    L = u.cfg.L
    adj = {}
    for a, b in zip(bi, bj):
        adj.setdefault(int(a), []).append(int(b))
        adj.setdefault(int(b), []).append(int(a))
    out, seen = [], set()
    for s, nb in adj.items():
        if len(nb) != 1:
            continue
        path, prev, cur = [s], -1, s
        while True:
            nxt = [k for k in adj[cur] if k != prev]
            if not nxt:
                break
            nx = nxt[0]
            if nx in path:
                path.append(nx)
                break
            path.append(nx)
            prev, cur = cur, nx
            if len(path) > 5000:
                break
        if len(path) < 5:
            continue
        key = tuple(sorted((path[0], path[-1])))
        if key in seen:
            continue
        seen.add(key)
        for i in range(1, len(path) - 1):
            a, b, c = path[i - 1], path[i], path[i + 1]
            d1 = u.x[b] - u.x[a]
            d2 = u.x[c] - u.x[b]
            d1 -= L * np.round(d1 / L)
            d2 -= L * np.round(d2 / L)
            r1, r2 = float(np.hypot(*d1)), float(np.hypot(*d2))
            if r1 < 1e-9 or r2 < 1e-9:
                continue
            cc = float(d1 @ d2 / (r1 * r2))
            out.append(math.degrees(math.acos(max(-1.0, min(1.0, cc)))))
        if len(out) > 3000:
            break
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seeds", type=int, nargs="+", default=[11, 23, 37, 51])
    ap.add_argument("--beta", type=float, default=120.0)
    ap.add_argument("--cone", type=float, default=0.50)
    ap.add_argument("--ebond", type=float, default=3.0)
    ap.add_argument("--rbreak", type=float, default=0.090)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    print("=" * 78)
    print("VALENCIA DIRECIONAL v3 -- ciclos em componentes grandes")
    print("=" * 78)
    print(f"steps={args.steps} beta={args.beta:.0f} cone={args.cone} "
          f"Ebond={args.ebond} rbreak={args.rbreak}")
    print("Controle = fisica isotropica (dir_valence=0).\n")
    print(f"{'caso':>10s} {'seed':>5s} {'lig':>5s} {'C':>5s} {'maior':>6s} "
          f"{'max_laco':>9s} {'laco_g':>7s} {'n>=3':>5s} {'ang':>6s}")

    rows = {"iso": [], "dir": []}
    for modo, kt in (("iso", 0.0), ("dir", 1.0)):
        for seed in args.seeds:
            cfg = G.CosmologyConfig(
                seed=seed, form_prob=0.85, Eact=np.zeros((6, 6)),
                rbind=0.045, Ebond=np.full((6, 6), args.ebond),
                rbreak=args.rbreak)
            if kt > 0:
                cfg.dir_valence = kt
                cfg.bond_angle = math.radians(args.beta)
                cfg.cos_cone = args.cone
            u = G.Universe(cfg)
            if kt > 0:
                u.chir[:] = 1.0
            for _ in range(args.steps):
                u.step()
            bi, bj, _ = u.active_bonds()
            t = topologia(bi, bj, cfg.N)
            A = angulos_internos(u, bi, bj)
            am = float(A.mean()) if A.size else float("nan")
            rows[modo].append(dict(t, seed=seed, ang=am))
            print(f"{modo:>10s} {seed:5d} {t['E']:5d} {t['C']:5d} "
                  f"{t['maior']:6d} {t['max_laco']:9d} {t['laco_maior']:7d} "
                  f"{t['n_ge3']:5d} {am:6.1f}")

    print()
    print("=" * 78)
    print("COMPARACAO (media sobre as sementes)")
    print("=" * 78)
    def med(modo, campo):
        v = [r[campo] for r in rows[modo]]
        return float(np.nanmean(v))
    print(f"{'metrica':>14s} {'isotropico':>12s} {'direcional':>12s} "
          f"{'razao':>8s}")
    for campo in ("E", "maior", "max_laco", "n_ge3"):
        a, b = med("iso", campo), med("dir", campo)
        raz = (b / a) if a else float("inf")
        print(f"{campo:>14s} {a:12.2f} {b:12.2f} {raz:8.2f}")

    print()
    ok = med("dir", "n_ge3") > med("iso", "n_ge3") and med("dir", "maior") >= 20
    if ok:
        print("ACEITO: a fisica direcional produz mais ciclos que a isotropica.")
    else:
        ri = med("iso", "n_ge3")
        rd = med("dir", "n_ge3")
        if ri >= rd:
            print(f"REFUTADO: a isotropica e' IGUAL OU MELHOR ({ri:.1f} vs "
                  f"{rd:.1f} componentes com >=3 lacos).")
            print("A valencia direcional NAO e' o ingrediente dos ciclos.")
            print("O que produz ciclos aqui e' ligacao FORTE e DURADOURA")
            print("(Ebond=3.0, rbreak=0.090): o corpo vive tempo bastante para")
            print("as pontas se encontrarem. Ver LICOES L23.")
        else:
            print("NAO REPRODUZIU com folga: revisar parametros.")

    json.dump(dict(args=vars(args), iso=rows["iso"], dir=rows["dir"],
                   aceito=ok),
              open("relatorios/direcional_v3.json", "w"), indent=2)
    print("\nsalvo em relatorios/direcional_v3.json")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
