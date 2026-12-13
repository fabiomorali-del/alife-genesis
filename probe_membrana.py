#!/usr/bin/env python3
"""Experimento: o motor isotropico consegue fechar membrana fechada?

Motivacao (docs/PESQUISA-EXTERNA.md sec.0): a literatura mostra que bicamada
exige anisotropia orientacional. Se isso vale para o nosso motor, entao uma
busca agressiva no espaco de parametros *isotropicos* deve falhar em produzir
um anel fechado de lipidios -- e devemos poder mostrar o numero que prova isso.

Metrica de "membrana fechada": um ciclo de lipidios ligados entre si, com
contorno fechado no toro (buracos no complemento). Medimos:
  - n_rings   : numero de componentes ciclicas so de lipidio
  - ring_len  : tamanho do maior anel
  - enclosed  : fracao de celulas VAZIAS do grid que estao cercadas pelo anel
                (proxy de lumen; calculado por flood fill a partir da borda)

Roda uma varredura de parametros e reporta o melhor resultado.
"""
import itertools
import math
import json
import sys

import numpy as np

import genesis_v1 as G


def cyclic_components(bi, bj, sp, n):
    """Componentes conexas e, entre elas, quais sao ciclicas (E >= V).
    Um anel de lipidios fechado tem E >= V dentro do componente."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    if bi.size == 0:
        return []
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    out = []
    lip = sp == 1
    for c in np.unique(lab):
        m = lab == c
        nv = int(m.sum())
        if nv < 3:
            continue
        if not lip[m].all():
            continue
        sel = m[bi] & m[bj]
        ne = int(sel.sum())
        if ne >= nv:                     # ciclico
            out.append((nv, ne))
    return out


def enclosed_fraction(x, cfg, bins=64):
    """Fracao de celulas vazias cercadas por lipidio (flood fill da borda).
    Usa so posicoes de lipidio como 'parede'."""
    lip = x[cfg_species == 1] if False else None
    return None


def membrane_score(u):
    """Score composto de 'membrana fechada' a partir do grafo de ligacoes."""
    c = u.cfg
    bi, bj, _ = u.active_bonds()
    cyc = cyclic_components(bi, bj, u.sp, c.N)
    if not cyc:
        return dict(rings=0, ring_len=0, ring_edges=0, closed_area=0.0)
    cyc.sort(reverse=True)
    rl, re = cyc[0]
    # area interna: celulas vazias nao alcancaveis pela borda, barrando o lipidio
    bins = 96
    occ = np.zeros((bins, bins), dtype=bool)
    ix = np.clip((u.x[:, 0] / c.L * bins).astype(int), 0, bins - 1)
    iy = np.clip((u.x[:, 1] / c.L * bins).astype(int), 0, bins - 1)
    occ[iy[u.sp == 1], ix[u.sp == 1]] = True
    # flood fill das celulas livres a partir da borda (4-vizinhos, toroidal)
    free = ~occ
    reach = np.zeros_like(free)
    stack = []
    for j in range(bins):
        for i in (0, bins - 1):
            if free[j, i]:
                stack.append((j, i))
            if free[i, j]:
                stack.append((i, j))
    while stack:
        a, b = stack.pop()
        if reach[a, b] or not free[a, b]:
            continue
        reach[a, b] = True
        for da, db in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            na, nb = (a + da) % bins, (b + db) % bins
            if free[na, nb] and not reach[na, nb]:
                stack.append((na, nb))
    enclosed = int((free & ~reach).sum())
    return dict(rings=len(cyc), ring_len=rl, ring_edges=re,
                closed_area=round(enclosed / (bins * bins), 5))


def run(cfg, steps=2500, warm=250):
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    return u


def main():
    grid = list(itertools.product(
        [0.003, 0.010],      # Eact lipidio-lipidio
        [-0.35, -0.60],      # A[0,1] hidrofobia
        [0.40, 0.70],        # A[1,1] cauda-cauda
        [0.028, 0.045],      # l0
    ))
    rows = []
    for eact, hydro, tail, l0 in grid:
        c = G.CosmologyConfig()
        c.A[0, 1] = hydro
        c.A[1, 1] = tail
        c.A[1, 0] = 0.04
        c.Eact[1, 1] = eact
        c.l0[1, 1] = l0
        c.l0[1, 0] = l0
        c.l0[0, 1] = l0
        c.form_prob = 0.8
        c.V[1] = 2
        c.seed = 5
        u = run(c)
        m = membrane_score(u)
        rep = G.TelemetryEngine(c).measure(u)
        row = dict(eact=eact, hydro=hydro, tail=tail, l0=l0, **m,
                   bonds=rep["bonds"], largest=rep["largest_component"],
                   cv=rep["clustering_cv"])
        rows.append(row)
        print(f"Eact={eact} hyd={hydro} tail={tail} l0={l0} -> "
              f"aneis={m['rings']} maior_anel={m['ring_len']} "
              f"area_fechada={m['closed_area']:.4f} maior={rep['largest_component']}")

    print("\n=== MELHOR POR AREA FECHADA ===")
    rows.sort(key=lambda r: (r["closed_area"], r["ring_len"]), reverse=True)
    for r in rows[:5]:
        print(f"  area={r['closed_area']:.4f} anel={r['ring_len']} "
              f"aneis={r['rings']} Eact={r['eact']} hyd={r['hydro']} "
              f"tail={r['tail']} l0={r['l0']}")
    best = rows[0]
    verdict = ("MEMBRANA FECHADA DETECTADA" if best["closed_area"] > 0.01
               and best["ring_len"] >= 8 else
               "FALHOU: nenhum anel fechado com lumen -- isotropico nao fecha membrana")
    print(f"\nVEREDITO: {verdict}")
    with open("relatorios/membrana_isotropica.json", "w") as fh:
        json.dump({"grid": rows, "verdict": verdict}, fh, indent=2)
    print("salvo em relatorios/membrana_isotropica.json")


if __name__ == "__main__":
    import os
    os.makedirs("relatorios", exist_ok=True)
    main()
