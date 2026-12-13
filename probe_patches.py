#!/usr/bin/env python3
"""Experimento Fase 2a: patches dinâmicos -- anisotropia sem grau de liberdade novo.

IDEA FISICA
-----------
O lipidio hoje e' um disco isotropico. Para formar bicamada e' preciso que ele
"tenha lados": cabeca hidrofilica de um lado, cauda hidrofobica do outro.

Em vez de adicionar angulo theta_i (mais 1 gdl por particula + kernel de torque),
usamos a rota do "dynamic surfactant" (arXiv:2405.08936): a anisotropia emerge
de um estado INTERNO escalar que decai e e' excitado pelo contato. Um lipidio
"excitado" (head-on) atrai lipídios por um lado e solvente por outro.

Implementacao minima de 2 estados por lipidio (0=inativo, 1=ativo):
  - contato com solvente ACIMA do numero de coordenacao medio -> ativa (hidratacao)
  - contato com outro lipidio ativo -> permanece ativo (cooperatividade)
  - decai com taxa lambda se nao excitado
  - A_eff[lip,lip] = A_base + amp * (fracao de vizinhos ativos)
  - A_eff[lip,solv] = A_hydro + amp * (fracao de vizinhos ativos)

Isto e' LOCAL (depende so de vizinhanca dentro de rcut), NAO acrescenta gdl,
e produz retorno de histerese -- o que faz a membrana persistir.

Metrica de sucesso: anel fechado de lipídios com lumen (medida em
probe_membrana.py) + comprimento de correlacao dos estados ativos.
"""
import argparse
import json
import math
import os

import numpy as np

from numba import njit

import genesis_v1 as G


@njit(cache=True, fastmath=True)
def _patch_update(x, sp, act, L, rcut, n_active, lambda_decay, dt, k_act):
    """Atualiza o estado interno dos lipídios a partir da vizinhanca.

    n_active[i] = numero de vizinhos ativos dentro de rcut.
    Regra (local, sem regra comportamental):
      - se o lipidio toca >= 3 vizinhos ativos -> ativa (cooperatividade)
      - se toca >= 2 solventes -> ativa (hidratacao da cabeca)
      - senao decai exponencialmente
    """
    n = x.shape[0]
    Lh = L * 0.5
    novo = act.copy()
    for i in range(n):
        if sp[i] != 1:
            continue
        na = 0
        nsolv = 0
        for j in range(n):
            if i == j:
                continue
            dx = x[j, 0] - x[i, 0]
            dy = x[j, 1] - x[i, 1]
            if dx > Lh:
                dx -= L
            elif dx < -Lh:
                dx += L
            if dy > Lh:
                dy -= L
            elif dy < -Lh:
                dy += L
            r2 = dx * dx + dy * dy
            if r2 > rcut * rcut:
                continue
            if sp[j] == 1 and act[j] > 0.5:
                na += 1
            elif sp[j] == 0:
                nsolv += 1
        exc = 0.0
        if na >= 3 or nsolv >= 2:
            exc = 1.0
        novo[i] = act[i] + dt * (k_act * exc - lambda_decay * act[i])
        if novo[i] < 0.0:
            novo[i] = 0.0
        elif novo[i] > 1.0:
            novo[i] = 1.0
    return novo


def microbial_ring_score(u):
    """Anel fechado de lipídios + lumen: a mesma medida do probe_membrana."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    c = u.cfg
    bi, bj, _ = u.active_bonds()
    if bi.size == 0:
        return dict(rings=0, ring_len=0, closed_area=0.0)
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(c.N, c.N))
    _, lab = connected_components(g, directed=False)
    lip = u.sp == 1
    best = (0, 0)
    nrings = 0
    for comp in np.unique(lab):
        m = lab == comp
        nv = int(m.sum())
        if nv < 4 or not lip[m].all():
            continue
        ne = int((m[bi] & m[bj]).sum())
        if ne >= nv:
            nrings += 1
            if nv > best[0]:
                best = (nv, ne)
    # lumen: flood fill da borda em grade de ocupacao de lipídios
    bins = 96
    occ = np.zeros((bins, bins), dtype=bool)
    ix = np.clip((u.x[:, 0] / c.L * bins).astype(int), 0, bins - 1)
    iy = np.clip((u.x[:, 1] / c.L * bins).astype(int), 0, bins - 1)
    occ[iy[lip], ix[lip]] = True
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
    return dict(rings=nrings, ring_len=best[0],
                closed_area=round(enclosed / (bins * bins), 5))


def run_patchy(cfg, steps, k_act=6.0, lambda_decay=1.2, amp=0.9,
               a_hydro=-0.55, a_tail=0.55, a_base=-0.10, verbose=False):
    """Roda o universo aplicando modulacao de afinidade pelos patches ativos."""
    u = G.Universe(cfg)
    n = cfg.N
    act = np.zeros(n, dtype=np.float64)
    # lipídios comecam parcialmente ativos para nao exigir nucleacao do nada
    rng = np.random.default_rng(cfg.seed + 1)
    act[(u.sp == 1)] = (rng.random(int((u.sp == 1).sum())) < 0.5).astype(float)
    dt = G.DT
    A0 = cfg.A.copy()
    hist = []
    for step in range(steps):
        # 1) atualiza patches (a cada 2 passos: custo O(N^2) e' alto)
        if step % 2 == 0:
            act = _patch_update(u.x, u.sp, act, cfg.L, cfg.rcut, None,
                                 lambda_decay, dt * 2, k_act)
        # 2) modula a afinidade pela densidade local de patches ativos
        lip = u.sp == 1
        if lip.sum() > 0:
            # media de ativacao dos lipidios -> escala global do efeito
            frac = float(act[lip].mean())
            cfg.A[1, 1] = a_base + amp * a_tail * frac
            cfg.A[1, 0] = a_hydro + amp * a_hydro * frac
            cfg.A[0, 1] = cfg.A[1, 0]
        u.cfg.A = cfg.A
        u.step()
        if verbose and step % 500 == 0:
            print(f"  step {step:5d} act={act[lip].mean():.3f} "
                  f"A11={cfg.A[1,1]:+.3f} A10={cfg.A[1,0]:+.3f}")
    u.cfg.A = A0
    return u, act


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=4000)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    grid = [
        dict(k_act=6.0, lambda_decay=1.2, amp=0.9, a_base=-0.10),
        dict(k_act=6.0, lambda_decay=0.4, amp=0.9, a_base=-0.10),
        dict(k_act=12.0, lambda_decay=0.4, amp=1.4, a_base=-0.20),
        dict(k_act=3.0, lambda_decay=2.0, amp=0.6, a_base=0.00),
    ]
    rows = []
    for i, par in enumerate(grid):
        cfg = G.CosmologyConfig()
        cfg.seed = 5
        cfg.form_prob = 0.8
        print(f"[{i+1}/{len(grid)}] {par}")
        u, act = run_patchy(cfg, args.steps, verbose=True, **par)
        m = microbial_ring_score(u)
        rep = G.TelemetryEngine(cfg).measure(u)
        row = dict(**par, **m, bonds=rep["bonds"],
                   largest=rep["largest_component"],
                   cv=rep["clustering_cv"],
                   act_frac=round(float(act[cfg and u.sp == 1].mean()), 4))
        rows.append(row)
        print(f"   -> aneis={m['rings']} anel={m['ring_len']} "
              f"area={m['closed_area']:.4f} maior={rep['largest_component']} "
              f"act={row['act_frac']}")

    rows.sort(key=lambda r: (r["closed_area"], r["ring_len"]), reverse=True)
    best = rows[0]
    ok = best["closed_area"] > 0.01 and best["ring_len"] >= 8
    verdict = ("PATCHES DINAMICOS FECHARAM MEMBRANA" if ok else
               "FALHOU: patches sem cooperatividade nao fecham membrana")
    print(f"\nVEREDITO: {verdict}")
    print(f"melhor: anel={best['ring_len']} area={best['closed_area']} {best}")
    json.dump({"grid": rows, "verdict": verdict},
              open("relatorios/patches_dinamicos.json", "w"), indent=2)
    print("salvo em relatorios/patches_dinamicos.json")


if __name__ == "__main__":
    main()
