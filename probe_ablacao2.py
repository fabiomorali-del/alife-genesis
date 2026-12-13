#!/usr/bin/env python3
"""H2 v2: a perturbacao VIAJA PELA REDE? Dano por distancia no grafo.

POR QUE A v1 FALHOU
-------------------
v1 mediu dano GLOBAL: forcando uma particula conectada deu 0.176 e uma isolada
deu 0.157, R = 1.12. Mas 0.17 numa caixa de L=1.0 significa que o universo
inteiro divergiu nos DOIS casos. O caos amplifica a menor diferenca ate' saturar
a metrica, apagando o sinal que se queria medir.

A METRICA CERTA: DANO POR DISTANCIA NO GRAFO DE LIGACOES
---------------------------------------------------------
Se a estrutura conduz a perturbacao, o dano deve DECAIR com a distancia no grafo
de ligacoes a partir da particula forcada -- e, crucialmente, deve ser MAIOR
para particulas ligadas do que para particulas DESLIGADAS que estao na mesma
faixa de distancia espacial.

Isso separa dois canais que a v1 confundiu:
    canal 1: propagacao mecanica pela rede de ligacoes (o que nos interessa)
    canal 2: difusao generica pelo fluido (presente sempre)

O CONTROLE ESPACIAL E A CHAVE
-----------------------------
Comparar "dano a distancia de grafo 1" com "dano de nao-ligados proximos"
remove o efeito de vizinhanca pura. O que sobrevive e' transmissao pela rede.

    R_d = dano(no grafo, distancia d) / dano(nao-ligado, mesma faixa espacial)

    R_1 > 1.5  => a ligacao carrega informacao que a proximidade sozinha nao

Uso:
    python3 probe_ablacao2.py --steps 300 --delta 0.02
"""
import argparse
import json
import os
from collections import deque

import numpy as np

import genesis_v1 as G


def adjacency(u):
    bi, bj, _ = u.active_bonds()
    n = u.cfg.N
    adj = [[] for _ in range(n)]
    for a, b in zip(bi.tolist(), bj.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    return adj, bi, bj


def bfs_dist(adj, src, maxd=6):
    n = len(adj)
    d = np.full(n, -1, dtype=np.int64)
    d[src] = 0
    q = deque([src])
    while q:
        v = q.popleft()
        if d[v] >= maxd:
            continue
        for w in adj[v]:
            if d[w] < 0:
                d[w] = d[v] + 1
                q.append(w)
    return d


def run(cfg, burn, steps, force_idx=None, traj=None, sample=10):
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    frames = []
    for t in range(steps):
        u.step()
        if force_idx is not None and traj is not None and t < len(traj):
            prev = u.x[force_idx].copy()
            u.x[force_idx] = traj[t]
            u.v[force_idx] = (traj[t] - prev) / max(1e-9, G.DT)
        if t % sample == 0:
            frames.append(u.x.copy())
    return u, np.array(frames)


def traj_of(cfg, burn, steps, idx):
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    tr = np.empty((steps, 2))
    for t in range(steps):
        u.step()
        tr[t] = u.x[idx]
    return tr


def pick_connected(cfg, burn):
    """Particula no nucleo do maior componente (mais vizinhos no grafo)."""
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    adj, _, _ = adjacency(u)
    deg = np.array([len(a) for a in adj])
    if deg.max() < 2:
        return None, u
    # entre as de maior grau, a que estiver mais longe da borda da caixa
    cands = np.nonzero(deg == deg.max())[0]
    score = -np.linalg.norm(u.x[cands] - 0.5, axis=1)
    return int(cands[np.argmax(score)]), u


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=300)
    ap.add_argument("--burn", type=int, default=800)
    ap.add_argument("--delta", type=float, default=0.02)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)
    cfg = G.CosmologyConfig(seed=args.seed)

    print("=" * 78)
    print("A PERTURBACAO VIAJA PELA REDE DE LIGACOES?")
    print("=" * 78)
    print(f"delta={args.delta} steps={args.steps} burn={args.burn}")

    idx, u0 = pick_connected(cfg, args.burn)
    if idx is None:
        print("sem componente grande: nada a testar")
        return
    adj, bi, bj = adjacency(u0)
    gdist = bfs_dist(adj, idx, maxd=5)
    deg = len(adj[idx])
    print(f"alvo idx={idx} grau={deg}  alcancaveis: " +
          " ".join(f"d{d}={int((gdist == d).sum())}" for d in range(6)))

    tr = traj_of(cfg, args.burn, args.steps, idx)
    base_u, base_f = run(cfg, args.steps, args.burn)
    ab_u, ab_f = run(cfg, args.steps, args.burn, force_idx=idx,
                     traj=(tr + args.delta) % 1.0)

    # dano por particula, mediana sobre frames (mediana resiste a outliers
    # de particulas que atravessaram a borda)
    diff = base_f - ab_f
    diff = diff - np.round(diff)          # minimum image, L=1
    dmag = np.linalg.norm(diff, axis=2)   # (frames, N)
    dmed = np.median(dmag, axis=0)
    dmed[idx] = np.nan

    print()
    print("-" * 78)
    print("DANO POR DISTANCIA NO GRAFO DE LIGACOES")
    print("-" * 78)
    rows = {}
    for d in range(0, 6):
        m = gdist == d
        m[idx] = False
        if m.sum() == 0:
            continue
        rows[d] = dict(n=int(m.sum()), damage=float(np.nanmean(dmed[m])))
        print(f"  distancia {d}: n={int(m.sum()):4d}  dano medio={rows[d]['damage']:.6f}")

    # controle: particulas nao ligadas ao alvo, mesma faixa espacial
    far = (gdist < 0)
    if far.sum() > 50:
        base = float(np.nanmean(dmed[far]))
        print(f"  NAO-LIGADAS (controle): n={int(far.sum())}  dano={base:.6f}")
        print()
        print("-" * 78)
        print("RAZAO CONTRA O CONTROLE (quanto a ligacao acrescenta)")
        print("-" * 78)
        for d in sorted(rows):
            if d == 0:
                continue
            R = rows[d]["damage"] / base if base > 1e-12 else float("inf")
            rows[d]["ratio"] = R
            flag = " <== REDE CONDUZ" if R > 1.5 else ""
            print(f"  d={d}: R={R:.2f}{flag}")
        rows["control"] = base

    json.dump(rows, open("relatorios/ablacao2.json", "w"), indent=2)
    print("\nsalvo em relatorios/ablacao2.json")


if __name__ == "__main__":
    main()
