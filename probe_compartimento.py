#!/usr/bin/env python3
"""COMPARTIMENTO: o ciclo CERCA area e separa dentro de fora?

A L23 resolveu "existe laco?" (sim: 6 lacos numa componente de 126 nos).
Mas laco nao e' compartimento. Um anel de 6 nos e uma malha de 60 nos tem b1
parecido e funcao biologica oposta:
  anel pequeno -> apenas um ciclo no grafo
  malha grande -> CERCA AREA, e o interior pode ser diferente do exterior

DUAS MEDIDAS NOVAS (nenhuma delas e' entropia de amostra)
---------------------------------------------------------
1. AREA CERCADA (exata em 2D, via formula do laco de Schoenflies)
   Para cada ciclo fundamental do grafo, calcula a area do poligono que ele
   delimita (formula do cadarco). b1 conta lacos; a area diz se algum deles
   envolve espaco de verdade.
     A_cerca / (n_arestas * l0^2 / 4pi) ~ 1  -> ciclo compacto (anel justo)
     A_cerca grande                          -> circuito frouxo, cerca area real
   Reporta a MAIOR area cercada e a fracao da caixa que ela ocupa.

2. SEPARACAO DENTRO/FORA (o teste de compartimento de verdade)
   Escolhe o ciclo de maior area, traca seu poligono e conta quantas
   particulas de cada especie estao DENTRO do poligono. Se a composicao
   interna difere da externa, ha' um compartimento (quimica separada).
     Teste: chi2 ou TVD (distancia de variacao total) entre as duas
     distribuicoes. TVD = 0.5*sum|p_in - p_out|; 0 = mesma composicao.

CONTROLE (L18)
   Um "ciclo" de 6 nos cercando area minuscula nao conta. Exigimos
   area > 5% da caixa para considerar compartimento candidato, e reportamos
   explicitamente quantos ciclos passam desse limiar.

Uso:
    python3 probe_compartimento.py --steps 1500
"""
import argparse
import json
import math
import os

import numpy as np

import genesis_v1 as G
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, shortest_path

ESPECIES = ["solvente", "lipidio", "catalisador", "MonA", "MonB", "sensor"]


def ciclos_fundamentais(bi, bj, n):
    """Uma base de ciclos: arestas que, removidas, quebram cada laco."""
    from scipy.sparse.csgraph import minimum_spanning_tree
    verts = np.union1d(bi, bj)
    if verts.size < 3:
        return []
    remap = -np.ones(n, dtype=np.int64)
    remap[verts] = np.arange(verts.size)
    ei, ej = remap[bi], remap[bj]
    w = np.ones(ei.size)
    g = coo_matrix((w, (ei, ej)), shape=(verts.size, verts.size))
    tree = minimum_spanning_tree(g)
    # arestas do grafo que nao estao na arvore geradora = geradores dos lacos
    in_tree = set()
    tc = tree.tocoo()
    for a, b in zip(tc.row, tc.col):
        in_tree.add((min(a, b), max(a, b)))
    geradores = []
    for k in range(ei.size):
        a, b = min(ei[k], ej[k]), max(ei[k], ej[k])
        if (a, b) not in in_tree:
            geradores.append((int(ei[k]), int(ej[k])))
    return geradores, ei, ej, verts, remap, g


def area_ciclo(u, ei, ej, gi, gj, nv):
    """Area do poligono formado pelo ciclo que contem a aresta (gi,gj).

    Caminho mais curto entre gi e gj no grafo SEM essa aresta, mais a aresta
    de volta. A area vem da formula do cadarco sobre as posicoes.
    """
    L = u.cfg.L
    w = np.ones(ei.size)
    m = ~((ei == gi) & (ej == gj))
    g = coo_matrix((w[m], (ei[m], ej[m])), shape=(nv, nv))
    d, pred = shortest_path(g, directed=False, return_predecessors=True)
    if not np.isfinite(d[gi, gj]):
        return None
    # reconstroi o caminho
    path = [gj]
    cur = gj
    while cur != gi:
        cur = pred[gi, cur]
        if cur < 0:
            return None
        path.append(cur)
        if len(path) > nv + 2:
            return None
    path = path[::-1]
    # posicoes: mapeia de volta aos indices originais
    return path


def area_poligono(P, L):
    """Formula do cadarco, com imagem minima (nao ha buracos aqui)."""
    n = len(P)
    if n < 3:
        return 0.0
    s = 0.0
    for i in range(n):
        x1, y1 = P[i]
        x2, y2 = P[(i + 1) % n]
        dx = x2 - x1
        s += 0.5 * (x1 * (y2 - y1) - y1 * (x2 - x1))
    return abs(s)


def ponto_em_poligono(pt, poly):
    """Ray casting."""
    x, y = pt
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > y) != (yj > y)) and (
                x < (xj - xi) * (y - yi) / (yj - yi + 1e-30) + xi):
            inside = not inside
        j = i
    return inside


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--ebond", type=float, default=3.0)
    ap.add_argument("--rbreak", type=float, default=0.090)
    ap.add_argument("--area_min", type=float, default=0.05)
    ap.add_argument("--k_bend", type=float, default=0.0)
    ap.add_argument("--beta", type=float, default=120.0)
    ap.add_argument("--l0", type=float, default=0.0)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    cfg = G.CosmologyConfig(
        seed=args.seed, form_prob=0.85, Eact=np.zeros((6, 6)),
        rbind=0.045, Ebond=np.full((6, 6), args.ebond), rbreak=args.rbreak)
    if args.k_bend:
        cfg.k_bend = args.k_bend
        cfg.bond_angle = math.radians(args.beta)
    if args.l0:
        cfg.l0 = np.full((6, 6), args.l0)
        cfg._arrays()
    u = G.Universe(cfg)
    for _ in range(args.steps):
        u.step()
    bi, bj, _ = u.active_bonds()

    print("=" * 78)
    print("COMPARTIMENTO: o ciclo cerca area e separa dentro de fora?")
    print("=" * 78)
    print(f"steps={args.steps} seed={args.seed} Ebond={args.ebond} "
          f"rbreak={args.rbreak}")
    print(f"ligacoes={bi.size}\n")

    if bi.size == 0:
        print("sem ligacoes")
        return 1

    res = ciclos_fundamentais(bi, bj, cfg.N)
    if not res:
        print("sem ciclos")
        return 1
    geradores, ei, ej, verts, remap, g = res
    nv = verts.size
    L = cfg.L

    print(f"ciclos fundamentais (b1) = {len(geradores)}")
    areas = []
    for gi, gj in geradores:
        path = area_ciclo(u, ei, ej, gi, gj, nv)
        if path is None:
            continue
        P = u.x[verts[path]]
        # fecha com imagem minima
        Q = [P[0]]
        for k in range(1, len(P)):
            dd = P[k] - Q[-1]
            dd -= L * np.round(dd / L)
            Q.append(Q[-1] + dd)
        A = area_poligono(Q, L)
        areas.append(dict(area=A, n=len(path), poly=Q))

    if not areas:
        print("nenhum ciclo fechavel")
        return 1

    areas.sort(key=lambda d: -d["area"])
    print(f"\n{'#':>3s} {'nos':>5s} {'area':>10s} {'%caixa':>8s} "
          f"{'area/(n*l0^2)':>15s}")
    for i, a in enumerate(areas[:8]):
        frac = 100.0 * a["area"] / (L * L)
        esp = a["area"] / (a["n"] * cfg.l0[0, 0] ** 2)
        print(f"{i:3d} {a['n']:5d} {a['area']:10.5f} {frac:8.2f} {esp:15.3f}")

    maior = areas[0]
    print()
    print("=" * 78)
    print("TESTE 1: area cercada")
    print("=" * 78)
    frac = maior["area"] / (L * L)
    print(f"  maior ciclo: {maior['n']} nos, area {maior['area']:.5f} "
          f"= {100*frac:.2f}% da caixa")
    n_grandes = sum(1 for a in areas if a["area"] / (L * L) >= args.area_min)
    print(f"  ciclos com area >= {100*args.area_min:.0f}% da caixa: "
          f"{n_grandes} de {len(areas)}")
    ok1 = frac >= args.area_min
    print(f"  {'OK' if ok1 else 'FALHA'}: "
          f"{'cerca area de verdade' if ok1 else 'ciclos sao frestas, nao cercas'}")

    print()
    print("=" * 78)
    print("TESTE 2: separacao dentro/fora (composicao quimica)")
    print("=" * 78)
    poly = maior["poly"]
    # BUG CORRIGIDO: antes esta linha fazia `p = u.x[i] - c` e passava
    # `p + c - c` (que e' o proprio p, relativo) contra um poligono em
    # coordenadas ABSOLUTAS -> todo ponto caia fora e o teste reportava
    # "interior vazio" sempre. Agora o poligono e' replicado nas 9 imagens
    # periodicas e o ponto absoluto e' testado contra cada uma.
    inside = np.zeros(cfg.N, dtype=bool)
    for dx in (-L, 0.0, L):
        for dy in (-L, 0.0, L):
            sh = np.array([dx, dy])
            for i in range(cfg.N):
                if not inside[i] and ponto_em_poligono(u.x[i] + sh, poly):
                    inside[i] = True
    # contagem por especie, normalizada
    h_in = np.bincount(u.sp[inside], minlength=6).astype(float)
    h_out = np.bincount(u.sp[~inside], minlength=6).astype(float)
    n_in, n_out = h_in.sum(), h_out.sum()
    print(f"  particulas dentro = {int(n_in)} | fora = {int(n_out)}")
    if n_in > 0 and n_out > 0:
        p_in, p_out = h_in / n_in, h_out / n_out
        tvd = 0.5 * float(np.sum(np.abs(p_in - p_out)))
        print(f"\n{'especie':>14s} {'dentro':>10s} {'fora':>10s}")
        for k, nome in enumerate(ESPECIES):
            print(f"{nome:>14s} {p_in[k]:10.4f} {p_out[k]:10.4f}")
        print(f"\n  TVD(dentro, fora) = {tvd:.4f}   (0 = mesma composicao)")
        ok2 = tvd > 0.10
        print(f"  {'OK' if ok2 else 'FALHA'}: "
              f"{'composicao DIFERE = compartimento' if ok2 else 'mesma composicao'}")
    else:
        tvd, ok2 = 0.0, False
        print("  interior vazio: nao ha' compartimento a medir")

    print()
    print("=" * 78)
    print("VEREDITO")
    print("=" * 78)
    if ok1 and ok2:
        print("ACEITO: ciclo cerca area E separa composicao. Ha' compartimento.")
        print("Este e' o primeiro objeto com funcao de membrana no projeto.")
    elif ok1:
        print("PARCIAL: ha' area cercada, mas a composicao interna e' a mesma.")
        print("A estrutura cerca mas nao separa -- falta seletividade de")
        print("transporte (o lipidio teria de nao deixar passar solvente).")
    else:
        print("REFUTADO: os ciclos sao frestas topologicas, nao cercas.")
        print("b1 contava lacos que nao delimitam area util. Proximo passo:")
        print("densidade de ligacao alta o bastante para uma malha, ou")
        print("lipidio com valencia 2 e l0 menor (malha mais fina).")

    json.dump(dict(maior=dict(area=maior["area"], n=maior["n"], frac=frac),
                   n_ciclos=len(areas), n_grandes=n_grandes,
                   tvd=float(tvd) if n_in > 0 and n_out > 0 else 0.0,
                   ok_area=bool(ok1), ok_sep=bool(ok2)),
              open("relatorios/compartimento.json", "w"), indent=2)
    print("\nsalvo em relatorios/compartimento.json")
    return 0 if (ok1 and ok2) else 1


if __name__ == "__main__":
    raise SystemExit(main())
