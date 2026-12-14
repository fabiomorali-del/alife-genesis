#!/usr/bin/env python3
"""Teste decisivo: a busca acha o RECORDE partindo do zero?

Se da busca aleatoria ela nunca chega perto do recorde publicado, entao
qualquer "nao melhorei o recorde" e vazio -- a busca e fraca, nao o recorde
otimo. Este e o teste que a camada3 original nao tinha.
"""
import sys
import numpy as np

sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib")
from heilbronn_search import load_seed, build_triples, areas2

TRI = None


def rand_config(n, rng):
    return rng.random((n, 2))


def grid_config(n, rng):
    """Configuracao em grade (boa heuristica conhecida para Heilbronn)."""
    k = int(np.ceil(np.sqrt(n)))
    pts = []
    for i in range(k):
        for j in range(k):
            if len(pts) < n:
                pts.append([(i + 0.5) / k, (j + 0.5) / k])
    P = np.array(pts)
    rng.shuffle(P)
    return P


def hill_climb(P, tri, iters, rng, scale0=0.25):
    """Sobe a menor area com passos gaussianos decrescentes (só aceita melhora)."""
    best = P.copy()
    bs = areas2(best, tri).min()
    scale = scale0
    for t in range(iters):
        if t % max(1, iters // 50) == 0:
            scale = max(1e-6, scale * 0.85)
        Q = best.copy()
        i = rng.integers(0, len(Q))
        Q[i] += rng.normal(0, scale, 2)
        np.clip(Q[i], 0, 1, out=Q[i])
        s = areas2(Q, tri).min()
        if s > bs:
            best, bs = Q, s
    return best, bs


def main():
    for n in (10, 16, 20):
        seed, val, _ = load_seed(n)
        tri = build_triples(n)
        target = areas2(np.array([[float(x), float(y)] for x, y in seed]), tri).min()
        rng = np.random.default_rng(99)
        print(f"n={n}  recorde publicado = {target/2:.10g}")
        for name, maker in (("aleatorio", rand_config), ("grade", grid_config)):
            P0 = maker(n, rng)
            P, s = hill_climb(P0, tri, 40000, rng)
            print(f"   {name:9s} inicio {areas2(P0,tri).min()/2:.3e} -> {s/2:.10g}"
                  f"   = {100*s/target:6.2f}% do recorde")
        print()


if __name__ == "__main__":
    main()
