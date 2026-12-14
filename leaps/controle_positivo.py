#!/usr/bin/env python3
"""CONTROLE POSITIVO: a busca melhora quando melhoria existe?

Se ela nao consegue recuperar um alvo conhecido a partir de uma versao
degradada, entao "nao melhorou o recorde" nao significa nada -- o otimizador
e que e fraco. Isso e o controle que faltou na camada3_busca.py.
"""
import sys
import numpy as np

sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib")
from heilbronn_search import load_seed, build_triples, areas2, score, anneal, polish

TESTS = [10, 11, 12, 16]

print("CONTROLE POSITIVO da busca de Heilbronn")
print("Para cada n: parte do recorde, DESTROI com ruido, e mede se a busca")
print("volta ao alvo. Se nao volta, a busca nao presta para este problema.")
print()
print(f"{'n':>3s} {'alvo':>14s} {'apos ruido':>14s} {'apos busca':>14s} {'recuperou?':>12s}  {'gap rel':>10s}")

for n in TESTS:
    seed, val, fn = load_seed(n)
    if seed is None:
        continue
    tri = build_triples(n)
    P0 = np.array([[float(x), float(y)] for x, y in seed])
    target = score(P0, tri)

    rng = np.random.default_rng(1234 + n)
    # ruido FORTE: embaralha posicoes de metade dos pontos
    Pd = P0.copy()
    idx = rng.choice(n, size=max(2, n // 2), replace=False)
    Pd[idx] = rng.random((len(idx), 2))
    start = score(Pd, tri)

    P, s = polish(Pd.copy(), tri)
    P2, s2 = anneal(P, tri, 60000, rng, t0=0.05, scale=0.06)
    best = max(s, s2)

    rec = "SIM" if best >= target * 0.999 else "NAO"
    gap = 100 * (best / target - 1)
    print(f"{n:>3d} {target/2:>14.10g} {start/2:>14.10g} {best/2:>14.10g} {rec:>12s}  {gap:>+9.2f}%")
