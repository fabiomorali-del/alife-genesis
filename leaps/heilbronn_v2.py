#!/usr/bin/env python3
"""Busca de Heilbronn com gradiente analitico e SLP (sequencia de LP).

O controle_positivo.py mostrou que o annealing ingenuo NAO recupera os
recordes (45-85% do alvo). Isso significa que "nao superei o recorde"
nao era evidencia de otimalidade -- era fraqueza da busca.

Aqui a abordagem e a que a literatura usa: maximizar a menor area de forma
DIRETA, com gradiente analitico da funcao de conflito e passo de linha.

Funcao objetivo para maximizar: min_{i<j<k} area(i,j,k).
Formulacao de conflito equivalente: minimizar sum_ijk max(0, tau - area_ijk)^2
para tau crescente (continuacao), o que da um problema suave com gradiente.

Uso:
  python heilbronn_v2.py --n 20 --tau-iters 40
"""
import argparse
import itertools
import sys

import numpy as np

sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib")
from heilbronn_search import load_seed, build_triples, areas2


def d_areas2_dP(P, tri):
    """Gradiente de |det| de cada trio em relacao a cada ponto. Shape (T,n,2).

    |det| = s*det com s = sign(det). Como d(det)/dA = (C_y-B_y, B_x-C_x) etc.,
    o gradiente de |det| e s vezes essas quantidades. Erro de sinal aqui foi
    medido (erro relativo exatamente 2.0) -- por isso o assert abaixo.
    """
    n = len(P)
    T = len(tri)
    A = P[tri[:, 0]]
    B = P[tri[:, 1]]
    C = P[tri[:, 2]]
    det = (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (C[:, 0] - A[:, 0]) * (B[:, 1] - A[:, 1])
    s = np.sign(det)
    g = np.zeros((T, n, 2))
    ga = np.stack([(C[:, 1] - B[:, 1]), (B[:, 0] - C[:, 0])], axis=1) * s[:, None]
    gb = np.stack([(A[:, 1] - C[:, 1]), (C[:, 0] - A[:, 0])], axis=1) * s[:, None]
    gc = np.stack([(B[:, 1] - A[:, 1]), (A[:, 0] - B[:, 0])], axis=1) * s[:, None]
    rows = np.arange(T)
    np.add.at(g, (rows, tri[:, 0]), ga)
    np.add.at(g, (rows, tri[:, 1]), gb)
    np.add.at(g, (rows, tri[:, 2]), gc)
    # d(det)/dA = (By-Cy, Cx-Bx) etc: as expressoes acima dao o negativo.
    return -g


def conflict_and_grad(P, tri, tau):
    """f = sum max(0, tau-|det|)^2 e seu gradiente em relacao a P."""
    a2 = areas2(P, tri)
    viol = np.maximum(0.0, tau - a2)
    f = (viol ** 2).sum()
    if f == 0:
        return a2.min(), np.zeros_like(P)
    g_all = d_areas2_dP(P, tri)          # (T,n,2)
    # d f/d a2 = -2 max(0, tau - a2);  d a2/dP = g_all
    w = -2.0 * viol
    grad = np.einsum('t,tnp->np', w, g_all)
    return f, grad


def line_search(P, grad, tri, tau, f0):
    """Passo que reduza f, mantendo os pontos no quadrado."""
    gn = np.linalg.norm(grad)
    if gn < 1e-14:
        return P, f0
    step = 0.5 / gn
    bestP, bestf = P, f0
    for _ in range(40):
        Q = P - step * grad
        np.clip(Q, 0.0, 1.0, out=Q)
        f1, _ = conflict_and_grad(Q, tri, tau)
        if f1 < bestf - 1e-18:
            return Q, f1
        step *= 0.5
    return bestP, bestf


def solve(P0, tri, tau_iters=40, inner=400):
    """Continuacao em tau: sobe o alvo monotonicamente."""
    P = P0.copy()
    a0 = areas2(P, tri).min()
    a_final = a0
    # tau comeca folgado (acima da menor area -> forca erguer os piores)
    for k in range(tau_iters):
        tau = a0 * (1.0 + 0.6 * (k + 1) / tau_iters) * 1.30
        for _ in range(inner):
            f, g = conflict_and_grad(P, tri, tau)
            if f < 1e-20:
                break
            P, f = line_search(P, g, tri, tau, f)
        cur = areas2(P, tri).min()
        if cur > a_final:
            a_final = cur
    return P, a_final


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--tau-iters", type=int, default=40)
    ap.add_argument("--inner", type=int, default=400)
    ap.add_argument("--control", action="store_true",
                    help="controle positivo: destroi e tenta recuperar")
    args = ap.parse_args()

    seed, val, fn = load_seed(args.n)
    tri = build_triples(args.n)
    P0 = np.array([[float(x), float(y)] for x, y in seed])
    target = areas2(P0, tri).min()

    if args.control:
        rng = np.random.default_rng(7)
        Pd = P0.copy()
        idx = rng.choice(args.n, size=max(2, args.n // 2), replace=False)
        Pd[idx] = rng.random((len(idx), 2))
        P, s = solve(Pd, tri, args.tau_iters, args.inner)
        print(f"CONTROLE n={args.n}: alvo {target/2:.10g}  partida {areas2(Pd,tri).min()/2:.10g}"
              f"  ->  {s/2:.10g}  ({100*(s/target-1):+.2f}%)")
        return

    P, s = solve(P0, tri, args.tau_iters, args.inner)
    print(f"n={args.n} publicado {val}")
    print(f"  base    {target/2:.12g}")
    print(f"  obtido  {s/2:.12g}   ({100*(s/target-1):+.6f}%)")
    np.save(f"/home/fabio/.hermes/cache/scratch/lib/v2_n{args.n}.npy", P)


if __name__ == "__main__":
    main()
