#!/usr/bin/env python3
"""Busca de configuracoes para o problema de Heilbronn no quadrado.

Estrategia em duas escalas:
  - busca/polimento em float (rapido, permite 10^5-10^6 avaliacoes)
  - certificacao final em aritmetica racional exata pelo checker oficial

Metrica: menor area de triangulo (o quadrado tem area 1, entao area =
|det|/2). Usa vetorizacao numpy dos pares.

Uso:
  python heilbronn_search.py --n 20 --iters 200000 --seed-from-cert
  python heilbronn_search.py --n 20 --polish
"""
import argparse
import glob
import itertools
import os
import re
import sys
from fractions import Fraction

import numpy as np

LIB = "/home/fabio/.hermes/cache/scratch/lib/leaps-in-bounds"
CERT_DIR = os.path.join(LIB, "certificates")


# ------------------------------------------------------------ leitura de sementes
def _to_fraction(s):
    s = s.strip()
    m = re.fullmatch(r"\\frac\{([^{}]+)\}\{([^{}]+)\}", s)
    if m:
        return Fraction(int(m.group(1)), int(m.group(2)))
    if "/" in s:
        a, b = s.split("/")
        return Fraction(int(a), int(b))
    return Fraction(s)


def load_seed(n, region="square"):
    import yaml
    d = os.path.join(CERT_DIR, f"heilbronn-{region}")
    for path in sorted(glob.glob(os.path.join(d, f"heilbronn-{region}-{n}-lower-*.yml"))):
        doc = yaml.safe_load(open(path))
        pts, ok = [], True
        for line in doc["witness"]["data"].strip().splitlines():
            line = line.strip()
            if not line:
                continue
            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 2:
                ok = False
                break
            try:
                pts.append((_to_fraction(parts[0]), _to_fraction(parts[1])))
            except Exception:
                ok = False
                break
        if ok and len(pts) == n:
            return pts, str(doc["value"]), os.path.basename(path)
    return None, None, None


# ------------------------------------------------------------ metrica vetorizada
def build_triples(n):
    """Indices dos trios (i<j<k)."""
    return np.array(list(itertools.combinations(range(n), 3)), dtype=np.int32)


def areas2(P, triples):
    """Area dobrada de todos os trios, vetorizado. P shape (n,2)."""
    A = P[triples[:, 0]]
    B = P[triples[:, 1]]
    C = P[triples[:, 2]]
    det = (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (C[:, 0] - A[:, 0]) * (B[:, 1] - A[:, 1])
    return np.abs(det)


def min_area_F(P, triples):
    return Fraction(float(areas2(P, triples).min())) if False else None


def min_area2_exact(P_frac, triples):
    """Menor area dobrada em aritmetica exata, com poda por float."""
    Pf = np.array([[float(x), float(y)] for x, y in P_frac])
    a2f = areas2(Pf, triples)
    thr = np.sort(a2f)[: max(1, min(200, len(a2f)))]
    best = None
    # candidatos: os trios com menor area em float (a ordem exata pode diferir
    # ligeiramente, entao testa uma folga generosa e tambem tudo se n pequeno)
    lim = thr[-1] * 1.5 + 1e-12
    cand = np.where(a2f <= lim)[0]
    if len(cand) > 5000:
        cand = cand[np.argsort(a2f[cand])[:5000]]
    for idx in cand:
        i, j, k = triples[idx]
        x1, y1 = P_frac[i]
        x2, y2 = P_frac[j]
        x3, y3 = P_frac[k]
        det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        if det < 0:
            det = -det
        if best is None or det < best:
            best = det
    return best


# ------------------------------------------------------------ busca local (float)
def score(P, triples):
    return areas2(P, triples).min()


def perturb(P, rng, scale):
    Q = P.copy()
    n = len(Q)
    k = rng.integers(1, max(2, n // 6 + 2))
    idx = rng.choice(n, size=k, replace=False)
    Q[idx] += rng.normal(0, scale, size=(k, 2))
    np.clip(Q, 0.0, 1.0, out=Q)
    return Q


def anneal(P0, triples, iters, rng, t0=0.02, t1=1e-6, scale=0.02):
    P = P0.copy()
    cur = score(P, triples)
    best, bestP = cur, P.copy()
    for t in range(iters):
        temp = t0 * (t1 / t0) ** (t / max(1, iters - 1))
        Q = perturb(P, rng, scale)
        s = score(Q, triples)
        if s >= cur or rng.random() < np.exp((s - cur) / max(temp, 1e-12)):
            P, cur = Q, s
            if s > best:
                best, bestP = s, Q.copy()
    return bestP, best


# ------------------------------------------------------------ polimento (ties)
def polish(P, triples, tight_k=30):
    """Empurra os pontos dos pares mais apertados para abrir a folga.

    Resolve por minimos quadrados linearizado: queremos aumentar a area dos
    trios que hoje estao no minimo.
    """
    Pf = np.array(P, dtype=float)
    a2 = areas2(Pf, triples)
    idx = np.argsort(a2)[:tight_k]
    # gradiente numerico da soma das areas dos mais apertados
    eps = 1e-7
    g = np.zeros_like(Pf)
    for _ in range(1):
        for i in range(len(Pf)):
            for d in range(2):
                Q = Pf.copy()
                Q[i, d] += eps
                g[i, d] = (areas2(Q, triples)[idx].sum() - a2[idx].sum()) / eps
    gn = np.linalg.norm(g)
    if gn < 1e-15:
        return Pf, score(Pf, triples)
    for step in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5):
        Q = Pf + step * g / gn
        np.clip(Q, 0.0, 1.0, out=Q)
        if score(Q, triples) > score(Pf, triples):
            return Q, score(Q, triples)
    return Pf, score(Pf, triples)


# ------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--iters", type=int, default=100000)
    ap.add_argument("--restarts", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--show", action="store_true")
    args = ap.parse_args()

    seed, value, fname = load_seed(args.n)
    if seed is None:
        print(f"sem semente para n={args.n}")
        return 1
    triples = build_triples(args.n)
    P0 = np.array([[float(x), float(y)] for x, y in seed])

    base = score(P0, triples)
    print(f"n={args.n} semente={fname}")
    print(f"publicado   : {value}")
    print(f"area base   : {base/2:.12g}  (area dobrada {base:.12g})")

    rng = np.random.default_rng(args.seed)
    bestP, best = P0.copy(), base

    # 1) polimento direto dos ties
    P, s = polish(P0.copy(), triples)
    if s > best:
        bestP, best = P, s
    print(f"pos polimento: {best/2:.12g}  ganho {100*(best/base-1):+.4f}%")

    # 2) recozimento com reinicios
    for r in range(args.restarts):
        P, s = anneal(bestP.copy(), triples, args.iters, rng)
        if s > best:
            bestP, best = P, s
        print(f"  restart {r+1}/{args.restarts}: {s/2:.12g}  melhor={best/2:.12g}")

    print(f"\nMELHOR: {best/2:.12g}   publicado: {value}   ganho {100*(best/base-1):+.6f}%")
    if args.show:
        np.set_printoptions(precision=17, suppress=False)
        print(bestP)
    np.save(f"/home/fabio/.hermes/cache/scratch/lib/best_n{args.n}.npy", bestP)
    return 0


if __name__ == "__main__":
    sys.exit(main())
