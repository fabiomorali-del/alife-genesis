"""Benchmark em grafo GRANDE sintetico com girth conhecido exatamente.

O teste com cages pequenas nao mede o caso que importa: o gargalo do Leaps in
Bounds sao grafos de ~2M vertices. Aqui gero um grafo k-regular esparso grande
cujo girth e' conhecido por construcao, e meco os dois.

Construcao: grafo bipartido de incidencia de um plano projetivo -> girth 6
conhecido. Mas para n grande e girth alto o mais simples e' um grafo aleatorio
k-regular, que tem girth ~ log_{k-1}(n) com alta probabilidade -- nao exato.

Melhor: usar a construcao de Brown/Erdos-Renyi (incidencia de plano projetivo
generalizado) cujo girth e' garantido. Ou mais direto: gerar um grafo k-regular
aleatorio e medir com os DOIS verificadores. Se concordarem, ambos estao
provavelmente certos (nao ha prova, mas e' evidencia forte).
"""
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib/leaps-in-bounds")
from scripts.certificates.graphs import girth as girth_oficial

CLI = "/home/fabio/.hermes/cache/scratch/lib/girth_cli"


def kregular(n, k, seed=0):
    """Grafo k-regular simples por emparelhamento aleatorio com correcao."""
    rng = np.random.default_rng(seed)
    for _ in range(200):
        stubs = np.repeat(np.arange(n), k)
        rng.shuffle(stubs)
        u = stubs[0::2]
        v = stubs[1::2]
        keep = u != v
        u, v = u[keep], v[keep]
        key = np.minimum(u, v).astype(np.int64) * n + np.maximum(u, v)
        _, idx = np.unique(key, return_index=True)
        u, v = u[idx], v[idx]
        d = np.bincount(np.concatenate([u, v]), minlength=n)
        if np.all(d == k) and len(u) == n * k // 2:
            return u.astype(np.int64), v.astype(np.int64)
    raise RuntimeError("nao consegui k-regular")


def roda_cli(n, u, v, g, threads=36):
    txt = "\n".join(f"{a} {b}" for a, b in zip(u.tolist(), v.tolist()))
    t0 = time.time()
    p = subprocess.run([CLI, str(n), str(g)], input=txt.encode(),
                       capture_output=True,
                       env={"OMP_NUM_THREADS": str(threads), "PATH": "/usr/bin"})
    dt = time.time() - t0
    out = p.stdout.decode().strip()
    if p.returncode != 0:
        raise RuntimeError(f"cli rc={p.returncode} {p.stderr.decode()[:200]}")
    return int(out.split()[1]), dt


def main():
    print(f"{'n':>7s} {'k':>3s} {'g_lim':>5s} {'oficial':>8s} {'t_ofic':>8s} "
          f"{'cli':>5s} {'t_cli':>8s} {'speedup':>8s}")
    for n, k in [(20000, 3), (50000, 3), (100000, 3), (50000, 4), (100000, 4)]:
        u, v = kregular(n, k, seed=n + k)
        g = 40
        t0 = time.time()
        g_of = girth_oficial(n, u, v, limit=g)
        t_of = time.time() - t0
        g_cli, t_cli = roda_cli(n, u, v, g)
        sp = t_of / t_cli if t_cli else float("inf")
        ok = (int(g_of) == g_cli)
        print(f"{n:7d} {k:3d} {g:5d} {int(g_of):8d} {t_of:8.2f} "
              f"{g_cli:5d} {t_cli:8.2f} {sp:7.2f}x  {'ok' if ok else 'DIVERGE'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
