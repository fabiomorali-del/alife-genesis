"""Valida o girth_cli (C) contra o checker OFICIAL do Leaps in Bounds.

Regra: um verificador rapido e errado e' pior que um lento e correto. Este
teste exige que os DOIS concordem em todos os casos antes de qualquer
alegacao de ganho de velocidade.
"""
import os
import subprocess
import sys
import time

sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib/leaps-in-bounds")
from scripts.certificates.graphs import decode_sparse6_edges, girth as girth_oficial

LIB = "/home/fabio/.hermes/cache/scratch/lib"
CAGE = os.path.join(LIB, "leaps-in-bounds/certificates/cage")
CLI = os.path.join(LIB, "girth_cli")

CASOS = [
    ("cage-8-5-upper-84.s6", 8, 5, 84),
    ("cage-9-5-upper-98.s6", 9, 5, 98),
    ("cage-10-5-upper-124.s6", 10, 5, 124),
    ("cage-11-5-upper-154.s6", 11, 5, 154),
    ("cage-12-5-upper-203.s6", 12, 5, 203),
    ("cage-13-5-upper-226.s6", 13, 5, 226),
    ("cage-14-5-upper-280.s6", 14, 5, 280),
    ("cage-15-5-upper-308.s6", 15, 5, 308),
    ("cage-16-5-upper-336.s6", 16, 5, 336),
    ("cage-17-5-upper-434.s6", 17, 5, 434),
    ("cage-7-6-upper-98.s6", 7, 6, 98),
    ("cage-8-6-upper-114.s6", 8, 6, 114),
    ("cage-10-6-upper-182.s6", 10, 6, 182),
    ("cage-4-7-upper-67.s6", 4, 7, 67),
    ("cage-5-7-upper-152.s6", 5, 7, 152),
    ("cage-6-7-upper-288.s6", 6, 7, 288),
    ("cage-7-7-upper-546.s6", 7, 7, 546),
    ("cage-13-8-upper-4290.s6", 13, 8, 4290),
]


def roda_cli(n, u, v, g):
    txt = "\n".join(f"{a} {b}" for a, b in zip(u.tolist(), v.tolist()))
    t0 = time.time()
    p = subprocess.run([CLI, str(n), str(g)], input=txt.encode(),
                       capture_output=True)
    dt = time.time() - t0
    out = p.stdout.decode().strip()
    if p.returncode != 0 or not out.startswith("GIRTH"):
        raise RuntimeError(f"cli falhou rc={p.returncode}: {p.stderr.decode()[:200]}")
    return int(out.split()[1]), dt


def main():
    if not os.path.exists(CLI):
        print("compile primeiro: gcc -O3 -march=native -o girth_cli girth_cli.c")
        return 2
    hdr = (f"{'arquivo':<30s} {'n':>6s} {'g':>2s} {'grau':>4s} "
           f"{'ofic':>5s} {'cli':>5s} {'t_ofic':>7s} {'t_cli':>7s} {'speed':>7s}  ok")
    print(hdr)
    print("-" * len(hdr))
    falhas = 0
    tot_of = tot_cli = 0.0
    for nome, k, g, n_esp in CASOS:
        path = os.path.join(CAGE, nome)
        if not os.path.exists(path):
            print(f"{nome:<30s}  AUSENTE")
            falhas += 1
            continue
        with open(path) as f:
            data = f.readline()
        n, u, v = decode_sparse6_edges(data)
        deg = sorted(set((u.tolist() + v.tolist()).count) if False else [])
        # regularidade
        import numpy as np
        degs = np.bincount(np.concatenate([u, v]), minlength=n)
        grau_ok = bool(np.all(degs == k))
        n_ok = (n == n_esp)

        t0 = time.time()
        g_of = girth_oficial(n, u, v, limit=g)
        t_of = time.time() - t0

        g_cli, t_cli = roda_cli(n, u, v, g)

        ok = n_ok and grau_ok and int(g_of) == g_cli and g_cli == g
        if not ok:
            falhas += 1
        tot_of += t_of
        tot_cli += t_cli
        sp = (t_of / t_cli) if t_cli > 0 else float("inf")
        print(f"{nome:<30s} {n:6d} {g:2d} {'ok' if grau_ok else 'RUIM':>4s} "
              f"{int(g_of):5d} {g_cli:5d} {t_of:7.2f} {t_cli:7.2f} {sp:6.1f}x  "
              f"{'PASSA' if ok else 'FALHA'}")

    print(f"\n{len(CASOS)-falhas}/{len(CASOS)} casos corretos")
    print(f"total: oficial {tot_of:.2f}s   cli {tot_cli:.2f}s   "
          f"speedup {tot_of/tot_cli:.1f}x")
    return 0 if falhas == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
