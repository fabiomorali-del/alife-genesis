"""Valida girth_paralelo contra o checker OFICIAL (acurácia primeiro)."""
import os
import sys
import time

sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib")
sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib/leaps-in-bounds")

from girth_paralelo import girth_paralelo
from scripts.certificates.graphs import decode_sparse6_edges, girth as girth_oficial

CAGE = "/home/fabio/.hermes/cache/scratch/lib/leaps-in-bounds/certificates/cage"
CASOS = [
    ("cage-8-5-upper-84.s6", 5), ("cage-10-5-upper-124.s6", 5),
    ("cage-13-5-upper-226.s6", 5), ("cage-16-5-upper-336.s6", 5),
    ("cage-17-5-upper-434.s6", 5), ("cage-7-6-upper-98.s6", 6),
    ("cage-10-6-upper-182.s6", 6), ("cage-4-7-upper-67.s6", 7),
    ("cage-6-7-upper-288.s6", 7), ("cage-7-7-upper-546.s6", 7),
    ("cage-13-8-upper-4290.s6", 8),
    ("cage-7-9-upper-17600.s6", 9),
]


def main():
    print(f"{'arquivo':<30s} {'n':>6s} {'g':>2s} {'ofic':>5s} {'par':>5s} "
          f"{'t_ofic':>7s} {'t_par':>7s} {'speed':>6s}  ok")
    falhas = 0
    to = tp = 0.0
    for nome, g in CASOS:
        path = os.path.join(CAGE, nome)
        if not os.path.exists(path):
            print(f"{nome:<30s} AUSENTE"); falhas += 1; continue
        n, u, v = decode_sparse6_edges(open(path).read())
        t0 = time.time(); go = girth_oficial(n, u, v, limit=g); to_ = time.time()-t0
        t0 = time.time(); gp = girth_paralelo(n, u, v, g); tp_ = time.time()-t0
        ok = (int(go) == gp)
        if not ok: falhas += 1
        to += to_; tp += tp_
        sp = to_/tp_ if tp_ > 0 else float("inf")
        print(f"{nome:<30s} {n:6d} {g:2d} {int(go):5d} {gp:5d} "
              f"{to_:7.2f} {tp_:7.2f} {sp:5.2f}x  {'PASSA' if ok else 'FALHA'}")
    print(f"\n{len(CASOS)-falhas}/{len(CASOS)} corretos | "
          f"oficial {to:.2f}s  paralelo {tp:.2f}s  speedup {to/tp:.2f}x")
    return 0 if falhas == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
