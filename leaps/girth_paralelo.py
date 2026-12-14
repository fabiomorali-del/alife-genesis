"""girth paralelo: bit-paralelismo (como o oficial) + threads (o que falta).

O checker oficial (`scripts/certificates/graphs.py:girth`) processa 64 raizes por
palavra de 64 bits, mas e' single-thread. O gargalo do certificado cage-16-10
(2M vertices, girth 10) e' 13,6 h single-thread.

Este modulo faz o mesmo BFS bit-paralelo, mas distribui os blocos de 64 raizes
entre processos/threads. O ganho esperado e' ~n_threads, sem mudar o algoritmo
-- logo, sem o risco de degradar o caso de girth alto que derrubou o girth_cli.c.

Cuidado central: a poda `2d+1 < best` faz o BFS parar cedo quando o best global
e' pequeno. Com blocos independentes, o best de um bloco pode diferir do global.
Isso NAO invalida o resultado se tomarmos o MINIMO entre blocos: cada bloco
devolve o menor ciclo que encontrou (exato para o seu conjunto de raizes, para
as buscas que completou). Um bloco que podou cedo por ter achado best pequeno
ja' achou o ciclo pequeno -- logo o minimo global continua exato.
"""
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, "/home/fabio/.hermes/cache/scratch/lib/leaps-in-bounds")
from scripts.certificates.graphs import decode_sparse6_edges  # noqa: E402


def _prep(n, u, v):
    """CSR + tabela de vizinhos no formato do checker oficial."""
    ends = np.concatenate([u, v])
    degrees = np.bincount(ends, minlength=n)
    order = np.argsort(ends, kind="stable")
    slots = np.arange(len(ends)) - np.concatenate([[0], np.cumsum(degrees)[:-1]])[ends[order]]
    table = np.full((int(degrees.max()), n), n, dtype=np.int64)
    table[slots, ends[order]] = np.concatenate([v, u])[order]
    return table


def _girth_bloco(args):
    """BFS bit-paralelo de uma FAIXA de raizes, em janelas de 64*words.

    Cada chamada processa a faixa inteira (first..last) internamente, janela a
    janela. Devolve o menor ciclo achado na faixa.
    """
    table, n, first, last, limit = args
    words = min(8, -(-n // 64))
    width = 64 * words
    best = float("inf")
    reached = np.zeros((n + 1, words), dtype=np.uint64)
    layer = np.zeros((n + 1, words), dtype=np.uint64)
    neighbor = np.empty((n, words), dtype=np.uint64)
    ones = np.empty((n, words), dtype=np.uint64)
    twos = np.empty((n, words), dtype=np.uint64)
    both = np.empty((n, words), dtype=np.uint64)

    for w0 in range(first, min(last, n), width):
        roots = np.arange(w0, min(w0 + width, last, n))
        if not len(roots):
            continue
        if 2 * 0 + 1 >= best:
            break
        positions = roots - w0
        reached.fill(0)
        reached[roots, positions // 64] = np.left_shift(
            np.uint64(1), (positions % 64).astype(np.uint64))
        layer[:] = reached
        depth = 0
        while 2 * depth + 1 < best and 2 * depth + 1 <= limit:
            ones.fill(0)
            twos.fill(0)
            for row in table:
                np.take(layer, row, axis=0, out=neighbor)
                np.bitwise_and(ones, neighbor, out=both)
                twos |= both
                ones |= neighbor
            if np.any(np.bitwise_and(layer[:n], ones, out=both)):
                best = 2 * depth + 1
                break
            new = np.bitwise_and(ones, np.bitwise_not(reached[:n], out=both), out=ones)
            if np.any(np.bitwise_and(twos, new, out=both)):
                best = 2 * depth + 2
            if not new.any():
                break
            reached[:n] |= new
            layer[:n] = new
            depth += 1
    return best


def girth_paralelo(n, u, v, limit=float("inf"), workers=None):
    """Divide os vertices-raiz em `workers` faixas contiguas.

    Cada faixa e' UMA task, que internamente percorre suas janelas de 64*words
    raizes. Isso evita o overhead de uma task por janela (medido: com 1 task
    por janela de 64, o speedup era 0,09x mesmo em n=17600).
    """
    workers = workers or (os.cpu_count() or 1)
    table = _prep(n, u, v)
    tam = max(64, -(-n // workers))
    faixas = [(table, n, f, min(f + tam, n), limit)
              for f in range(0, n, tam)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        resultados = list(ex.map(_girth_bloco, faixas))
    return min(resultados)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True)
    ap.add_argument("--limit", type=float, default=float("inf"))
    ap.add_argument("--workers", type=int, default=None)
    a = ap.parse_args()
    data = open(a.file).read()
    n, u, v = decode_sparse6_edges(data)
    print(f"n={n} arestas={len(u)} workers={a.workers or os.cpu_count()}", flush=True)
    t0 = time.time()
    g = girth_paralelo(n, u, v, a.limit, a.workers)
    dt = time.time() - t0
    print(f"GIRTH {g}   tempo {dt:.1f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
