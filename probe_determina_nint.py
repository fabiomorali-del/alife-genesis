"""L55: o que determina Nint? Geometrico (n_emit) ou mecanico (g_ref)?

L54 mostrou que f_in = -0.004 + 0.00237*Nint e' a lei de escala, e que o
discriminador e' TOPOLOGIA (Nint), nao qualidade da parede (sigma0).

Falta saber se Nint e':
  (a) GEOMETRICO -- proporcional ao numero de fontes. Cada emissor cria um
      poco de campo; mais fontes, mais interiores isolados. Se for isso, Nint
      e' subproduto trivial da densidade de emissores e nao ha' mecanismo.
  (b) MECANICO -- depende do raio onde a adaptacao poe o lipidio (g_ref).
      Se for isso, Nint e' a topologia que a curvatura aceita fechar, e e'
      manipulavel por fisica.

Fatorial 3x3: n_emit {0, 50, 300} x g_ref {1.0, 1.5, 2.2}
Se Nint crescer com n_emit e NAO com g_ref -> geometrico.
Se Nint crescer com g_ref e NAO com n_emit -> mecanico.

PARALELIZADO: 36 nucleos, um processo por (celula, seed). O projeto nunca
mediu esse ganho; aqui ele e' necessario (9 celulas x 6 seeds x 3000 passos).
"""
import argparse
import itertools
import sys
import time
from multiprocessing import Pool

import numpy as np


def trabalho(arg):
    seed, ne, gref, steps, grid = arg
    # import dentro do worker: cada processo tem seu proprio estado numba
    from probe_L43_mais_campo import run
    try:
        d = run(seed, n_emit=ne, chi=2.0, adapt=True, steps=steps, W=grid,
                emit=2.5, g_ref=gref)
    except Exception as e:
        return (seed, ne, gref, None, repr(e))
    return (seed, ne, gref, d, None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nproc", type=int, default=12)
    a = ap.parse_args()

    emits = [0, 50, 300]
    grefs = [1.0, 1.5, 2.2]
    tarefas = [(9500 + s, ne, gr, a.steps, a.grid)
               for ne, gr in itertools.product(emits, grefs)
               for s in range(a.seeds)]

    print("O QUE DETERMINA Nint? geometrico (n_emit) x mecanico (g_ref)")
    print(f"grid={a.grid} steps={a.steps} seeds={a.seeds} "
          f"nproc={a.nproc} tarefas={len(tarefas)}")
    print()

    t0 = time.time()
    with Pool(a.nproc) as p:
        saida = []
        for i, r in enumerate(p.imap_unordered(trabalho, tarefas), 1):
            saida.append(r)
            if i % 6 == 0:
                el = time.time() - t0
                print(f"  [{i}/{len(tarefas)}] {el:.0f}s "
                      f"({i/el:.2f} tarefas/s)")
                sys.stdout.flush()
    el = time.time() - t0
    print(f"\ntempo total {el:.0f}s para {len(tarefas)} tarefas "
          f"({el/len(tarefas):.1f}s/tarefa)")
    print()

    # agrupa
    cel = {}
    erros = []
    for seed, ne, gr, d, err in saida:
        if d is None:
            erros.append((seed, ne, gr, err))
            continue
        cel.setdefault((ne, gr), []).append(d)
    if erros:
        print(f"{len(erros)} tarefas falharam; primeira: {erros[0][3][:80]}")
        print()

    print(f"{'n_emit':>7s} {'g_ref':>6s} {'Nint':>6s} {'sd':>5s} {'sig0':>7s} "
          f"{'R':>6s} {'f_in':>8s} {'classe':>11s}")
    tab = {}
    for ne in emits:
        for gr in grefs:
            ds = cel.get((ne, gr), [])
            if not ds:
                print(f"{ne:7d} {gr:6.1f}  (vazio)")
                continue
            ni = np.array([d["nint"] for d in ds], float)
            fi = np.array([d["fin"] for d in ds], float)
            s0 = np.array([d["sig0"] for d in ds], float)
            Rv = np.array([d["R"] for d in ds], float)
            cls = max(set(d["cls"] for d in ds),
                      key=[d["cls"] for d in ds].count)
            tab[(ne, gr)] = (ni.mean(), fi.mean(), s0.mean(), Rv.mean())
            print(f"{ne:7d} {gr:6.1f} {ni.mean():6.1f} "
                  f"{ni.std(ddof=1) if len(ni) > 1 else 0:5.1f} "
                  f"{s0.mean():7.4f} {Rv.mean():6.3f} {fi.mean():8.4f} "
                  f"{cls:>11s}")

    print()
    print("EFEITO MARGINAL de n_emit (media sobre g_ref):")
    for ne in emits:
        v = [tab[(ne, gr)][0] for gr in grefs if (ne, gr) in tab]
        if v:
            print(f"  n_emit {ne:3d}: Nint {np.mean(v):5.1f}")
    print("EFEITO MARGINAL de g_ref (media sobre n_emit):")
    for gr in grefs:
        v = [tab[(ne, gr)][0] for ne in emits if (ne, gr) in tab]
        if v:
            print(f"  g_ref {gr:4.1f}: Nint {np.mean(v):5.1f}")

    print()
    if len(tab) >= 6:
        ne_v = [np.mean([tab[(ne, gr)][0] for gr in grefs if (ne, gr) in tab])
                for ne in emits if any((ne, gr) in tab for gr in grefs)]
        gr_v = [np.mean([tab[(ne, gr)][0] for ne in emits if (ne, gr) in tab])
                for gr in grefs if any((ne, gr) in tab for ne in emits)]
        print(f"amplitude de Nint por n_emit: {max(ne_v)-min(ne_v):.1f}")
        print(f"amplitude de Nint por g_ref : {max(gr_v)-min(gr_v):.1f}")
        if max(ne_v) - min(ne_v) > 2 * max(1e-9, max(gr_v) - min(gr_v)):
            print("=> GEOMETRICO: Nint e' subproduto do numero de fontes.")
        elif max(gr_v) - min(gr_v) > 2 * max(1e-9, max(ne_v) - min(ne_v)):
            print("=> MECANICO: Nint depende do raio da adaptacao, nao das fontes.")
        else:
            print("=> MISTO ou sem efeito claro.")


if __name__ == "__main__":
    main()
