"""LEI DE SATURACAO: quantos compartimentos um filamento fechado pode criar?

OBSERVACAO (L42): sigma satura (0.70 -> 0.93) enquanto N_int satura em ~25
e o nulo do caminho aleatorio SUBIU (0.185 -> 0.430). Ou seja: a vantagem da
curvatura sobre o caminho aleatorio DIMINUI com k_bend.

Hipotese alternativa a "gel e' o fim": existe um invariante de contagem.

Se a muralha e' um grafo planar de V vertices e E arestas, o numero de faces
internas (regioes que ela corta) e' o ciclo de vida de Euler:

    F = E - V + 1 + C          (C = componentes conexas)

E o numero de componentes LIVRES no toro e' limitado por F: cada regiao
interna e' um bolsao, mais a regiao externa. Entao:

    N_livre <= F + 1 = E - V + 2 + C

Para uma muralha formada por cadeias de valencia 2 (E ~ V), F fica pequeno.
Para uma MALHA (E >> V) F cresce. E' por isso que N_int satura: nossa
muralha e' feita de CADEIAS (E ~ V), nao de malha.

PREDICAO FALSIFICAVEL:
    N_int medido ~ E - V + 1     (numero de ciclos independentes)
    e a razao N_int/(E-V+1) -> 1 quando a muralha e' densa

Isso transforma "quantos compartimentos" numa quantidade COMPUTAVEL a partir
da topologia da muralha, sem simulacao. Se valer, temos uma formula propria:
o numero de compartimentos e' limitado pelo numero de ciclos independentes da
rede de ligacoes -- e nada mais.

Teste: mede E, V, C, ciclos independentes E-V+C, e compara com N_int.
"""
import argparse
import math
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import genesis_v1 as G
from geometria_separacao import separation, wall_mask
from probe_separacao_nulo import run, structure


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=700)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("LEI DE SATURACAO: N_int vs ciclos independentes da muralha")
    print("  F = E - V + C   (ciclos independentes = faces internas)")
    print()
    print(f"{'k_bend':>7s} {'rbreak':>7s} {'V':>5s} {'E':>5s} {'C':>4s} "
          f"{'F':>5s} {'N_int':>6s} {'N/F':>6s} {'sigma':>7s}")
    rows = []
    for kb, rb in ((0.00, 0.20), (0.15, 0.20), (0.40, 0.20),
                   (0.40, 0.35), (0.80, 0.35), (1.20, 0.35)):
        Vs, Es, Cs, Ns, Ss = [], [], [], [], []
        for s in range(a.seeds):
            r = run(7000 + s, kb, rb, steps=a.steps, W=a.grid)
            if r is None:
                continue
            u, cfg = r
            bi, bj, _ = u.active_bonds()
            if bi.size == 0:
                continue
            # V e C so' nos vertices que tocam ligacao
            V = int(np.union1d(bi, bj).size)
            E = int(bi.size)
            g = coo_matrix((np.ones(E), (bi, bj)), shape=(cfg.N, cfg.N))
            _, lab = connected_components(g, directed=False)
            used = np.zeros(cfg.N, dtype=bool)
            used[bi] = True
            used[bj] = True
            C = int(np.unique(lab[used]).size) if used.any() else 0
            F = E - V + C
            wm = wall_mask(u, a.grid, a.grid)
            sig, nint, big, sizes = structure(wm)
            Vs.append(V)
            Es.append(E)
            Cs.append(C)
            Ns.append(nint)
            Ss.append(sig)
            sys.stdout.flush()
        if not Vs:
            continue
        V, E, C = np.mean(Vs), np.mean(Es), np.mean(Cs)
        F = E - V + C
        N = np.mean(Ns)
        sig = np.mean(Ss)
        rows.append((kb, rb, V, E, C, F, N, sig))
        print(f"{kb:7.2f} {rb:7.2f} {V:5.0f} {E:5.0f} {C:4.0f} {F:5.0f} "
              f"{N:6.1f} {N/max(F,1e-9):6.2f} {sig:7.4f}")
    print()
    if rows:
        Fs = np.array([r[5] for r in rows])
        Ns = np.array([r[6] for r in rows])
        m = Fs > 3
        if m.sum() >= 3:
            corr = np.corrcoef(Fs[m], Ns[m])[0, 1]
            print(f"correlacao F (ciclos) x N_int = {corr:+.3f}")
            # ajuste N = a*F + b
            A = np.vstack([Fs[m], np.ones(m.sum())]).T
            coef, res, *_ = np.linalg.lstsq(A, Ns[m], rcond=None)
            print(f"ajuste N_int = {coef[0]:.2f} * F + {coef[1]:.2f}")
            if corr > 0.7:
                print("CONFIRMADO: o numero de compartimentos e' limitado pelos")
                print("ciclos independentes da muralha (lei de Euler).")
            else:
                print("NAO: N_int nao segue F neste regime.")


if __name__ == "__main__":
    main()
