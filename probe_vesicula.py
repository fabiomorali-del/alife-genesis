"""REGIME DE VESICULA: uma cadeia so', longa, fechada.

POR QUE ESTE TESTE E' O CRITICO
===============================
A L41 mediu eta = sigma/F ~ 0.05 em rede de CADEIAS (C=25-46 componentes),
prevendo N_int_max ~ 20 e um teto de separacao por ciclo. Mas se a muralha for
UMA cadeia unica (C=1), entao F = E - V + 1 ~ 1 (um ciclo) e a lei eta previria
sigma ~ 0.05 -- contradizendo uma vesicula, que tem sigma > 0.5.

Ou seja: a lei da L41 faz uma predicao FALSIFICAVEL. Se conseguirmos C=1 e o
sigma ficar ~0.05, a lei vale e vesicula e' impossivel por cadeia. Se o sigma
passar de 0.3, a lei e' especifica de rede de cadeias, nao de compartimento.

E' exatamente o teste que separa "lei" de "descricao de um regime".

RECEITA PARA C=1 (gelacao de cadeia unica):
  - Ebond alto          (ligacao nao rompe)
  - rbreak muito alto   (cadeia nao quebra ao esticar)
  - n_lip alto          (acima do limiar de gelacao)
  - l_p controlado por k_bend para dar L/lp ~ 3 (L41: anel maximo ali)

METRICAS: C (componentes), L (maior cadeia), L/lp, sigma, N_int, iota
  iota = 4*pi*A/P^2  (eficiencia isoperimetrica do maior bolsao; 1=circulo)
"""
import argparse
import math
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import genesis_v1 as G
from geometria_separacao import separation, wall_mask


def isoperimetric_of_pocket(wall, sizes_lab=None):
    """iota do maior bolsao livre: 4*pi*A/P^2 (1 = circulo perfeito)."""
    from geometria_separacao import free_components
    lab, ncomp = free_components(wall)
    free = ~wall
    if ncomp == 0 or not free.any():
        return 0.0, 0
    sizes = np.bincount(lab[free], minlength=ncomp)
    if sizes.size < 2:
        return 0.0, int(sizes.size)
    # maior bolsao NAO e' o "lado de fora" no toro; pega o 2o maior
    order = np.argsort(sizes)[::-1]
    best = 0.0
    for idx in order:
        if sizes[idx] < 0.01 * free.sum():
            break
        m = (lab == idx)
        A = m.sum()
        # perimetro = celulas do bolsao adjacentes a muralha
        P = 0
        H, W = m.shape
        for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            P += int((m & np.roll(wall, (-dy, -dx), axis=(0, 1))).sum())
        if P == 0:
            continue
        iota = 4.0 * math.pi * A / (P * P)
        best = max(best, iota)
    return best, int((sizes[1:] >= 0.01 * free.sum()).sum())


def run(seed, kb, rb, n_lip, l0, beta, steps, W, Ebond=8.0):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.98, W=W, H=W)
    cfg.pop = np.array([1500 - n_lip, n_lip, 0, 0, 0, 0], dtype=np.int64)
    cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), Ebond)
    cfg.rbind = l0 * 1.2
    cfg.rbreak = rb
    cfg._arrays()
    cfg.k_bend = kb
    cfg.bond_angle = math.radians(beta)
    u = G.Universe(cfg)
    for _ in range(steps):
        try:
            u.step()
        except Exception:
            return None
        if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
            return None
    return u, cfg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    L_ = 1.0
    T = 0.050
    print("REGIME DE VESICULA: C=1 com L/lp ~ 3 (predicao da L41 em teste)")
    print(f"{'n_lip':>6s} {'k_bend':>7s} {'lp':>4s} {'C':>4s} {'L':>5s} "
          f"{'L/lp':>6s} {'sig':>7s} {'N_int':>6s} {'iota':>6s} {'tipo':>10s}")
    for n_lip, kb, rb in ((600, 0.40, 1.00), (600, 0.80, 1.00),
                          (900, 0.40, 1.00), (900, 0.80, 1.00),
                          (900, 0.40, 2.00)):
        Cs, Ls, Ss, Ns, Is = [], [], [], [], []
        lp = 2.0 * kb * 0.040 / T
        for s in range(a.seeds):
            r = run(8000 + s, kb, rb, n_lip, 0.040, 165.0, a.steps, a.grid)
            if r is None:
                continue
            u, cfg = r
            bi, bj, _ = u.active_bonds()
            if bi.size < 3:
                continue
            g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(cfg.N, cfg.N))
            _, lab = connected_components(g, directed=False)
            used = np.zeros(cfg.N, dtype=bool)
            used[bi] = True
            used[bj] = True
            C = int(np.unique(lab[used]).size)
            Lc = int(np.bincount(lab[used]).max())
            wm = wall_mask(u, a.grid, a.grid)
            sig, ncomp, sizes = separation(wm)
            iota, nint = isoperimetric_of_pocket(wm)
            Cs.append(C)
            Ls.append(Lc)
            Ss.append(sig)
            Ns.append(nint)
            Is.append(iota)
            sys.stdout.flush()
        if not Cs:
            print(f"{n_lip:6d} {kb:7.2f}  (sem dados)")
            continue
        Lc = float(np.mean(Ls))
        ratio = Lc / max(lp, 1e-9)
        sig = float(np.mean(Ss))
        tipo = ("VESICULA" if sig > 0.30 and np.mean(Ns) <= 4
                else "GEL" if np.mean(Ns) > 8 else "misto")
        print(f"{n_lip:6d} {kb:7.2f} {lp:4.0f} {np.mean(Cs):4.1f} {Lc:5.0f} "
              f"{ratio:6.1f} {sig:7.4f} {np.mean(Ns):6.1f} "
              f"{np.mean(Is):6.3f} {tipo:>10s}")
    print()
    print("L41 previu sigma ~ 0.05 para C=1. Se sigma > 0.30 aqui, a lei eta")
    print("e' especifica de rede de cadeias (gel), nao de compartimento.")
    print("iota: 1.0 = bolsao circular perfeito. 0.1 = bolsao recortado.")


if __name__ == "__main__":
    main()
