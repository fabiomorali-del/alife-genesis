"""VESICULA POR DENSIDADE BAIXA: a predicao que a correcao de unidades deixa.

O ERRO QUE ESTE TESTE CORRIGE
=============================
Todos os testes anteriores usavam n_lip=300-900 numa caixa 1x1 com l0=0.040.
Contorno total = 900*0.040 = 36. A caixa tem lado 1. A cadeia preenche o
espaco 36x -- e' gel por construcao, e nenhum ajuste de k_bend muda isso.

Para uma VESICULA e' preciso o oposto: UMA cadeia, comprimento comparavel ao
perimetro de um anel, em caixa esparsa.

CALCULO DA PREDICAO
===================
Anel de raio R tem contorno P = 2*pi*R e area A = pi*R^2.
Com passo l0=0.040 e N ligacoes: P = N*l0.

Para area = 10% da caixa (A=0.10): R = sqrt(0.10/pi) = 0.178
                                    P = 2*pi*0.178 = 1.121
                                    N = 1.121/0.040 = 28 ligacoes

Persistencia em ligacoes: lp/l0 = 2*k_bend/T  (correcao de unidades L42)
Para L/lp = 3 (pico de Yamakawa-Stockmayer):
    N / (2*k_bend/T) = 3   ->   k_bend = N*T/6 = 28*0.050/6 = 0.233

PREDICAO: n_lip=28..40, k_bend ~ 0.23, caixa 1x1, deve dar UM anel com
sigma > 0.10 e N_int ~ 1. Se der gel de novo, a predicao esta' errada.

Controle: mesma configuracao com k_bend=0 (sem curvatura) -- se o anel so'
aparece com curvatura, o mecanismo e' o certo.
"""
import argparse
import math
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import genesis_v1 as G
from geometria_separacao import free_components, separation, wall_mask


def isoperimetric(wall):
    lab, ncomp = free_components(wall)
    free = ~wall
    if ncomp == 0 or not free.any():
        return 0.0, 0, 0
    sizes = np.bincount(lab[free], minlength=ncomp)
    order = np.argsort(sizes)[::-1]
    tot = int(free.sum())
    lim = 0.01 * tot
    nint = int((sizes[order[1:]] >= lim).sum()) if sizes.size > 1 else 0
    best_iota = 0.0
    best_frac = 0.0
    for idx in order:
        if sizes[idx] < lim:
            break
        m = (lab == idx)
        A = int(m.sum())
        P = 0
        for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            P += int((m & np.roll(wall, (-dy, -dx), axis=(0, 1))).sum())
        if P == 0:
            continue
        iota = 4.0 * math.pi * A / (P * P)
        if iota > best_iota:
            best_iota = iota
        best_frac = max(best_frac, A / tot)
    return best_iota, nint, best_frac


def run(seed, kb, n_lip, steps, W, l0=0.040, beta=165.0,
        rbind=None, rbreak=1.0, Ebond=8.0, fp=1.0):
    if rbind is None:
        rbind = l0 * 1.2
    cfg = G.CosmologyConfig(seed=seed, form_prob=fp, W=W, H=W)
    cfg.pop = np.array([1500 - n_lip, n_lip, 0, 0, 0, 0], dtype=np.int64)
    cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), Ebond)
    cfg.rbind = rbind
    cfg.rbreak = rbreak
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
    bi, bj, _ = u.active_bonds()
    if bi.size < 3:
        return dict(C=0, L=0, sig=0.0, nint=0, iota=0.0, frac=0.0, lig=int(bi.size))
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(cfg.N, cfg.N))
    _, lab = connected_components(g, directed=False)
    used = np.zeros(cfg.N, dtype=bool)
    used[bi] = True
    used[bj] = True
    C = int(np.unique(lab[used]).size)
    Lc = int(np.bincount(lab[used]).max())
    wm = wall_mask(u, W, W)
    sig, ncomp, sizes = separation(wm)
    iota, nint, frac = isoperimetric(wm)
    return dict(C=C, L=Lc, sig=sig, nint=nint, iota=iota, frac=frac,
                lig=int(bi.size))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    T = 0.050
    l0 = 0.040
    print("VESICULA POR DENSIDADE BAIXA -- uma cadeia, caixa esparsa")
    print(f"grid={a.grid} steps={a.steps} seeds={a.seeds} l0={l0}")
    print("predicao: N~28-40, k_bend~0.23, L/lp~3 -> um anel")
    print()
    print(f"{'n_lip':>6s} {'k_bend':>7s} {'lig':>4s} {'C':>4s} {'L':>4s} "
          f"{'L/lp':>6s} {'sig':>7s} {'Nint':>5s} {'iota':>6s} {'frac':>6s}")
    for n_lip, kb in ((28, 0.23), (40, 0.23), (40, 0.00),
                      (60, 0.35), (60, 0.00), (100, 0.58)):
        Cs, Ls, Ss, Ns, Is, Fs, Gs = [], [], [], [], [], [], []
        lp_links = 2.0 * kb / T if kb > 0 else float("inf")
        for s in range(a.seeds):
            d = run(9500 + s, kb, n_lip, a.steps, a.grid, l0=l0)
            if d is None:
                continue
            Cs.append(d["C"])
            Ls.append(d["L"])
            Ss.append(d["sig"])
            Ns.append(d["nint"])
            Is.append(d["iota"])
            Fs.append(d["frac"])
            Gs.append(d["lig"])
            sys.stdout.flush()
        if not Cs:
            print(f"{n_lip:6d} {kb:7.2f}  (sem dados)")
            continue
        ratio = np.mean(Ls) / lp_links if np.isfinite(lp_links) else float("inf")
        print(f"{n_lip:6d} {kb:7.2f} {np.mean(Gs):4.0f}"
              f" {np.mean(Cs):4.1f} {np.mean(Ls):4.0f} {ratio:6.2f} "
              f"{np.mean(Ss):7.4f} {np.mean(Ns):5.1f} {np.mean(Is):6.3f} "
              f"{np.mean(Fs):6.3f}")
    print()
    print("ALVO: C ~ 1-2 (uma cadeia), sigma > 0.10, N_int <= 3, iota > 0.3")
    print("(iota ~1 = bolsao circular; frac = tamanho do maior bolsao)")


if __name__ == "__main__":
    main()
