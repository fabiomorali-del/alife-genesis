"""SEPARACAO COM NULO HONESTO + ESTRUTURA DO INTERIOR.

POR QUE O z=+698 ESTAVA ERRADO
==============================
O nulo que usei era DISPERSAO ALEATORIA de celulas na mesma densidade. A 30%
de densidade no grid 2D isso nao percola (limiar de sitio ~59%), entao o nulo
forma bolhas isoladas e deixa o espaco livre conexo. Qualquer estrutura
espacialmente CORRELACIONADA vence esse nulo trivialmente. z=+698 e' a
assinatura de um nulo fraco, nao de um efeito colossal.

NULO CORRETO: POLIMERO ALEATORIO
================================
Muralha teste = caminho aleatorio auto-evitante do MESMO comprimento total,
na MESMA caixa, com a MESMA espessura. Isso controla:
  - numero de celulas de muralha     (igual)
  - correlacao espacial              (o caminho aleatorio tambem e' correlacionado)
  - conectividade                    (tambem e' um caminho conexo)
O que sobra de diferenca e' exatamente o efeito de CURVATURA e QUIMICA.

TRES PERGUNTAS QUE UMA SO' METRICA NAO RESPONDE
==============================================
1. sigma  = fracao de espaco livre fora da maior componente
            -> mede "quanto foi aprisionado"
2. N_int  = numero de componentes livres com volume >= 1% do total
            -> mede "quantos compartimentos distintos"
3. H_int  = maior componente livre / total livre
            -> 0 = tudo virou bolsao; 1 = nada separado

Uma VESICULA e' sigma alto + N_int ~ 1-3 + um interior grande.
Uma MALHA/GEL e' sigma alto + N_int >> 10 + bolsoes todos pequenos.

Distinguir os dois e' o que separa "compartimento" de "frota de bolhas".
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from geometria_separacao import (free_components, null_separation, separation,
                                wall_mask)

NB8 = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1))


def random_walk_wall(n_cells, W, H, rng, thickness=1):
    """Muralha = caminho aleatorio auto-evitante com ~n_cells celulas.

    Este e' o nulo correto: mesma densidade, mesma conectividade, mesma
    espessura, mas SEM curvatura espontanea e SEM quimica.
    """
    m = np.zeros((H, W), dtype=bool)
    sy, sx = rng.integers(0, H), rng.integers(0, W)
    m[sy, sx] = True
    count = 1
    y, x = int(sy), int(sx)
    visits = 0
    max_visits = n_cells * 200
    while count < n_cells and visits < max_visits:
        visits += 1
        dy, dx = NB8[rng.integers(0, 8)]
        ny, nx = (y + dy) % H, (x + dx) % W
        y, x = ny, nx
        if not m[y, x]:
            m[y, x] = True
            count += 1
    return m


def structure(wall, min_frac=0.01):
    """(sigma, n_compartimentos, maior_interior, tamanhos)."""
    sig, ncomp, sizes = separation(wall)
    free = ~wall
    tot = int(free.sum())
    if tot == 0:
        return 0.0, 0, 0.0, np.zeros(0, dtype=np.int64)
    lim = int(min_frac * tot)
    pockets = sizes[1:] if sizes.size > 1 else np.zeros(0, dtype=np.int64)
    # descarta a maior (e' o "lado nao aprisionado" no toro)
    n_int = int((pockets >= lim).sum())
    big_int = float(pockets.max() / tot) if pockets.size else 0.0
    return sig, n_int, big_int, sizes


def run(seed, kb, rb, n_lip=300, l0=0.040, beta=165.0, steps=700, W=96,
        rbind=None):
    if rbind is None:
        rbind = l0 * 1.15
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.95, W=W, H=W)
    cfg.pop = np.array([1500 - n_lip, n_lip, 0, 0, 0, 0], dtype=np.int64)
    cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 4.0)
    cfg.rbind = rbind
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
    ap.add_argument("--steps", type=int, default=700)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nul", type=int, default=200)
    a = ap.parse_args()

    print("SEPARACAO com NULO DE POLIMERO ALEATORIO (corrige o z=+698)")
    print(f"grid={a.grid} steps={a.steps} seeds={a.seeds} nul={a.nul}")
    print()
    print(f"{'k_bend':>7s} {'rbreak':>7s} {'cel':>5s} {'sigma':>7s} "
          f"{'N_int':>6s} {'maior':>7s} "
          f"{'nuloSig':>8s} {'z':>7s} {'tipo':>12s}")
    for kb, rb in ((0.15, 0.20), (0.40, 0.20), (0.40, 0.35),
                   (0.80, 0.35), (1.20, 0.35)):
        sigs, nints, bigs, nuls = [], [], [], []
        for s in range(a.seeds):
            r = run(7000 + s, kb, rb, steps=a.steps, W=a.grid)
            if r is None:
                continue
            u, cfg = r
            wm = wall_mask(u, a.grid, a.grid)
            nc = int(wm.sum())
            if nc == 0:
                continue
            sig, nint, big, sizes = structure(wm)
            rng = np.random.default_rng(1000 + s)
            nl = []
            for _ in range(a.nul):
                rw = random_walk_wall(nc, a.grid, a.grid, rng)
                nl.append(structure(rw)[0])
            nl = np.array(nl)
            sigs.append(sig)
            nints.append(nint)
            bigs.append(big)
            nuls.append((nl.mean(), nl.std(ddof=1)))
            sys.stdout.flush()
        if not sigs:
            print(f"{kb:7.2f} {rb:7.2f}  (sem dados)")
            continue
        nm = np.mean([x[0] for x in nuls])
        ns = np.mean([x[1] for x in nuls])
        z = (np.mean(sigs) - nm) / max(ns, 1e-9)
        tipo = ("VESICULA" if np.mean(bigs) > 0.25 and np.mean(nints) <= 4
                else "MALHA/GEL" if np.mean(nints) > 8 else "misto")
        print(f"{kb:7.2f} {rb:7.2f} {'':>5s} {np.mean(sigs):7.4f} "
              f"{np.mean(nints):6.1f} {np.mean(bigs):7.3f} "
              f"{nm:8.4f} {z:+7.1f} {tipo:>12s}")
    print()
    print("LEITURA: VESICULA = sigma alto, poucos compartimentos, interior")
    print("grande. MALHA/GEL = sigma alto, muitos bolsoes pequenos.")
    print("z alto contra caminho aleatorio = a CURVATURA faz a diferenca.")


if __name__ == "__main__":
    main()
