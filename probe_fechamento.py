#!/usr/bin/env python3
"""L23: o que FECHA anel e' a vida da ligacao? Experimento de uma variavel.

POR QUE ESTE SCRIPT EXISTE
--------------------------
Na tentativa anterior (L22) eu liguei DUAS coisas ao mesmo tempo -- valencia
direcional E ligacao forte/duradoura -- e atribui os ciclos a primeira. O
controle isotropico mostrou que os ciclos vinham da segunda, e que a
direcionalidade ate' ATRAPALHA (maior 126 -> 65).

Agora, com fisica PURAMENTE ISOTROPICA (dir_valence=0), varro so' a forca e a
duracao da ligacao. Uma variavel por vez:

  Ebond  = profundidade do poco (barreira de quebra termica ~ exp(-Ebond/T))
  rbreak = distancia de ruptura mecanica

HIPOTESE
Fechamento de anel tem penalidade entropica: as duas pontas de uma cadeia
tem de se encontrar no espaco. Se o corpo vive mais tempo, tem mais chance de
isso acontecer. Logo: ciclos devem crescer com Ebond e com rbreak.

METRICA (exata, sem estimador)
  b1 por componente; interessa max_laco e o numero de componentes com >=3 lacos.
  Tambem VIDA MEDIA da ligacao, para verificar que o mecanismo (ligacao longa)
  esta' de fato ativo -- L18.

Uso:
    python3 probe_fechamento.py --steps 1500
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def topologia(bi, bj, n):
    if bi.size == 0:
        return dict(E=0, C=0, maior=0, max_laco=0, n_ge3=0)
    verts = np.union1d(bi, bj)
    remap = -np.ones(n, dtype=np.int64)
    remap[verts] = np.arange(verts.size)
    ei, ej = remap[bi], remap[bj]
    g = coo_matrix((np.ones(ei.size), (ei, ej)), shape=(verts.size, verts.size))
    ncomp, lab = connected_components(g, directed=False)
    per, sizes = [], []
    for c in range(ncomp):
        m = lab == c
        per.append(int(np.sum(m[ei] & m[ej])) - int(m.sum()) + 1)
        sizes.append(int(m.sum()))
    per = np.array(per)
    return dict(E=int(bi.size), C=int(ncomp), maior=int(max(sizes)),
                max_laco=int(per.max()), n_ge3=int(np.sum(per >= 3)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seeds", type=int, nargs="+", default=[11, 23, 37])
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    # (Ebond, rbreak) -- caminho progressivo numa so' direcao de cada vez
    casos = [
        (0.40, 0.038),   # default do motor
        (0.90, 0.045),   # regime 'membrana' de probe_calibra
        (1.80, 0.060),
        (3.00, 0.075),
        (3.00, 0.090),
        (6.00, 0.090),
    ]

    print("=" * 78)
    print("O QUE FECHA ANEL: forca e duracao da ligacao (fisica ISOTROPICA)")
    print("=" * 78)
    print(f"steps={args.steps} seeds={args.seeds} dir_valence=0 (sem anisotropia)")
    print("L18: a coluna 'vida' prova que a ligacao longa esta' ativa.\n")
    print(f"{'Ebond':>6s} {'rbreak':>7s} {'vida':>7s} {'passos':>7s} "
          f"{'E':>5s} {'maior':>6s} {'max_laco':>9s} {'n>=3':>5s}")

    out = []
    for eb, rb in casos:
        acc = []
        for seed in args.seeds:
            cfg = G.CosmologyConfig(
                seed=seed, form_prob=0.85, Eact=np.zeros((6, 6)),
                rbind=0.045, Ebond=np.full((6, 6), eb), rbreak=rb)
            u = G.Universe(cfg)
            for _ in range(args.steps):
                u.step()
            bi, bj, ages = u.active_bonds()
            t = topologia(bi, bj, cfg.N)
            vida = float(np.median(ages)) if ages.size else 0.0
            t["vida"] = vida
            t["passos"] = vida / G.DT
            acc.append(t)
        row = {k: float(np.mean([a[k] for a in acc]))
               for k in ("E", "maior", "max_laco", "n_ge3", "vida", "passos")}
        out.append(dict(ebond=eb, rbreak=rb, **row))
        print(f"{eb:6.2f} {rb:7.3f} {row['vida']:7.3f} {row['passos']:7.0f} "
              f"{row['E']:5.1f} {row['maior']:6.1f} {row['max_laco']:9.2f} "
              f"{row['n_ge3']:5.2f}")

    print()
    print("=" * 78)
    print("TENDENCIA")
    print("=" * 78)
    vida = [r["passos"] for r in out]
    ciclos = [r["n_ge3"] for r in out]
    lacos = [r["max_laco"] for r in out]
    maior = [r["maior"] for r in out]
    print(f"  passos de vida : {' -> '.join(f'{v:.0f}' for v in vida)}")
    print(f"  max_laco       : {' -> '.join(f'{v:.1f}' for v in lacos)}")
    print(f"  comps >=3 lacos: {' -> '.join(f'{v:.1f}' for v in ciclos)}")
    print(f"  maior comp     : {' -> '.join(f'{v:.0f}' for v in maior)}")

    # correlacao de postos: monotona?
    def spearman(a, b):
        ra = np.argsort(np.argsort(a)).astype(float)
        rb_ = np.argsort(np.argsort(b)).astype(float)
        if ra.std() == 0 or rb_.std() == 0:
            return float("nan")
        return float(np.corrcoef(ra, rb_)[0, 1])

    rho = spearman(vida, ciclos)
    rho2 = spearman(vida, lacos)
    print()
    print(f"  Spearman(vida, comps>=3 lacos) = {rho:+.3f}")
    print(f"  Spearman(vida, max_laco)       = {rho2:+.3f}")
    print()
    if rho > 0.7:
        print("ACEITO: ciclos crescem com a vida da ligacao. Fechamento de anel")
        print("e' limitado por TEMPO, nao por falta de direcao na valencia.")
        print("A valencia direcional nao resolve o problema e custa 48% do corpo.")
    else:
        print("NAO MONOTONO: a vida da ligacao sozinha nao explica os ciclos.")
        print("Investigar compactacao (Rg) e densidade de pontas.")

    json.dump(out, open("relatorios/fechamento.json", "w"), indent=2)
    print("\nsalvo em relatorios/fechamento.json")


if __name__ == "__main__":
    main()
