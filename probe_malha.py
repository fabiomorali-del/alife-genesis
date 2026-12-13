#!/usr/bin/env python3
"""A VALENCIA DIRECIONAL PRODUZ MALHA FECHADA?

Diagnostico de partida (probe_topologia.py, 1500 passos, seed 11):
  quimica_forte: 528 ligacoes, 41 lacos totais, mas o MAIOR componente tem
                 apenas 2 lacos e ZERO componentes tem >=3 lacos.
  membrana:      590 ligacoes, 37 lacos, maior componente com 4 lacos.

Leitura: os lacos sao TRIANGULOS ACIDENTAIS espalhados. Cada componente
pequena ganha 1 laco por acaso geometrico. Nao ha malha. Uma membrana e' uma
componente UNICA com MUITOS lacos, cercando area.

HIPOTESE
A fisica isotropica nao pode produzir malha porque a valencia nao tem direcao:
com valencia 2 e forca isotropica, o minimo de energia e' um angulo qualquer,
entao as ligacoes sao indiferentes a forma. Adicionando theta_i + torque
(alinhamento do eixo com as ligacoes) o sitio livre passa a ser o OPOSTO da
ligacao existente -> cadeia linear -> cadeia longa -> pontas proximas ->
anel fecha.

METRICA (invariante exato, sem estimador)
  max_laco_comp = maior b1 numa unica componente conexa
  b1_max_esperado(anel simples) = 1
  b1_max_esperado(malha 2D)     = O(numero de celulas)
  Se anisotropia funciona: max_laco_comp deve subir de 2-4 para >=8.

Uso:
    python3 probe_malha.py --steps 1500 --torque 0 2 8 25
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G


def contagem(bi, bj, n):
    if bi.size == 0:
        return dict(b1=0, E=0, V=0, C=0, max_laco=0, n_ge3=0, maior=0)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    verts = np.union1d(bi, bj)
    remap = -np.ones(n, dtype=np.int64)
    remap[verts] = np.arange(verts.size)
    ei = remap[bi]
    ej = remap[bj]
    g = coo_matrix((np.ones(ei.size), (ei, ej)), shape=(verts.size, verts.size))
    ncomp, lab = connected_components(g, directed=False)
    per = []
    sizes = []
    for c in range(ncomp):
        m = lab == c
        vc = int(m.sum())
        ec = int(np.sum(m[ei] & m[ej]))
        per.append(ec - vc + 1)
        sizes.append(vc)
    per = np.array(per)
    return dict(b1=int(bi.size - verts.size + ncomp), E=int(bi.size),
                V=int(verts.size), C=int(ncomp),
                max_laco=int(per.max()), n_ge3=int(np.sum(per >= 3)),
                maior=int(max(sizes)), per=per.tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--torque", type=float, nargs="+",
                    default=[0.0, 2.0, 8.0, 25.0])
    ap.add_argument("--cone", type=float, default=0.5)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    base = dict(form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045)

    print("=" * 78)
    print("VALENCIA DIRECIONAL PRODUZ MALHA FECHADA?")
    print("=" * 78)
    print(f"steps={args.steps} seed={args.seed} cos_cone={args.cone} "
          f"(angulo {np.degrees(np.arccos(args.cone)):.0f} graus)")
    print("dir=0 e' a fisica isotropica de hoje (controle).\n")
    print(f"{'torque':>8s} {'lig':>6s} {'V':>5s} {'C':>5s} {'b1':>5s} "
          f"{'max_laco':>9s} {'>=3':>4s} {'maior':>6s} {'pol':>6s}")
    out = {}
    for kt in args.torque:
        cfg = G.CosmologyConfig(seed=args.seed, **base)
        cfg.dir_valence = kt
        cfg.cos_cone = args.cone
        u = G.Universe(cfg)
        for _ in range(args.steps):
            u.step()
        bi, bj, _ = u.active_bonds()
        r = contagem(bi, bj, cfg.N)
        pol = float(np.abs(np.mean(np.exp(1j * u.theta))))
        out[str(kt)] = dict(r)
        print(f"{kt:8.1f} {r['E']:6d} {r['V']:5d} {r['C']:5d} {r['b1']:5d} "
              f"{r['max_laco']:9d} {r['n_ge3']:4d} {r['maior']:6d} {pol:6.3f}")

    print()
    print("=" * 78)
    print("VEREDITO")
    print("=" * 78)
    iso = out.get("0.0", {})
    best = max(out.items(), key=lambda kv: kv[1]["max_laco"])
    print(f"  isotropico (controle): max_laco={iso.get('max_laco', 0)}, "
          f"C={iso.get('C', 0)}, maior={iso.get('maior', 0)}")
    print(f"  melhor anisotropico:   torque={best[0]}, "
          f"max_laco={best[1]['max_laco']}, C={best[1]['C']}, "
          f"maior={best[1]['maior']}")
    print()
    if best[1]["max_laco"] >= 8 and best[1]["n_ge3"] > iso.get("n_ge3", 0):
        print("  ACEITO: anisotropia produz malha. O bloqueio 'sem membrana'")
        print("  era mesmo falta de direcao na valencia, nao falta de tamanho.")
        json.dump(out, open("relatorios/malha.json", "w"), indent=2)
        return 0
    else:
        print("  REFUTADO: anisotropia nao produz malha com estes parametros.")
        print("  max_laco mal dobra. Antes de desistir, varrer cos_cone e")
        print("  revisar se o torque esta' de fato alinhando theta (ver pol,")
        print("  que deve subir com o torque).")
        json.dump(out, open("relatorios/malha.json", "w"), indent=2)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
