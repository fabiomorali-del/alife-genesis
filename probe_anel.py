#!/usr/bin/env python3
"""ANGULO DE LIGACAO FECHA ANEL? Varredura de beta e quiralidade.

Primeira tentativa (REFUTADA, ver probe_malha.py): anisotropia com sitio livre
oposto (180 graus). Resultado: max_laco caiu de 2 para 1 e pol ficou em 0.03.
Causa mecanica: 180 graus e' cadeia RETA, que nunca fecha anel.

Correcao: sitio livre a beta de theta, com beta < 180. Um poligono regular
de lado l0 fecha se beta = angulo interno do poligono:
    beta = pi - 2*pi/n
    n=3 (triangulo) beta=60 graus ; n=6 (hexagono) beta=120 graus

Quiralidade:
  'mixed'  -> +-1 aleatorio por particula (curvatura se cancela: coil)
  'global' -> todo +1 (curvatura consistente: deve fechar anel)
  'species'-> +1 so' para lipidio (a especie que forma membrana)

METRICA (exata): max_laco numa unica componente.
  isotropico .......... 2
  uma cadeia fechada .. 1 por componente
  malha ............... >= 8
O que se procura: componente grande COM muitos lacos, ou seja
max_laco >= 3 juntamente com maior >= 20.

Uso:
    python3 probe_anel.py --steps 1500
"""
import argparse
import json
import math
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
    per, sizes = [], []
    for c in range(ncomp):
        m = lab == c
        vc = int(m.sum())
        ec = int(np.sum(m[ei] & m[ej]))
        per.append(ec - vc + 1)
        sizes.append(vc)
    per = np.array(per)
    # lacos na componente MAIOR (a que interessa: e' onde uma membrana viveria)
    big_c = int(np.argmax(sizes))
    return dict(b1=int(bi.size - verts.size + ncomp), E=int(bi.size),
                V=int(verts.size), C=int(ncomp),
                max_laco=int(per.max()), n_ge3=int(np.sum(per >= 3)),
                maior=int(max(sizes)), laco_maior=int(per[big_c]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--torque", type=float, default=8.0)
    ap.add_argument("--cone", type=float, default=-0.2)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    base = dict(form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045)

    # (rotulo, beta em graus, modo de quiralidade)
    casos = [("isotropico", None, None)]
    for n in (3, 4, 5, 6, 8, 12):
        beta = 180.0 - 360.0 / n
        casos.append((f"anel n={n}", beta, "global"))
        casos.append((f"coil n={n}", beta, "mixed"))

    print("=" * 78)
    print("ANGULO DE LIGACAO FECHA ANEL?")
    print("=" * 78)
    print(f"steps={args.steps} seed={args.seed} torque={args.torque} "
          f"cone={args.cone}\n")
    print(f"{'caso':>14s} {'beta':>6s} {'lig':>5s} {'C':>5s} {'b1':>5s} "
          f"{'max_laco':>9s} {'maior':>6s} {'laco_maior':>11s} {'pol':>6s}")
    out = {}
    for rot, beta_deg, chir_mode in casos:
        cfg = G.CosmologyConfig(seed=args.seed, **base)
        if beta_deg is None:
            cfg.dir_valence = 0.0
        else:
            cfg.dir_valence = args.torque
            cfg.bond_angle = math.radians(beta_deg)
            cfg.cos_cone = args.cone
        u = G.Universe(cfg)
        if chir_mode == "global":
            u.chir[:] = 1.0
        elif chir_mode == "species":
            u.chir[:] = np.where(u.sp == 1, 1.0, 0.0)
        for _ in range(args.steps):
            u.step()
        bi, bj, _ = u.active_bonds()
        r = contagem(bi, bj, cfg.N)
        pol = float(np.abs(np.mean(np.exp(1j * u.theta))))
        out[rot] = dict(r, beta=beta_deg, chir=chir_mode, pol=pol)
        bs = f"{beta_deg:.0f}" if beta_deg is not None else "-"
        print(f"{rot:>14s} {bs:>6s} {r['E']:5d} {r['C']:5d} {r['b1']:5d} "
              f"{r['max_laco']:9d} {r['maior']:6d} {r['laco_maior']:11d} "
              f"{pol:6.3f}")

    print()
    print("=" * 78)
    print("VEREDITO")
    print("=" * 78)
    iso = out["isotropico"]
    print(f"  isotropico: max_laco={iso['max_laco']} maior={iso['maior']} "
          f"laco_maior={iso['laco_maior']}")
    best = max((k for k in out if k != "isotropico"),
               key=lambda k: (out[k]["laco_maior"], out[k]["max_laco"]))
    b = out[best]
    print(f"  melhor:     {best}: max_laco={b['max_laco']} maior={b['maior']} "
          f"laco_maior={b['laco_maior']}")
    print()
    if b["laco_maior"] >= 3 and b["maior"] >= 20:
        print("  ACEITO: a componente grande tem estrutura ciclica. Angulo de")
        print("  ligacao e' o ingrediente que faltava para fechamento.")
    elif b["max_laco"] > iso["max_laco"]:
        print("  PARCIAL: mais lacos que o isotropico, mas nao concentrados na")
        print("  componente maior. Falta coerencia de curvatura ao longo do corpo.")
    else:
        print("  REFUTADO: nem o angulo de ligacao fecha anel. O obstaculo nao")
        print("  e' geometria de valencia; investigar persistencia de theta")
        print("  (T_bath alto gira o eixo antes de fechar) e rbind/l0.")

    json.dump(out, open("relatorios/anel.json", "w"), indent=2)
    print("\nsalvo em relatorios/anel.json")


if __name__ == "__main__":
    main()
