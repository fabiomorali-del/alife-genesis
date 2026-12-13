"""TECNICA NOVA: medir a membrana pelo SALTO na parede, nao pela media do volume.

Por que as metricas anteriores falharam (L30/L31: p=0.15, t=-0.65 com sd 0.48):
o contraste e' a media do interior INTEIRO. O campo e' heterogeneo na escala do
anel, entao a media de poucas celulas tem variancia ~0.5 e engole o efeito.

Assinatura fisica de membrana semipermeavel: DESCONTINUIDADE no perfil do
campo atraves da barreira. Longe da parede o campo e' suave (difusao normal);
na parede, com k_bar alto, o fluxo cai e aparece um SALTO.

Medida: para cada celula de parede, compara o nutriente do lado de dentro com
o do lado de fora, ANDANDO ao longo da normal local. Mediana do salto |d|.
Robusto: e' local (variancia baixa), e o sinal e' a propria definicao de
semipermeabilidade, nao um proxy.
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles

L = 1.0


def jump_metric(u, cfg):
    """Salto medio de nutriente atraves das celulas de parede.

    Para cada celula de parede, olha 2 celulas em cada lado ao longo de x e y
    e toma o maior salto absoluto. Mediana sobre todas as paredes.
    """
    W, H = cfg.W, cfg.H
    wall = (u.wall[:W * H] > 0).reshape(H, W)
    nut = u.G[1::cfg.C].reshape(H, W)
    if wall.sum() < 10:
        return None
    jumps = []
    ys, xs = np.nonzero(wall)
    for y, x in zip(ys, xs):
        best = 0.0
        for dy, dx in ((1, 0), (0, 1)):
            a = nut[(y - 2 * dy) % H, (x - 2 * dx) % W]
            b = nut[(y + 2 * dy) % H, (x + 2 * dx) % W]
            d = abs(float(a) - float(b))
            if d > best:
                best = d
        jumps.append(best)
    jumps = np.array(jumps)
    return dict(med=float(np.median(jumps)), p90=float(np.percentile(jumps, 90)),
                med_norm=float(np.median(jumps)) /
                max(float(nut.mean()), 1e-12),
                n=int(wall.sum()), nut_mean=float(nut.mean()))


def one(seed, k_bar, cl, steps, W=96):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, W=W, H=W)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), 0.045)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 3.0)
    cfg.rbind = 0.045
    cfg.rbreak = 0.090
    cfg._arrays()
    cfg.k_bend = 0.15
    cfg.bond_angle = math.radians(120.0)
    cfg.k_wall = 4.0
    cfg.r_wall = 0.035
    cfg.k_bar = k_bar
    cfg.wall_probe = True
    cm = np.ones(6)
    cm[1] = cl
    cfg.cons_mult = cm
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    return jump_metric(u, cfg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=900)
    ap.add_argument("--seeds", type=int, default=6)
    a = ap.parse_args()
    print("SALTO DE NUTRIENTE NA PAREDE (assinatura de semipermeabilidade)")
    print(f"{'k_bar':>6s} {'cons':>5s} {'seed':>4s} {'paredes':>8s} "
          f"{'salto_med':>10s} {'salto_norm':>11s} {'nut_med':>9s}")
    acc = {}
    for kbar in (0.0, 0.99):
        for cl in (1.0, 0.3):
            vs = []
            for s in range(a.seeds):
                d = one(400 + s, kbar, cl, a.steps)
                if d is None:
                    continue
                vs.append(d)
                print(f"{kbar:6.2f} {cl:5.1f} {400+s:4d} {d['n']:8d} "
                      f"{d['med']:10.5f} {d['med_norm']:11.4f} "
                      f"{d['nut_mean']:9.5f}")
                sys.stdout.flush()
            acc[(kbar, cl)] = vs
    print()
    print("RESUMO (media +- sd entre seeds)")
    for k, vs in acc.items():
        if not vs:
            print(f"  k_bar={k[0]:.2f} cons={k[1]:.1f}: sem dados")
            continue
        m = np.array([d["med_norm"] for d in vs])
        print(f"  k_bar={k[0]:.2f} cons={k[1]:.1f}: {m.mean():.4f} "
              f"+- {m.std(ddof=1) if m.size > 1 else 0:.4f}  (n={m.size})")
    print()
    k0 = acc.get((0.0, 1.0), [])
    k1 = acc.get((0.99, 1.0), [])
    if k0 and k1:
        m0 = np.array([d["med_norm"] for d in k0])
        m1 = np.array([d["med_norm"] for d in k1])
        d = m1.mean() - m0.mean()
        se = math.sqrt(m0.var(ddof=1) / m0.size + m1.var(ddof=1) / m1.size)
        t = d / se if se > 0 else 0.0
        print(f"k_bar 0 -> 0.99: salto normalizado {m0.mean():.4f} -> "
              f"{m1.mean():.4f}")
        print(f"  diferenca {d:+.4f}  se {se:.4f}  t = {t:+.2f}")
        if t > 2.5:
            print("ASSINATURA DE MEMBRANA: a parede produz salto de campo.")
            print("Metrica local separa o que a media de volume nao separava.")
        else:
            print("sem salto significativo: a parede nao barra o campo.")


if __name__ == "__main__":
    main()
