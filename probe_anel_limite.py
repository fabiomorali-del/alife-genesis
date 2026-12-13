"""O QUE LIMITA O ANEL: comprimento de cadeia ou geometria?

HIPOTESE (L40): o anel nao e' limitado por curvatura nem por materia, e' por
COMPRIMENTO DE CADEIA. Uma cadeia que quebra ao esticar (rbreak) num meio denso
nunca fica longa, e um anel nao pode ser maior que a cadeia que o forma.

Mede duas colunas juntas:
  cadeia_max  = numero de sitios no maior componente conexo (caminho)
  anel_max    = numero de nos no maior ciclo

Se anel_max <= cadeia_max sempre, e anel_max cresce quando cadeia_max cresce,
entao o teto era o comprimento de cadeia -- imposto por rbreak e densidade.

Varre:
  - rbreak  (quanto a ligacao estica antes de quebrar)
  - n_lip   (densidade: menos lipidio = menos congestionamento)
  - rbind   (raio de ligacao: menor = cadeia mais fina, menos entrelacada)
"""
import argparse
import math
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import genesis_v1 as G
from probe_anel_dentro import cycles


def one(seed, beta_deg, n_lip, k_bend, l0, rbind, rbreak, steps, W):
    n_sol = 1500 - n_lip
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.95, W=W, H=W)
    cfg.pop = np.array([n_sol, n_lip, 0, 0, 0, 0], dtype=np.int64)
    cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 4.0)
    cfg.rbind = rbind
    cfg.rbreak = rbreak
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta_deg)
    u = G.Universe(cfg)
    for s in range(steps):
        try:
            u.step()
        except Exception:
            return None
        if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
            return None
    bi, bj, _ = u.active_bonds()
    if bi.size < 3:
        return dict(lig=0, cadeia=0, anel=0, n_ciclos=0)
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(cfg.N, cfg.N))
    nc, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    cadeia = int(sizes.max())
    cy = cycles(u, bi, bj, cfg.N, l0)
    nos = [c[0] for c in cy] if cy else [0]
    return dict(lig=int(bi.size), cadeia=cadeia, anel=int(max(nos)),
                n_ciclos=len(nos))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=700)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--beta", type=float, default=165.0)
    ap.add_argument("--k_bend", type=float, default=0.30)
    ap.add_argument("--l0", type=float, default=0.040)
    a = ap.parse_args()

    print("O QUE LIMITA O ANEL? cadeia vs ciclo")
    print(f"beta={a.beta} k_bend={a.k_bend} l0={a.l0} "
          f"steps={a.steps} seeds={a.seeds}")
    print()
    print(f"{'rbind':>6s} {'rbreak':>7s} {'n_lip':>6s} {'lig':>5s} "
          f"{'cadeia':>7s} {'anel':>5s} {'ciclos':>7s} {'anel/cad':>9s}")
    rows = []
    for rbind, rbreak in ((0.046, 0.080), (0.046, 0.140),
                          (0.046, 0.250), (0.035, 0.120),
                          (0.030, 0.100)):
        for n_lip in (400, 200, 100):
            vs = []
            for s in range(a.seeds):
                d = one(3000 + s, a.beta, n_lip, a.k_bend, a.l0,
                        rbind, rbreak, a.steps, 96)
                if d:
                    vs.append(d)
            if not vs:
                print(f"{rbind:6.3f} {rbreak:7.3f} {n_lip:6d}  (colapsou)")
                continue
            cad = float(np.mean([v["cadeia"] for v in vs]))
            an = float(np.mean([v["anel"] for v in vs]))
            lig = float(np.mean([v["lig"] for v in vs]))
            cic = float(np.mean([v["n_ciclos"] for v in vs]))
            rows.append((rbind, rbreak, n_lip, cad, an))
            print(f"{rbind:6.3f} {rbreak:7.3f} {n_lip:6d} {lig:5.0f} "
                  f"{cad:7.1f} {an:5.1f} {cic:7.1f} "
                  f"{an/max(cad,1e-9):9.2f}")
            sys.stdout.flush()

    print()
    print("DIAGNOSTICO")
    if rows:
        cad = np.array([r[3] for r in rows])
        an = np.array([r[4] for r in rows])
        print(f"anel_max / cadeia_max: mediana "
              f"{np.median(an/np.maximum(cad,1e-9)):.2f}")
        if cad.max() > 60 and an.max() > 30:
            print("Abriu: com cadeia longa o anel cresceu.")
        elif an.max() <= cad.max() / 3:
            print("O anel e' sempre << cadeia: NAO e' limitado pelo")
            print("comprimento. E' limitado pela PROBABILIDADE de fechar")
            print("laco, que cai com n (caminhada aleatoria).")
        else:
            print("anel ~ cadeia: o comprimento de cadeia e' o limite.")
        print(f"maior cadeia {cad.max():.0f}  maior anel {an.max():.0f}")


if __name__ == "__main__":
    main()
