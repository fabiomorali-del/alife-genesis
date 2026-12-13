"""CURVATURA ESPONTANEA, TESTE ISOLADO.

A L39 testou beta no universo misto e a variancia foi enorme (46, 9, 27).
Suspeita: no universo misto os ciclos detectados sao lacos acidentais da rede
ramificada (catalisador V=3, monomeros V=2), nao o anel da cadeia lipidica.

Aqui o mecanismo e' ISOLADO (mesma disciplina do teste unitario do torque):
  - so' lipidio pode ligar (V=[0,2,0,0,0,0])
  - o resto e' solvente inerte
  - entao todo ciclo e' cadeia lipidica pura

Com isso a predicao geometrica pode ser testada limpa:
  n = 360 / (180 - beta)

Tres testes:
  1. n medido ~ 360/(180-beta)      correlacao previsto x medido
  2. variancia do n BAIXA           sd/med < 0.3
  3. n invariante a n_lip           (oposto da L37 frente 1)
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles


def predict_n(beta):
    d = 180.0 - beta
    return float("inf") if d <= 0 else 360.0 / d


def one(seed, beta_deg, n_lip, k_bend, l0, steps, W):
    n_sol = 1500 - n_lip
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.95, W=W, H=W)
    # SO' LIPIDIO LIGA. Todo ciclo e' cadeia lipidica pura.
    cfg.pop = np.array([n_sol, n_lip, 0, 0, 0, 0], dtype=np.int64)
    cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 4.0)
    cfg.rbind = l0 * 1.15
    cfg.rbreak = l0 * 2.0
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta_deg)
    u = G.Universe(cfg)
    for s in range(steps):
        try:
            u.step()
        except Exception:
            return dict(beta=beta_deg, seed=seed, exploded=s, nos=[])
        if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
            return dict(beta=beta_deg, seed=seed, exploded=s, nos=[])
    bi, bj, _ = u.active_bonds()
    if bi.size < 5:
        return dict(beta=beta_deg, seed=seed, exploded=None, lig=int(bi.size),
                    nos=[])
    cy = cycles(u, bi, bj, cfg.N, l0)
    return dict(beta=beta_deg, seed=seed, exploded=None, lig=int(bi.size),
                nos=[c[0] for c in cy], areas=[c[1] for c in cy],
                efics=[c[2] for c in cy])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=900)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--k_bend", type=float, default=0.30)
    ap.add_argument("--l0", type=float, default=0.040)
    ap.add_argument("--n_lip", type=int, default=400)
    ap.add_argument("--W", type=int, default=96)
    a = ap.parse_args()

    print("CURVATURA ESPONTANEA -- LIPIDIO PURO (so' lipidio liga)")
    print(f"k_bend={a.k_bend} l0={a.l0} n_lip={a.n_lip} "
          f"steps={a.steps} seeds={a.seeds}")

    # teste 1+2: beta -> n
    print()
    print(f"{'beta':>6s} {'prev':>6s} {'n_med':>7s} {'sd':>6s} {'sd/med':>7s} "
          f"{'expl':>5s}")
    acc = {}
    for beta in (150.0, 155.0, 160.0, 163.0, 165.0, 168.0, 170.0, 172.0):
        ns = []
        expl = 0
        for s in range(a.seeds):
            d = one(2000 + s, beta, a.n_lip, a.k_bend, a.l0, a.steps, a.W)
            if d.get("exploded") is not None:
                expl += 1
                continue
            if d["nos"]:
                ns.append(max(d["nos"]))
        if ns:
            arr = np.array(ns, dtype=float)
            sd = arr.std(ddof=1) if arr.size > 1 else 0.0
            acc[beta] = arr
            print(f"{beta:6.1f} {predict_n(beta):6.1f} {arr.mean():7.1f} "
                  f"{sd:6.1f} {sd/max(arr.mean(),1e-9):7.2f} {expl:5d}")
        else:
            print(f"{beta:6.1f} {predict_n(beta):6.1f} {'--':>7s} "
                  f"{'--':>6s} {'--':>7s} {expl:5d}")
        sys.stdout.flush()

    print()
    if len(acc) >= 3:
        xs = np.array([predict_n(b) for b in acc])
        ys = np.array([v.mean() for v in acc.values()])
        corr = np.corrcoef(xs, ys)[0, 1]
        print(f"TESTE 1  correlacao previsto x medido = {corr:+.3f}")
        print("         " + ("CONFIRMADO" if corr > 0.7 else "FALHOU"))
        sds = [v.std(ddof=1) / max(v.mean(), 1e-9)
               for v in acc.values() if v.size > 1]
        print(f"TESTE 2  sd/mediana das razoes = "
              f"{np.mean(sds) if sds else 0:.2f} "
              f"({'BAIXA' if sds and np.mean(sds) < 0.3 else 'ALTA'})")

    # teste 3: invariancia a n_lip em beta fixo
    print()
    print(f"TESTE 3  beta=165 fixo, varia n_lip (prev_n="
          f"{predict_n(165.0):.1f})")
    for nl in (200, 400, 700):
        ns = []
        for s in range(a.seeds):
            d = one(2100 + s, 165.0, nl, a.k_bend, a.l0, a.steps, a.W)
            if d.get("exploded") is None and d["nos"]:
                ns.append(max(d["nos"]))
        if ns:
            print(f"  n_lip={nl:4d}  n_med={np.mean(ns):6.1f}  n={len(ns)}")


if __name__ == "__main__":
    main()
