"""CURVATURA ESPONTANEA: o anel e' selecionado geometricamente por beta.

HIPOTESE (L39): o tamanho do anel NAO e' estatistica de caminhada aleatoria,
e' geometria de curvatura espontanea. Numa cadeia com angulo de repouso beta,
o giro entre ligacoes sucessivas e' (180 - beta). Para fechar um poligono de
n lados o giro total tem de ser 360:

    n = 360 / (180 - beta)

Predicao falsificavel:
  1. anel medido ~ 360/(180-beta)   (nao ~ aleatorio)
  2. variancia do anel BAIXA        (geometria e' rigida, nao estatistica)
  3. anel INVARIANTE a n_lip        (o oposto da L37, frente 1)

Se as tres valerem, o "teto estrutural" da L37 era parametrizacao errada de
beta, e o anel grande e' alcancavel.

Nota: beta e' o angulo ENTRE ligacoes sucessivas (interior). beta=180 ->
cadeia reta. beta=120 -> giro 60 -> hexagono. beta=160 -> giro 20 -> 18-gono.
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles


def predict_beta(n):
    """beta que fecha um n-gono."""
    return 180.0 - 360.0 / n


def predict_n(beta):
    d = 180.0 - beta
    if d <= 0:
        return float("inf")
    return 360.0 / d


def one(seed, beta_deg, n_lip=300, k_bend=0.15, l0=0.045, steps=900, W=96):
    n_sol = 1500 - n_lip - 60 - 90 - 90 - 90
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, W=W, H=W)
    cfg.pop = np.array([n_sol, n_lip, 60, 90, 90, 90], dtype=np.int64)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 3.0)
    cfg.rbind = 0.045
    cfg.rbreak = 0.090
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta_deg)
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    if bi.size < 10:
        return None
    cy = cycles(u, bi, bj, cfg.N, l0)
    if not cy:
        return dict(beta=beta_deg, seed=seed, lig=int(bi.size), nos=[],
                    max_nos=0, area=0.0, efic=0.0, pct=0.0)
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    return dict(beta=beta_deg, seed=seed, lig=int(bi.size),
                nos=[c[0] for c in cy], max_nos=int(nn), area=float(A),
                efic=float(ef), pct=100.0 * float(A))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=900)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--k_bend", type=float, default=0.15)
    ap.add_argument("--n_lip", type=int, default=300)
    a = ap.parse_args()

    print("CURVATURA ESPONTANEA: anel geometrico selecionado por beta")
    print(f"k_bend={a.k_bend} n_lip={a.n_lip} steps={a.steps}")
    print(f"{'beta':>6s} {'prev_n':>7s} {'seed':>4s} {'lig':>5s} "
          f"{'med_nos':>8s} {'max':>4s} {'%caixa':>7s}")
    acc = {}
    for beta in (140.0, 150.0, 155.0, 160.0, 163.0, 165.0, 168.0, 170.0):
        vs = []
        for s in range(a.seeds):
            d = one(1200 + s, beta, n_lip=a.n_lip,
                    k_bend=a.k_bend, steps=a.steps)
            if d is None:
                continue
            vs.append(d)
            print(f"{beta:6.1f} {predict_n(beta):7.1f} {1200+s:4d} "
                  f"{d['lig']:5d} {d['max_nos']:8d} {d['max_nos']:4d} "
                  f"{d['pct']:7.2f}")
            sys.stdout.flush()
        if vs:
            acc[beta] = vs
    print()
    print("TESTE DA PREDICAO  n ~ 360/(180-beta)")
    print(f"{'beta':>6s} {'prev_n':>7s} {'med_nos':>8s} {'sd':>6s} "
          f"{'erro':>7s} {'%caixa':>7s}")
    for beta, vs in acc.items():
        m = np.array([d["max_nos"] for d in vs], dtype=float)
        p = np.array([d["pct"] for d in vs])
        pn = predict_n(beta)
        print(f"{beta:6.1f} {pn:7.1f} {m.mean():8.1f} "
              f"{(m.std(ddof=1) if m.size > 1 else 0):6.1f} "
              f"{(m.mean()-pn):+7.1f} {p.mean():7.2f}")
    print()
    pts = [(predict_n(b), np.mean([d["max_nos"] for d in vs]))
           for b, vs in acc.items()]
    pts = [(p, m) for p, m in pts if np.isfinite(p) and m > 0]
    if len(pts) >= 3:
        xs = np.array([p for p, _ in pts])
        ys = np.array([m for _, m in pts])
        corr = np.corrcoef(xs, ys)[0, 1]
        print(f"correlacao previsto x medido = {corr:+.3f}")
        if corr > 0.7:
            print("PREDICAO CONFIRMADA: o anel segue a geometria da curvatura.")
            print("O teto da L37 era parametrizacao de beta, nao estrutura.")
        else:
            print("PREDICAO FALHOU: o anel nao segue beta.")
    print()
    print("TESTE DA PREDICAO 3: anel e' invariante a n_lip?")
    print(f"{'n_lip':>6s} {'beta_fixo=160':>14s} {'med_nos':>8s}")
    for nl in (150, 300, 600):
        vs = []
        for s in range(a.seeds):
            d = one(1300 + s, 160.0, n_lip=nl,
                    k_bend=a.k_bend, steps=a.steps)
            if d is not None:
                vs.append(d["max_nos"])
        if vs:
            print(f"{nl:6d} {'':>14s} {np.mean(vs):8.1f}")


if __name__ == "__main__":
    main()
