"""PERSISTENCE LENGTH EMPIRICA E FECHAMENTO DE ANEL (Yamakawa-Stockmayer).

PRIOR ART (buscado e documentado -- ver docs/PRIOR-ART.md):
  Yamakawa & Stockmayer (1973), Shimada & Yamakawa (1984):
    G(0;L) = 896.32 (lp/L)^5 exp(-14.054 lp/L + 0.246 L/lp)
  NAO MONOTONICA: maximo em L ~ 3*lp.
  Curto demais nao dobra; longo demais nao fecha.
  Isso nao e' teto imposto, e' LEI MEDIDA de polimero semi-flexivel.

O QUE ESTE SCRIPT FAZ
=====================
1. MEDE lp empiricamente pela correlacao de tangentes:
       <t(s+t) . t(s)> = exp(-t/lp)      (WLC 2D)
   Nao assume lp = 2k/T. Mede.

2. Mede a razao contorno/persistence L/lp de fato existente.

3. Testa a predicao: o anel deve ser MAXIMO quando L/lp ~ 3.

Isso substitui "varrer parametro" por "medir o invariante adimensional que
governa o fenomeno". Se o anel maximo acontecer em L/lp ~ 3, a lei de
polimero explica o bloqueio inteiro e diz exatamente o que ajustar.
"""
import argparse
import math
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import genesis_v1 as G
from probe_anel_dentro import cycles


def tangent_corr(u, bi, bj, max_lag=25):
    """<t(s+t).t(s)> ao longo de cadeias lineares. Devolve (lags, corr)."""
    n = u.cfg.N
    L = 1.0
    half = 0.5 * L
    deg = np.zeros(n, dtype=np.int64)
    np.add.at(deg, bi, 1)
    np.add.at(deg, bj, 1)
    # adjacencia so' para grau <= 2 (cadeia linear)
    nb = -np.ones((n, 2), dtype=np.int64)
    for k in range(bi.size):
        i, j = bi[k], bj[k]
        if deg[i] <= 2:
            s = 0 if nb[i, 0] < 0 else 1
            nb[i, s] = j
        if deg[j] <= 2:
            s = 0 if nb[j, 0] < 0 else 1
            nb[j, s] = i
    # vetores de ligacao unitarios (com minimo imagem)
    d = u.x[bj] - u.x[bi]
    d -= L * np.round(d / L)
    r = np.linalg.norm(d, axis=1)
    ok = r > 1e-9
    tvec = np.zeros_like(d)
    tvec[ok] = d[ok] / r[ok, None]
    sums = np.zeros(max_lag + 1)
    cnts = np.zeros(max_lag + 1)
    # caminha de cada aresta para frente e para tras
    for k in range(bi.size):
        if not ok[k]:
            continue
        for start, first, second in ((k, bi[k], bj[k]), (k, bj[k], bi[k])):
            cur = first
            prev = second
            t0 = tvec[start]
            for lag in range(1, max_lag + 1):
                nxt = -1
                for s in range(2):
                    q = nb[cur, s]
                    if q >= 0 and q != prev:
                        nxt = q
                        break
                if nxt < 0:
                    break
                v = u.x[nxt] - u.x[cur]
                v -= L * np.round(v / L)
                rv = math.sqrt(v[0] * v[0] + v[1] * v[1])
                if rv < 1e-9:
                    break
                tv = v / rv
                sums[lag] += float(t0[0] * tv[0] + t0[1] * tv[1])
                cnts[lag] += 1.0
                prev = cur
                cur = nxt
    lags = np.arange(1, max_lag + 1)
    corr = np.array([sums[l] / cnts[l] if cnts[l] > 5 else np.nan
                     for l in lags])
    return lags, corr


def fit_lp(lags, corr):
    """lp de <cos> = exp(-t/lp) por minimos quadrados em log."""
    m = np.isfinite(corr) & (corr > 0.02) & (corr < 0.995)
    if m.sum() < 3:
        return np.nan
    x = lags[m].astype(float)
    y = np.log(corr[m])
    A = np.vstack([x, np.ones_like(x)]).T
    slope, _ = np.linalg.lstsq(A, y, rcond=None)[0]
    if slope >= -1e-6:
        return np.nan
    return -1.0 / slope


def run(seed, k_bend, beta, rbind, rbreak, n_lip, l0, steps, W, max_lag=25):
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
    if bi.size < 5:
        return None
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(cfg.N, cfg.N))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    Lcont = int(sizes.max())          # nos da maior cadeia
    lags, corr = tangent_corr(u, bi, bj, max_lag)
    lp = fit_lp(lags, corr)
    cy = cycles(u, bi, bj, cfg.N, l0)
    nos = [c[0] for c in cy] if cy else [0]
    return dict(lig=int(bi.size), L=Lcont, lp=lp, anel=int(max(nos)),
                n_ciclos=len(nos), corr=corr, lags=lags)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=700)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("lp MEDIDO e razao L/lp vs anel  (lei Yamakawa-Stockmayer: max em 3)")
    print(f"{'k_bend':>7s} {'rbreak':>7s} {'n_lip':>6s} {'L_cad':>6s} "
          f"{'lp':>6s} {'L/lp':>6s} {'anel':>5s} {'prevG':>8s}")
    rows = []
    # lp controlado por k_bend (T fixo); L controlado por rbreak
    for k_bend in (0.05, 0.15, 0.40, 0.80):
        for rbreak in (0.10, 0.20):
            Ls, lps, ans = [], [], []
            for s in range(a.seeds):
                d = run(5000 + s, k_bend, 165.0, 0.046, rbreak,
                        300, 0.040, a.steps, a.grid)
                if d is None:
                    continue
                Ls.append(d["L"])
                if np.isfinite(d["lp"]):
                    lps.append(d["lp"])
                ans.append(d["anel"])
            if not Ls or not lps:
                continue
            Lm = float(np.mean(Ls))
            lpm = float(np.mean(lps))
            anm = float(np.mean(ans))
            ratio = Lm / max(lpm, 1e-9)
            # predicao Yamakawa-Stockmayer (forma normalizada)
            Gp = 896.32 * (1.0 / max(ratio, 1e-9)) ** 5 * math.exp(
                -14.054 / max(ratio, 1e-9) + 0.246 * ratio)
            rows.append((k_bend, rbreak, Lm, lpm, ratio, anm))
            print(f"{k_bend:7.2f} {rbreak:7.2f} {300:6d} {Lm:6.1f} "
                  f"{lpm:6.1f} {ratio:6.2f} {anm:5.1f} {Gp:8.4f}")
            sys.stdout.flush()

    print()
    if len(rows) >= 3:
        ratios = np.array([r[4] for r in rows])
        aneis = np.array([r[5] for r in rows])
        print(f"{'L/lp':>7s} {'anel':>6s}")
        for x, y in sorted(zip(ratios, aneis)):
            marca = "  <- otimo teorico 3" if abs(x - 3) < 0.7 else ""
            print(f"{x:7.2f} {y:6.1f}{marca}")
        print()
        imax = int(np.argmax(aneis))
        print(f"anel maximo observado em L/lp = {ratios[imax]:.2f}")
        print(f"(Yamakawa-Stockmayer preve maximo em L/lp = 3.00)")
        if 1.5 <= ratios[imax] <= 5.0:
            print("CONSISTENTE com a lei de polimero: o bloqueio e' L/lp >> 3,")
            print("nao topologia nem area. Ajustar L/lp para ~3 e' o caminho.")
        else:
            print("NAO segue a lei: outro mecanismo manda neste regime.")


if __name__ == "__main__":
    main()
