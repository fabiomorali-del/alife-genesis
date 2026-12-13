#!/usr/bin/env python3
"""H3 v2: a forca depende do CORPO, ou so' de r? (bins fixos, sem teto)

O QUE ESTAVA ERRADO NA v1
-------------------------
Usei np.digitize(F, np.percentile(F,[25,50,75])). Isso forca EXATAMENTE 25% dos
pontos em cada um dos 4 bins, portanto H(forca) = log2(4) = 2.00000 bits por
construcao. A entropia nao foi medida, foi imposta. O "+0.0325 bits de reducao"
era, na melhor das hipoteses, o maximo que aquela quantizacao deixava aparecer.

CORRECAO
--------
Bins de LARGURA FIXA em escala log, definidos uma vez a partir da distribuicao
global e usados identicos em todos os estratos. Assim:
  - a ocupacao dos bins pode ser desigual -> H(F) < log2(nbins), entropia real
  - comparar estratos e' legitimo (mesmas bordas)
  - o teto deixa de ser artificial

Tambem reporto o numero de pontos por estrato, porque entropia em estrato
pequeno e' viesada para baixo (viés de Miller-Madow), e isso inflaria a
"reducao".

ALEM DISSO, o teste direto sem entropia: para cada estrato de corpo, a
distribuicao de |F| muda? Medida robusta: mediana e IQR. Se a fisica fosse
apenas de par F(r), a mediana de |F| nao deveria depender do corpo.

Uso:
    python3 probe_forca_v2.py --steps 600
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G


def components(u):
    bi, bj, _ = u.active_bonds()
    n = u.cfg.N
    if bi.size == 0:
        return np.zeros(n, dtype=np.int64), np.ones(n, dtype=np.int64)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    return lab, sizes[lab]


def entropy_bits(counts):
    p = counts / max(1, counts.sum())
    p = p[p > 0]
    return float(-np.sum(p * np.log2(p)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=600)
    ap.add_argument("--burn", type=int, default=800)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--bins", type=int, default=8)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)
    cfg = G.CosmologyConfig(seed=args.seed)

    u = G.Universe(cfg)
    for _ in range(args.burn):
        u.step()

    F_all, C_all, R_all = [], [], []
    for t in range(args.steps):
        _, csz = components(u)
        Fmag = np.sqrt(u.F[:, 0] ** 2 + u.F[:, 1] ** 2)
        # distancia do vizinho mais proximo (a variavel "r" efetiva)
        from scipy.spatial import cKDTree
        d, _ = cKDTree(u.x, boxsize=cfg.L).query(u.x, k=2)
        F_all.append(Fmag.copy())
        C_all.append(csz.copy())
        R_all.append(d[:, 1].copy())
        u.step()

    F = np.concatenate(F_all)
    C = np.concatenate(C_all)
    Rv = np.concatenate(R_all)
    F = F[np.isfinite(F) & (F > 0)]
    keep = np.isfinite(F)
    n_keep = min(len(F), len(C))
    F, C, Rv = F[:n_keep], C[:n_keep], Rv[:n_keep]

    print("=" * 78)
    print("A FORCA DEPENDE DO CORPO? (bins de largura fixa, sem teto artificial)")
    print("=" * 78)
    print(f"amostras={len(F)}  steps={args.steps}  bins={args.bins}\n")

    # ---- bins de largura fixa em log10(|F|), definidos GLOBALMENTE ----
    lf = np.log10(F)
    lo, hi = float(np.percentile(lf, 0.5)), float(np.percentile(lf, 99.5))
    if hi - lo < 1e-9:
        print("distribuicao degenerada")
        return
    edges = np.linspace(lo, hi, args.bins + 1)
    b = np.clip(np.digitize(lf, edges) - 1, 0, args.bins - 1)

    h_tot = entropy_bits(np.bincount(b, minlength=args.bins))
    h_max = np.log2(args.bins)
    print(f"H(forca) global     = {h_tot:.5f} bits   (teto com {args.bins} bins "
          f"= {h_max:.5f})")
    print(f"fracao do teto      = {h_tot/h_max:.3f}  "
          f"({'entropia REAL, nao imposta' if h_tot < h_max*0.999 else 'ainda saturada'})")

    # ---- estratos de corpo ----
    classes = np.digitize(C, [2, 5, 12])
    names = ["isolada(1)", "par/quatro(2-4)", "medio(5-11)", "grande(>=12)"]
    print()
    print("-" * 78)
    print("POR CLASSE DE CORPO")
    print("-" * 78)
    print(f"{'classe':>18s} {'n':>7s} {'H(F)':>8s} {'mediana|F|':>11s} "
          f"{'IQR':>9s} {'mediana r':>10s}")
    rows = {}
    for k, nm in enumerate(names):
        m = classes == k
        if m.sum() < 100:
            continue
        # entropia com as MESMAS bordas, normalizada pela massa do estrato
        hk = entropy_bits(np.bincount(b[m], minlength=args.bins))
        q1, q3 = np.percentile(F[m], [25, 75])
        rows[nm] = dict(n=int(m.sum()), H=hk, medF=float(np.median(F[m])),
                        iqr=float(q3 - q1), medR=float(np.median(Rv[m])),
                        weight=float(m.sum() / len(F)))
        print(f"{nm:>18s} {int(m.sum()):7d} {hk:8.5f} {np.median(F[m]):11.3e} "
              f"{q3-q1:9.3e} {np.median(Rv[m]):10.5f}")

    # ---- reducao condicional HONESTA ----
    h_cond = sum(r["weight"] * r["H"] for r in rows.values())
    reducao = h_tot - h_cond
    print()
    print("-" * 78)
    print("REDUCAO CONDICIONAL HONESTA")
    print("-" * 78)
    print(f"  H(F)              = {h_tot:.5f} bits")
    print(f"  H(F|corpo)        = {h_cond:.5f} bits")
    print(f"  reducao           = {reducao:+.5f} bits  "
          f"({100*reducao/h_tot:.1f}% da incerteza)")

    # ---- o teste sem entropia: a MEDIANA de |F| muda com o corpo? ----
    meds = {k: v["medF"] for k, v in rows.items()}
    if len(meds) >= 2:
        vals = np.array(list(meds.values()))
        spread = float(vals.max() / max(1e-30, vals.min()))
        print()
        print(f"  razao entre medianas de |F| (maior/menor corpo) = {spread:.2f}x")
        print("  (se a fisica fosse so' de par F(r), seria ~1.0x)")

    # ---- controle: condicionar em r (o que a fisica JA prescreve) ----
    rb = np.clip(np.digitize(Rv, np.percentile(Rv, [25, 50, 75])) - 1, 0, 3)
    h_r = 0.0
    for k in range(4):
        m = rb == k
        if m.sum() < 100:
            continue
        h_r += (m.sum() / len(F)) * entropy_bits(np.bincount(b[m], minlength=args.bins))
    print()
    print("-" * 78)
    print("CONTROLE: condicionar em r (distancia do vizinho mais proximo)")
    print("-" * 78)
    print(f"  H(F|r)            = {h_r:.5f} bits")
    print(f"  reducao por r     = {h_tot - h_r:+.5f} bits  (esperado ALTO: e' F(r))")
    print(f"  reducao por corpo = {reducao:+.5f} bits")
    if h_tot - h_r > 1e-9:
        frac = reducao / (h_tot - h_r)
        print(f"  corpo explica {100*frac:.1f}% do que r explica")
        print("  leitura: se ~0%, a 'lei de corpo' era so' a lei de par F(r) disfarcada.")

    json.dump(dict(h_tot=h_tot, h_cond=h_cond, reducao=reducao, h_r=h_r,
                   classes=rows), open("relatorios/forca_v2.json", "w"), indent=2)
    print("\nsalvo em relatorios/forca_v2.json")


if __name__ == "__main__":
    main()
