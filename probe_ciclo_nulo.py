"""L47b: o ciclo fechado tem efeito REAL, ou Q mede flutuacao multinomial?

Q0 = 1.44 com 300 lipidios em 16 blocos. Numa distribuicao UNIFORME, a razao
max/media de uma multinomial ja' da' ~1.45. Entao Q0 NAO e' 1.0 e comparar Q1
contra Q0 e' comparar contra o valor errado.

Teste correto: comparar com o nulo ANALITICO da mesma populacao e mesmo numero
de blocos. Uma multinomial(n, 1/16) tem media max/mean ~ 1.45 e desvio ~0.12.
Se Q1 estiver dentro dessa faixa, o "clustering" e' ruido.

Alem disso: medir a concentracao LOCAL (raio de giro do lipidio, fracao no
maior aglomerado via connected components em grid) -- metricas que NAO tem
viés de max/media.
"""
import argparse
import sys

import numpy as np
from scipy import ndimage

import genesis_v1 as G


def quad_contrast(xs, ys, k=4):
    ix = np.clip((xs * k).astype(int) % k, 0, k - 1)
    iy = np.clip((ys * k).astype(int) % k, 0, k - 1)
    cnt = np.zeros((k, k))
    np.add.at(cnt, (iy, ix), 1.0)
    dens = cnt / cnt.sum() if cnt.sum() else cnt
    return float(dens.max() * k * k)


def null_quad(n, k=4, reps=400, seed=0):
    """Distribuicao de max/media para n pontos UNIFORMES em k*k blocos."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(reps):
        xs = rng.random(n); ys = rng.random(n)
        out.append(quad_contrast(xs, ys, k))
    return np.array(out)


def clump_frac(xs, ys, Wgrid=48, thresh=0.5):
    """Fracao dos lipidios no maior aglomerado (grid binario + connected comp)."""
    ix = np.clip((xs * Wgrid).astype(int) % Wgrid, 0, Wgrid - 1)
    iy = np.clip((ys * Wgrid).astype(int) % Wgrid, 0, Wgrid - 1)
    m = np.zeros((Wgrid, Wgrid), dtype=np.int32)
    np.add.at(m, (iy, ix), 1)
    m = m > 0                      # celulas ocupadas
    lab, n = ndimage.label(m, structure=np.ones((3, 3)))
    if n == 0:
        return 0.0, 0
    sizes = ndimage.sum(m, lab, range(1, n + 1))
    # maior aglomerado em CELULAS ocupadas, nao em particulas
    return float(sizes.max() / m.sum()), int(n)


def run(seed, chi, emit, n_lip=300, n_emit=250, steps=1500, W=64, rad_pattern=0.0):
    c = G.CosmologyConfig(seed=seed, form_prob=0.0, W=W, H=W)
    c.pop = np.array([500, n_lip, 0, 0, 0, n_emit], dtype=np.int64)
    c.N = int(c.pop.sum())
    c.V = np.zeros(6, dtype=np.int64)
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    c.rbreak = 1.0
    c._arrays()
    c.chi = chi
    c.chi_species = np.array([False, True, False, False, False, False])
    c.emit_rate = emit
    c.phi_kappa = 2.2
    c.rad_base = 0.10
    c.rad_pattern = rad_pattern
    c.cons_mult = np.zeros(6)
    c.D = 0.35
    c.decay = 0.02
    u = G.Universe(c)

    for _ in range(steps):
        u.step()

    lip = u.sp == 1
    xs, ys = u.x[lip, 0], u.x[lip, 1]
    q = quad_contrast(xs, ys)
    cf, nc = clump_frac(xs, ys)
    return dict(chi=chi, emit=emit, q=q, cf=cf, nc=nc, n=int(lip.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=64)
    a = ap.parse_args()

    print("L47b: o ciclo fechado vence o NULO MULTINOMIAL?")
    print(f"steps={a.steps} seeds={a.seeds} grid={a.grid}")
    print()
    nl = null_quad(300, 4, 400, 1)
    print(f"NULO uniforme (n=300, 16 blocos): Q = {nl.mean():.3f} +- {nl.std(ddof=1):.3f}"
          f"  [p95 = {np.percentile(nl,95):.3f}]")
    nlcf = np.array([clump_frac(np.random.default_rng(s).random(300),
                                np.random.default_rng(s+999).random(300))[0]
                     for s in range(200)])
    print(f"NULO uniforme aglomerado: cf = {nlcf.mean():.3f} +- {nlcf.std(ddof=1):.3f}"
          f"  [p95 = {np.percentile(nlcf,95):.3f}]")
    print()
    print(f"{'config':>26s} {'Q':>7s} {'z_Q':>6s} {'cf':>6s} {'z_cf':>6s} {'ncomp':>6s}")

    cases = [("A cego  chi=0  emit=2.5", 0.0, 2.5),
             ("B mudo  chi=2  emit=0.0", 2.0, 0.0),
             ("C ciclo chi=2  emit=2.5", 2.0, 2.5),
             ("D ciclo chi=2  emit=8.0", 2.0, 8.0)]
    for name, chi, emit in cases:
        ds = [run(9900 + s, chi, emit, steps=a.steps, W=a.grid)
              for s in range(a.seeds)]
        q = np.array([d["q"] for d in ds]).mean()
        cf = np.array([d["cf"] for d in ds]).mean()
        zq = (q - nl.mean()) / nl.std(ddof=1)
        zcf = (cf - nlcf.mean()) / nlcf.std(ddof=1)
        print(f"{name:>26s} {q:7.3f} {zq:+6.1f} {cf:6.3f} {zcf:+6.1f} "
              f"{np.mean([d['nc'] for d in ds]):6.1f}")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
