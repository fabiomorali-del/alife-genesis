"""L47: o ciclo fechado -- sinal que o PROPRIO sistema produz move o lipidio.

A L46 provou que chi move o lipidio com campo INJETADO. Isso nao fecha o
ciclo: um campo desenhado por mim e' um molde externo, nao auto-organizacao.

Aqui nada e' injetado. O sinal e' produzido por emissores (SENSOR_SP=5), que
depositam em G[canal 0] de acordo com a propria fase phi (que por sua vez e'
virada pelo proprio gradiente de G). O lipidio (sp=1) sente esse gradiente
via chi.

Pergunta: o campo que nasce da populacao consegue concentrar o lipidio?

Metrica decisiva: contraste espacial da densidade lipidica
  Q = (densidade no quartil mais ocupado) / (densidade media)
Sem campo proprio, Q ~ 1 (uniforme). Se o ciclo funciona, Q > 1.

Controles:
  A. chi=0 (lipidio cego)          -> Q deve ficar ~1
  B. emissores desligados (emit=0) -> Q ~1 (nao ha' sinal a sentir)
  C. ciclo ligado                  -> Q > 1
"""
import argparse
import sys

import numpy as np

import genesis_v1 as G


def quad_contrast(xs, ys, L=1.0, k=4):
    """Razao entre a densidade do bloco mais ocupado e a densidade media."""
    ix = np.clip((xs * k).astype(int) % k, 0, k - 1)
    iy = np.clip((ys * k).astype(int) % k, 0, k - 1)
    cnt = np.zeros((k, k))
    np.add.at(cnt, (iy, ix), 1.0)
    dens = cnt / cnt.sum() if cnt.sum() else cnt
    return float(dens.max() * k * k)


def run(seed, chi, emit=2.5, n_lip=300, n_emit=250, steps=2000,
        W=96, H=96, rad_pattern=0.0):
    c = G.CosmologyConfig(seed=seed, form_prob=0.0, W=W, H=H)
    # species: 0 solvente, 1 lipidio, 5 emissor/sensor
    c.pop = np.array([500, n_lip, 0, 0, 0, n_emit], dtype=np.int64)
    c.N = int(c.pop.sum())
    c.V = np.zeros(6, dtype=np.int64)          # nada liga: isola movimento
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
    c.cons_mult = np.zeros(6)                   # ninguem consome: so' sinal
    c.D = 0.35
    c.decay = 0.02
    u = G.Universe(c)

    lip = u.sp == 1
    # amostra inicial de contraste (populacao espalhada)
    q0 = quad_contrast(u.x[lip, 0], u.x[lip, 1])

    gsum = 0.0
    for _ in range(steps):
        u.step()
        if chi != 0.0:
            gx = np.zeros(u.x.shape[0]); gy = np.zeros(u.x.shape[0])
            G._field_gradient(u.G, c.W, c.H, c.C, u.x, c.L, gx, gy)
            gsum += float(np.abs(gx[u.sp == 1]).mean())

    lip = u.sp == 1
    q1 = quad_contrast(u.x[lip, 0], u.x[lip, 1])
    return dict(chi=chi, emit=emit, q0=q0, q1=q1, dq=q1 - q0,
                g=gsum / steps, n=int(lip.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=2000)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("CICLO FECHADO: sinal produzido pelo sistema move o lipidio")
    print(f"steps={a.steps} seeds={a.seeds} grid={a.grid}  "
          f"(nada injetado; G vem dos emissores)")
    print(f"{'config':>26s} {'Q0':>6s} {'Q1':>6s} {'dQ':>7s} {'sd':>6s} "
          f"{'|grad|':>8s} {'t':>6s}")

    cases = [
        ("A cego  chi=0  emit=2.5", 0.0, 2.5),
        ("B mudo  chi=2  emit=0.0", 2.0, 0.0),
        ("C ciclo chi=2  emit=2.5", 2.0, 2.5),
        ("D ciclo chi=8  emit=2.5", 8.0, 2.5),
        ("E ciclo chi=2  emit=8.0", 2.0, 8.0),
    ]
    res = {}
    for name, chi, emit in cases:
        ds = [run(9900 + s, chi, emit, steps=a.steps, W=a.grid)
              for s in range(a.seeds)]
        dq = np.array([d["dq"] for d in ds])
        res[name] = dq
        t = 0.0
        if name.startswith(("C", "D", "E")):
            b = res["A cego  chi=0  emit=2.5"]
            se = float(np.hypot(dq.std(ddof=1), b.std(ddof=1)) / np.sqrt(a.seeds))
            t = float((dq.mean() - b.mean()) / se) if se > 0 else 0.0
        print(f"{name:>26s} {np.mean([d['q0'] for d in ds]):6.3f} "
              f"{np.mean([d['q1'] for d in ds]):6.3f} {dq.mean():+7.4f} "
              f"{dq.std(ddof=1):6.4f} {np.mean([d['g'] for d in ds]):8.5f} "
              f"{t:+6.1f}")
        sys.stdout.flush()

    print()
    base = res["A cego  chi=0  emit=2.5"]
    for name in ("C ciclo chi=2  emit=2.5", "D ciclo chi=8  emit=2.5",
                 "E ciclo chi=2  emit=8.0"):
        v = res[name]
        se = float(np.hypot(v.std(ddof=1), base.std(ddof=1)) / np.sqrt(a.seeds))
        t = float((v.mean() - base.mean()) / se) if se > 0 else 0.0
        print(f"{name:>26s}: dQ {v.mean():+.4f} vs cego {base.mean():+.4f} "
              f"t={t:+.1f}  {'CLUSTERIZA' if t > 3 else 'NAO clusteriza'}")


if __name__ == "__main__":
    main()
