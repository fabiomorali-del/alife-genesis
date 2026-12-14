"""L48: FATORIAL -- curvatura x ciclo sinal. Os dois juntos dao' compartimento
com interior ativo?

ANTES (L42-L44): k_bend fecha cadeias -> membrana robusta (t=+13.4), medido
com o espectro de dilatacao. Mas o interior nao tem nada acontecendo.
ANTES (L47): ciclo sinal->movimento concentra o lipidio nos maximos do campo
(z=+11.4). Mas nao forma anel fechado -- o acumulo e' um borrao.

Hipotese: com k_bend LIGADO, a cadeia que se acumula no maximo do campo
(curvatura + quimiotaxia apontando para o mesmo lugar) FECHA em volta do
maximo, porque a curvatura espontanea ja' quer fechar e a quimiotaxia junta
a materia. Resultado: parede em volta da fonte de sinal.

Fatorial 2x2 -- cada mecanismo ligado independentemente:
    (k_bend, chi) em {0, k}^2, com emissores SEMPRE ligados.
    O que varia e' quem RESPONDE, nao se ha' sinal.

Metricas:
    R      robustez do espectro de dilatacao (membrana: R>=0.65)
    sigma0 separacao bruta
    N_int  numero de compartimentos fechados
    f_in   fracao do sinal total que esta' DENTRO de compartimento fechado
    Q      contraste espacial do lipidio (clusterizacao)
"""
import argparse
import math
import sys

import numpy as np
from scipy import ndimage

import genesis_v1 as G
from geometria_separacao import wall_mask
from espectro_dilatacao import spectrum, classify


def quad_contrast(xs, ys, k=4):
    ix = np.clip((xs * k).astype(int) % k, 0, k - 1)
    iy = np.clip((ys * k).astype(int) % k, 0, k - 1)
    cnt = np.zeros((k, k))
    np.add.at(cnt, (iy, ix), 1.0)
    return float(cnt.max() / cnt.sum() * k * k) if cnt.sum() else 0.0


def interior_signal_frac(u, c, wm):
    """Fracao do sinal total que esta' DENTRO de bolsoes fechados pela muralha.

    Uma celula e' 'interior' se o espaco livre a partir dela NAO alcanca a
    borda do grid sem cruzar a muralha. Isso e' exatamente compartimento.
    """
    W, H, C = c.W, c.H, c.C
    free = ~wm
    lab, n = ndimage.label(free, structure=np.ones((3, 3)))
    if n == 0:
        return 0.0, 0
    border = set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1])
    border.discard(0)
    Gm = u.G.reshape(H, W, C)
    total = float(Gm[:, :, 0].sum())
    if total <= 0:
        return 0.0, 0
    inside = 0.0
    n_int = 0
    for k in range(1, n + 1):
        if k in border:
            continue
        n_int += 1
        inside += float(Gm[:, :, 0][lab == k].sum())
    return inside / total, n_int


def run(seed, k_bend, chi, n_lip=250, n_emit=200, n_solv=400,
        steps=1200, W=64, emit=2.5):
    c = G.CosmologyConfig(seed=seed, form_prob=1.0, W=W, H=W)
    c.pop = np.array([n_solv, n_lip, 0, 0, 0, n_emit], dtype=np.int64)
    c.N = int(c.pop.sum())
    V = np.zeros(6, dtype=np.int64)
    V[1] = 2                                  # so' lipidio liga
    c.V = V
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    c.rbreak = 0.20
    c._arrays()
    c.k_bend = k_bend
    c.bond_angle = math.radians(120.0)        # escalar, em radianos
    c.bend_cap = math.radians(90.0)
    c.chi = chi
    c.chi_species = np.array([False, True, False, False, False, False])
    c.emit_rate = emit
    c.phi_kappa = 2.2
    c.rad_base = 0.10
    c.rad_pattern = 0.0
    c.cons_mult = np.zeros(6)
    c.D = 0.35
    c.decay = 0.02
    u = G.Universe(c)

    for _ in range(steps):
        u.step()

    lip = u.sp == 1
    q = quad_contrast(u.x[lip, 0], u.x[lip, 1])
    wm = wall_mask(u, W, W)
    if wm.sum() == 0:
        return dict(q=q, sig0=0.0, R=0.0, tau=0.0, nint=0, fin=0.0,
                    cls="VAZIO", n=int(lip.sum()))
    sp = spectrum(wm, r_max=8)
    fin, n_int = interior_signal_frac(u, c, wm)
    return dict(q=q, sig0=sp["sigma0"], R=sp["R"], tau=sp["tau"],
                nint=n_int, fin=fin, cls=classify(sp), n=int(lip.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=64)
    a = ap.parse_args()

    print("FATORIAL 2x2: curvatura x ciclo sinal (emissores sempre ligados)")
    print(f"steps={a.steps} seeds={a.seeds} grid={a.grid}")
    print()
    print(f"{'k_bend':>7s} {'chi':>5s} | {'R':>6s} {'sig0':>7s} {'Nint':>5s} "
          f"{'f_in':>6s} {'Q':>6s} {'classe':>11s}")

    grid = {}
    for kb in (0.0, 0.45):
        for chi in (0.0, 2.0):
            ds = [run(5500 + s, kb, chi, steps=a.steps, W=a.grid)
                  for s in range(a.seeds)]
            g = dict(R=np.mean([d["R"] for d in ds]),
                     s0=np.mean([d["sig0"] for d in ds]),
                     ni=np.mean([d["nint"] for d in ds]),
                     fi=np.mean([d["fin"] for d in ds]),
                     q=np.mean([d["q"] for d in ds]),
                     cls=max(set(d["cls"] for d in ds),
                             key=[d["cls"] for d in ds].count))
            grid[(kb, chi)] = g
            print(f"{kb:7.2f} {chi:5.1f} | {g['R']:6.3f} {g['s0']:7.4f} "
                  f"{g['ni']:5.1f} {g['fi']:6.3f} {g['q']:6.3f} {g['cls']:>11s}")
            sys.stdout.flush()

    print()
    print("EFEITOS (fatorial, nao mistura confundida):")
    base = grid[(0.0, 0.0)]
    for k, v in grid.items():
        if k == (0.0, 0.0):
            continue
        print(f"  k_bend={k[0]:.2f} chi={k[1]:.1f}: "
              f"dR {v['R']-base['R']:+.3f}  dNint {v['ni']-base['ni']:+.1f}  "
              f"df_in {v['fi']-base['fi']:+.3f}  dQ {v['q']-base['q']:+.3f}")
    inter = grid[(0.45, 2.0)]
    add = ((grid[(0.45, 0.0)]["fi"] - base["fi"])
           + (grid[(0.0, 2.0)]["fi"] - base["fi"]))
    print()
    print(f"INTERACAO em f_in:  conjunto {inter['fi']-base['fi']:+.3f}  vs  "
          f"soma dos efeitos isolados {add:+.3f}")
    print(f"  sinergia = {(inter['fi']-base['fi']) - add:+.3f}")
    print("  (sinergia > 0 = os dois juntos fazem mais que a soma: parede em")
    print("   volta do sinal, nao so' parede + sinal separados)")


if __name__ == "__main__":
    main()
