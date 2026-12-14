"""L50: FATORIAL DOS TRES -- ciclo x adaptacao x curvatura.

A L48 falhou porque testou ciclo x curvatura SEM adaptacao: quimiotaxia pura
empilha o lipidio no maximo do campo (r_peak 0.013) e a curvatura fecha aneis
onde as cadeias estao', nao em volta do ponto. Resultado: sinergia -0.006.

A L49 deu o elo que faltava: com adaptacao o lipidio para em ANEL a uma
distancia do maximo (r_peak 0.163, zero no centro). Agora a geometria certa
existe.

Hipotese: os tres juntos produzem membrana FECHADA em volta do sinal --
compartimento com fonte no interior.

Fatorial 2x3: curvatura (0, kb) x adaptacao (nada, chi puro, chi+adapt),
emissores SEMPRE ligados (o campo e' auto-gerado, nada injetado).

  A  kb=0,   chi=0            nada                   (baseline)
  B  kb=0,   chi=2 puro       so' ciclo              -> empilha no maximo
  C  kb=0,   chi=2 adapt      ciclo + adaptacao      -> anel de materia
  D  kb=.45, chi=0            so' curvatura          -> aneis onde ha' cadeia
  E  kb=.45, chi=2 puro       curvatura + ciclo puro -> ?
  F  kb=.45, chi=2 adapt      OS TRES                -> membrana em volta?

Metricas:
  R, sigma0   espectro de dilatacao (membrana: R>=0.65, sigma0>=0.05)
  f_in        fracao do sinal dentro de compartimento fechado
  n_int       numero de compartimentos fechados
"""
import argparse
import sys

import numpy as np
from scipy import ndimage

import genesis_v1 as G
from geometria_separacao import wall_mask
from espectro_dilatacao import spectrum, classify


def interior_signal_frac(u, c, wm):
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


def run(seed, k_bend, chi, adapt, n_lip=250, n_emit=200, n_solv=400,
        steps=1400, W=64, emit=2.5, g_ref=1.5):
    c = G.CosmologyConfig(seed=seed, form_prob=1.0, W=W, H=W)
    c.pop = np.array([n_solv, n_lip, 0, 0, 0, n_emit], dtype=np.int64)
    c.N = int(c.pop.sum())
    V = np.zeros(6, dtype=np.int64)
    V[1] = 2                                # so' lipidio liga
    c.V = V
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    c.rbreak = 0.20
    c._arrays()
    c.k_bend = k_bend
    import math
    c.bond_angle = math.radians(120.0)
    c.bend_cap = math.radians(90.0)
    c.chi = chi
    c.chi_adapt = 1.0 if adapt else 0.0
    c.g_ref = g_ref
    c.adapt_beta = 6.0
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

    wm = wall_mask(u, W, W)
    if wm.sum() == 0:
        return dict(sig0=0.0, R=0.0, tau=0.0, fin=0.0, nint=0, cls="VAZIO")
    sp = spectrum(wm, r_max=8)
    fin, n_int = interior_signal_frac(u, c, wm)
    return dict(sig0=sp["sigma0"], R=sp["R"], tau=sp["tau"], fin=fin,
                nint=n_int, cls=classify(sp))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1400)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=64)
    a = ap.parse_args()

    print("FATORIAL DOS TRES: ciclo x adaptacao x curvatura")
    print(f"emuissors SEMPRE ligados (campo auto-gerado) steps={a.steps} "
          f"seeds={a.seeds} grid={a.grid}")
    print()
    print(f"{'braco':>28s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} {'f_in':>7s} "
          f"{'classe':>11s}")

    cases = [
        ("A kb=0    chi=0        ", 0.0, 0.0, False),
        ("B kb=0    chi=2 puro   ", 0.0, 2.0, False),
        ("C kb=0    chi=2 adapt  ", 0.0, 2.0, True),
        ("D kb=.45  chi=0        ", 0.45, 0.0, False),
        ("E kb=.45  chi=2 puro   ", 0.45, 2.0, False),
        ("F kb=.45  chi=2 adapt  ", 0.45, 2.0, True),
    ]
    res = {}
    for nome, kb, chi, ad in cases:
        ds = [run(8200 + s, kb, chi, ad, steps=a.steps, W=a.grid)
              for s in range(a.seeds)]
        g = dict(s0=np.mean([d["sig0"] for d in ds]),
                 R=np.mean([d["R"] for d in ds]),
                 ni=np.mean([d["nint"] for d in ds]),
                 fi=np.mean([d["fin"] for d in ds]),
                 cls=max(set(d["cls"] for d in ds),
                         key=[d["cls"] for d in ds].count),
                 fis=[d["fin"] for d in ds])
        res[nome.strip()] = g
        print(f"{nome:>28s} {g['s0']:7.4f} {g['R']:6.3f} {g['ni']:5.1f} "
              f"{g['fi']:7.4f} {g['cls']:>11s}")
        sys.stdout.flush()

    A = res["A kb=0    chi=0"]
    B = res["B kb=0    chi=2 puro"]
    C = res["C kb=0    chi=2 adapt"]
    D = res["D kb=.45  chi=0"]
    E = res["E kb=.45  chi=2 puro"]
    F = res["F kb=.45  chi=2 adapt"]

    print()
    print("LEITURA (f_in = fracao do sinal presa em compartimento fechado):")
    print(f"  baseline (A)                  {A['fi']:.4f}")
    print(f"  + ciclo puro (B)              {B['fi']:.4f}")
    print(f"  + ciclo com adaptacao (C)     {C['fi']:.4f}")
    print(f"  + curvatura so' (D)           {D['fi']:.4f}")
    print(f"  + curvatura e ciclo puro (E)  {E['fi']:.4f}")
    print(f"  + OS TRES (F)                 {F['fi']:.4f}")
    print()
    efeito_iso = (D['fi'] - A['fi']) + (C['fi'] - A['fi'])
    conjunto = F['fi'] - A['fi']
    print(f"  soma dos isolados (D + C)     {efeito_iso:+.4f}")
    print(f"  efeito conjunto (F)           {conjunto:+.4f}")
    print(f"  SINERGIA                      {conjunto - efeito_iso:+.4f}")
    print()
    if conjunto > 0.10 and (conjunto - efeito_iso) > 0.03:
        print("CONFIRMADO: os tres juntos cercam o sinal; nenhum par chega perto.")
    elif conjunto > 0.05:
        print("PARCIAL: ha' efeito conjunto mas modesto.")
    else:
        print("NAO CONFIRMADO: os tres juntos nao cercam o sinal.")


if __name__ == "__main__":
    main()
