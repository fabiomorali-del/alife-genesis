"""L52: POLIMERIZACAO ASSISTIDA PELO CAMPO -- a saida do impasse da L51.

A L51 fechou tres arquiteturas e identificou a razao: um material so' nao pode
ser LIVRE (nadar ate' o anel) e PRESO (fechar membrana) ao mesmo tempo.

A solucao fisica: ele e' livre ENQUANTO VAI e preso QUANDO CHEGA. Isso se faz
rebaixando a barreira de ativacao da ligacao onde o campo esta' na faixa
certa -- catalise heterogenea. Nao e' regra de comportamento: a constante de
velocidade da reacao depende do ambiente, a particula nao decide nada.

Implementado em genesis_v1.py: `_bond_formation_aff` + campos k_aff/g_aff/
aff_width. A probabilidade de ligacao vira
    p = form_prob * (1 + k_aff*exp(-((G-g_aff)/w)^2))

Predicao: com k_aff>0 e chi ligado, o lipidio nada ate' o anel (chi) e
polimeriza LA' (k_aff) -> parede fechada em volta do sinal.

Fatorial: k_aff (0, 6) x chi (0, 2+adapt). Emissores sempre ligados.

Controles que importam:
  A  k_aff=0  chi=0        nada                          baseline
  B  k_aff=6  chi=0        catalise SEM navegacao        parede onde o campo
                                                          ja' esta', sem ir
  C  k_aff=0  chi=2 adapt  navegacao SEM catalise        anel de materia livre
  D  k_aff=6  chi=2 adapt  OS DOIS                       parede no anel?
"""
import argparse
import math
import sys

import numpy as np
from scipy import ndimage

import genesis_v1 as G
from geometria_separacao import wall_mask
from espectro_dilatacao import spectrum, classify


def interior_frac(u, c, wm):
    W, H, C = c.W, c.H, c.C
    lab, n = ndimage.label(~wm, structure=np.ones((3, 3)))
    if n == 0:
        return 0.0, 0
    border = set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1])
    border.discard(0)
    Gm = u.G.reshape(H, W, C)
    tot = float(Gm[:, :, 0].sum())
    ins = 0.0
    ni = 0
    for k in range(1, n + 1):
        if k in border:
            continue
        ni += 1
        ins += float(Gm[:, :, 0][lab == k].sum())
    return (ins / tot if tot > 0 else 0.0), ni


def run(seed, k_aff, chi, adapt=True, n_lip=300, n_emit=200, n_solv=300,
        steps=1600, W=64, emit=2.5, g_ref=1.5, g_aff=1.5, aff_w=0.4,
        k_bend=0.45, rbreak=0.20):
    c = G.CosmologyConfig(seed=seed, form_prob=0.15, W=W, H=W)
    c.pop = np.array([n_solv, n_lip, 0, 0, 0, n_emit], dtype=np.int64)
    c.N = int(c.pop.sum())
    V = np.zeros(6, dtype=np.int64)
    V[1] = 2                                 # so' o lipidio liga
    c.V = V
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    c.rbreak = rbreak
    c._arrays()
    c.k_bend = k_bend
    c.bond_angle = math.radians(120.0)
    c.bend_cap = math.radians(90.0)
    c.chi = chi
    c.chi_adapt = 1.0 if (adapt and chi != 0.0) else 0.0
    c.g_ref = g_ref
    c.adapt_beta = 6.0
    c.k_aff = k_aff
    c.g_aff = g_aff
    c.aff_width = aff_w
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

    bi, _, _ = u.active_bonds()
    wm = wall_mask(u, W, W)
    if wm.sum() == 0:
        return dict(lig=int(len(bi)), sig0=0.0, R=0.0, fin=0.0, nint=0,
                    cls="VAZIO")
    sp = spectrum(wm, r_max=8)
    fin, ni = interior_frac(u, c, wm)
    return dict(lig=int(len(bi)), sig0=sp["sigma0"], R=sp["R"], fin=fin,
                nint=ni, cls=classify(sp))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1600)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=64)
    a = ap.parse_args()

    print("POLIMERIZACAO ASSISTIDA PELO CAMPO (catalise heterogenea)")
    print(f"g_aff={1.5} w=0.4 rbreak=0.20 steps={a.steps} seeds={a.seeds}")
    print()
    print(f"{'braco':>26s} {'lig':>5s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} "
          f"{'f_in':>7s} {'classe':>11s}")

    cases = [
        ("A k_aff=0 chi=0        ", 0.0, 0.0),
        ("B k_aff=6 chi=0        ", 6.0, 0.0),
        ("C k_aff=0 chi=2 adapt  ", 0.0, 2.0),
        ("D k_aff=6 chi=2 adapt  ", 6.0, 2.0),
    ]
    res = {}
    for nome, ka, chi in cases:
        ds = [run(11000 + s, ka, chi, steps=a.steps, W=a.grid)
              for s in range(a.seeds)]
        g = dict(lig=np.mean([d["lig"] for d in ds]),
                 s0=np.mean([d["sig0"] for d in ds]),
                 R=np.mean([d["R"] for d in ds]),
                 ni=np.mean([d["nint"] for d in ds]),
                 fi=np.mean([d["fin"] for d in ds]),
                 cls=max(set(d["cls"] for d in ds),
                         key=[d["cls"] for d in ds].count))
        res[nome[0]] = g
        print(f"{nome:>26s} {g['lig']:5.0f} {g['s0']:7.4f} {g['R']:6.3f} "
              f"{g['ni']:5.1f} {g['fi']:7.4f} {g['cls']:>11s}")
        sys.stdout.flush()

    print()
    A, B, C, D = res["A"], res["B"], res["C"], res["D"]
    print("ANALISE:")
    print(f"  catalise sozinha (B-A):   dsigma0 {B['s0']-A['s0']:+.4f}  "
          f"dR {B['R']-A['R']:+.3f}  df_in {B['fi']-A['fi']:+.4f}")
    print(f"  navegacao sozinha (C-A):  dsigma0 {C['s0']-A['s0']:+.4f}  "
          f"dR {C['R']-A['R']:+.3f}  df_in {C['fi']-A['fi']:+.4f}")
    print(f"  os dois (D-A):            dsigma0 {D['s0']-A['s0']:+.4f}  "
          f"dR {D['R']-A['R']:+.3f}  df_in {D['fi']-A['fi']:+.4f}")
    sin = ((D['fi'] - A['fi'])
           - ((B['fi'] - A['fi']) + (C['fi'] - A['fi'])))
    print(f"  SINERGIA em f_in:         {sin:+.4f}")
    print()
    ok = (D['s0'] >= 0.05 and D['R'] >= 0.65 and D['fi'] > 0.15 and sin > 0.05)
    print("CONFIRMADO: parede fechada em volta do sinal." if ok
          else "NAO CONFIRMADO (ver quais condicoes falharam acima).")


if __name__ == "__main__":
    main()
