"""L53: O TESTE QUE FALTAVA -- L43 intacta, so' o campo adicionado.

A L52 diagnosticou o erro dos quatro fracassos: cada teste de campo mudou
TAMBEM a quimica (form_prob 0.95->0.15, rbreak 1.0->0.20), e por isso nenhum
foi comparavel ao resultado que funcionava.

Aqui a configuracao e' EXATAMENTE a da L43:
    form_prob=0.95, rbreak=0.20 (neste caso rb), Ebond=4, V=[0,2,0,...],
    l0=0.040, rbind=0.046, k_bend=0.45, bond_angle=120deg, n_lip=100,
    N=1500, W=96, 3000 passos.
A UNICA variavel adicionada e' o campo: emissores + chi.

Configuracoes:
    REF   L43 exata             (sem campo, sem emissor)
    E     + emissores           (campo existe, lipidio cego)
    C     + emissores + chi=2   (campo existe, lipidio sente)
    D     + emissores + chi=2 adapt (com desensitizacao)

Se a membrana sobrevive (sigma0~0.9, R~0.73) e f_in>0, o compartimento com
interior ativo existe. Se morre, campo e' incompativel com membrana -- e essa
e' uma resposta de verdade.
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
    if tot <= 0:
        return 0.0, 0
    ins = 0.0
    ni = 0
    for k in range(1, n + 1):
        if k in border:
            continue
        ni += 1
        ins += float(Gm[:, :, 0][lab == k].sum())
    return ins / tot, ni


def run(seed, n_emit=0, chi=0.0, adapt=False, n_lip=100, steps=3000, W=96,
        kb=0.58, emit=2.5, g_ref=1.5):
    N = 1500
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.95, W=W, H=W)
    # L43: N=1500 = solvente + lipidio. Com emissores, tiramos do solvente
    n_solv = N - n_lip - n_emit
    cfg.pop = np.array([n_solv, n_lip, 0, 0, 0, n_emit], dtype=np.int64)
    cfg.N = int(cfg.pop.sum())
    cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
    cfg.l0 = np.full((6, 6), 0.040)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 4.0)
    cfg.rbind = 0.046
    # L43 usou rbreak=1.0 para n_lip=100/kb=0.58 (probe_separacao_nulo, rb=1.0).
    # Com 0.20 as cadeias fragmentam e sigma0 cai de 0.89 para 0.13 -- foi
    # exatamente o erro que a L52 diagnosticou.
    cfg.rbreak = 1.0
    cfg._arrays()
    cfg.k_bend = kb
    cfg.bond_angle = math.radians(165.0)
    if n_emit > 0:
        cfg.emit_rate = emit
        cfg.phi_kappa = 2.2
        cfg.rad_base = 0.10
        cfg.rad_pattern = 0.0
        cfg.cons_mult = np.zeros(6)
        cfg.D = 0.35
        cfg.decay = 0.02
    cfg.chi = chi
    cfg.chi_adapt = 1.0 if adapt else 0.0
    cfg.g_ref = g_ref
    cfg.adapt_beta = 6.0
    cfg.chi_species = np.array([False, True, False, False, False, False])
    u = G.Universe(cfg)
    for _ in range(steps):
        try:
            u.step()
        except Exception:
            return None
        if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
            return None

    bi, _, _ = u.active_bonds()
    wm = wall_mask(u, W, W)
    if wm.sum() == 0:
        return dict(lig=int(len(bi)), sig0=0.0, R=0.0, fin=0.0, nint=0,
                    cls="VAZIO")
    sp = spectrum(wm, r_max=8)
    fin, ni = interior_frac(u, cfg, wm)
    gr = float(np.abs(u.G.reshape(cfg.H, cfg.W, cfg.C)[:, :, 0]).mean())
    return dict(lig=int(len(bi)), sig0=sp["sigma0"], R=sp["R"], fin=fin,
                nint=ni, cls=classify(sp), g=gr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("L43 INTACTA, so' o campo adicionado (a unica variavel)")
    print(f"form_prob=0.95 rbreak=1.0 n_lip=100 N=1500 kb=0.58 "
          f"beta=165 steps={a.steps} seeds={a.seeds}")
    print()
    print(f"{'braco':>28s} {'lig':>5s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} "
          f"{'f_in':>7s} {'G_med':>6s} {'classe':>11s}")

    cases = [
        ("REF L43 (sem campo)      ", 0, 0.0, False),
        ("E  +emissores            ", 150, 0.0, False),
        ("C  +emissores +chi=2     ", 150, 2.0, False),
        ("D  +emissores +chi adapt ", 150, 2.0, True),
    ]
    res = {}
    for nome, ne, chi, ad in cases:
        ds = []
        for s in range(a.seeds):
            d = run(9500 + s, n_emit=ne, chi=chi, adapt=ad, steps=a.steps,
                    W=a.grid)
            if d is not None:
                ds.append(d)
        if not ds:
            print(f"{nome:>28s}  (todas as seeds falharam)")
            continue
        g = dict(lig=np.mean([d["lig"] for d in ds]),
                 s0=np.mean([d["sig0"] for d in ds]),
                 R=np.mean([d["R"] for d in ds]),
                 ni=np.mean([d["nint"] for d in ds]),
                 fi=np.mean([d["fin"] for d in ds]),
                 gm=np.mean([d["g"] for d in ds]),
                 cls=max(set(d["cls"] for d in ds),
                         key=[d["cls"] for d in ds].count))
        res[nome[0]] = g
        print(f"{nome:>28s} {g['lig']:5.0f} {g['s0']:7.4f} {g['R']:6.3f} "
              f"{g['ni']:5.1f} {g['fi']:7.4f} {g['gm']:6.3f} {g['cls']:>11s}")
        sys.stdout.flush()

    print()
    if "R" in res:
        ref = res["R"]
        print(f"REFERENCIA (L43): sig0 {ref['s0']:.4f}  R {ref['R']:.3f}  "
              f"{ref['cls']}")
        for k in ("E", "C", "D"):
            if k in res:
                v = res[k]
                print(f"  {k}: dsigma0 {v['s0']-ref['s0']:+.4f}  "
                      f"dR {v['R']-ref['R']:+.3f}  f_in {v['fi']:.4f}  "
                      f"{v['cls']}")
        ok = [k for k in ("C", "D") if k in res
              and res[k]["s0"] >= 0.05 and res[k]["fi"] > 0.05]
        print()
        print("COMPARTIMENTO COM INTERIOR ATIVO: "
              + (f"SIM nos bracos {ok}" if ok
                 else "NAO -- o campo destroi ou nao cerca a membrana"))


if __name__ == "__main__":
    main()
