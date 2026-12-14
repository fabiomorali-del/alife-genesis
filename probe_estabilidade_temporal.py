"""L59: o regime de campo alto e' ESTAVEL no tempo, ou o campo explode?

L58 mostrou emit=16 dando f_in=0.1134 e sigma0=0.7380 (o melhor de tudo).
Mas 3000 passos e' arbitrario e G=1.882 pode estar crescendo sem limite.
Se o campo cresce, o resultado e' transitorio: em mais tempo a membrana
rompe ou colapsa.

Desenho: mesma simulacao (emit=16, sem adaptacao), medida em 5 janelas
temporais: 1000, 2000, 3000, 5000, 8000 passos. 6 seeds cada.

Criterio de estabilidade:
  - G_med nao cresce mais que linearmente
  - f_in e sigma0 estaveis nas ultimas 3 janelas
  - nenhuma seed diverge

Controle: emit=0 medido nas mesmas janelas (para saber se a deriva e' do
campo ou da fisica base).
"""
import argparse
import itertools
import sys
import time
from multiprocessing import Pool

import numpy as np


def trabalho(arg):
    seed, eb, steps, grid = arg
    import math
    import genesis_v1 as G
    from scipy import ndimage
    from geometria_separacao import wall_mask
    from espectro_dilatacao import spectrum, classify
    try:
        N, n_lip = 1500, 100
        cfg = G.CosmologyConfig(seed=seed, form_prob=0.95, W=grid, H=grid)
        cfg.pop = np.array([N - n_lip, n_lip, 0, 0, 0, 0], dtype=np.int64)
        cfg.N = int(cfg.pop.sum())
        cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
        cfg.l0 = np.full((6, 6), 0.040)
        cfg.Eact = np.zeros((6, 6))
        cfg.Ebond = np.full((6, 6), 4.0)
        cfg.rbind = 0.046
        cfg.rbreak = 1.0
        cfg._arrays()
        cfg.k_bend = 0.58
        cfg.bond_angle = math.radians(165.0)
        cfg.emit_rate = 0.0
        cfg.emit_bonds = eb
        cfg.phi_kappa = 2.2
        cfg.rad_base = 0.0
        cfg.rad_pattern = 0.0
        cfg.cons_mult = np.zeros(6)
        cfg.D = 0.35
        cfg.decay = 0.02
        cfg.chi = 2.0 if eb > 0 else 0.0
        cfg.chi_adapt = 0.0
        cfg.g_ref = 1.5
        cfg.adapt_beta = 6.0
        cfg.chi_species = np.array([False, True, False, False, False, False])
        u = G.Universe(cfg)
        for _ in range(steps):
            try:
                u.step()
            except Exception:
                return (seed, eb, steps, None, "step")
            if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
                return (seed, eb, steps, None, "div")
        bi, _, _ = u.active_bonds()
        wm = wall_mask(u, grid, grid)
        if wm.sum() == 0:
            return (seed, eb, steps, dict(lig=len(bi), sig0=0.0, R=0.0, fin=0.0,
                                          nint=0, cls="VAZIO", g=0.0), None)
        sp = spectrum(wm, r_max=8)
        W, H, C = cfg.W, cfg.H, cfg.C
        lab, n = ndimage.label(~wm, structure=np.ones((3, 3)))
        fin, ni = 0.0, 0
        if n > 0:
            border = set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1])
            border.discard(0)
            Gm = u.G.reshape(H, W, C)
            tot = float(Gm[:, :, 0].sum())
            if tot > 0:
                ins = 0.0
                for k in range(1, n + 1):
                    if k in border:
                        continue
                    ni += 1
                    ins += float(Gm[:, :, 0][lab == k].sum())
                fin = ins / tot
        gr = float(np.abs(u.G.reshape(H, W, C)[:, :, 0]).mean())
        return (seed, eb, steps, dict(lig=len(bi), sig0=sp["sigma0"], R=sp["R"],
                                      fin=fin, nint=ni, cls=classify(sp), g=gr), None)
    except Exception as e:
        return (seed, eb, steps, None, repr(e)[:80])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nproc", type=int, default=16)
    a = ap.parse_args()

    janelas = [1000, 2000, 3000, 5000, 8000]
    ebs = [0.0, 16.0]
    tarefas = [(9500 + s, eb, st, a.grid)
               for eb, st in itertools.product(ebs, janelas)
               for s in range(a.seeds)]
    print("O REGIME DE CAMPO ALTO E' ESTAVEL NO TEMPO?")
    print(f"emit{{0,16}} x janelas{janelas} x {a.seeds} seeds = {len(tarefas)} tarefas")
    print()

    t0 = time.time()
    with Pool(a.nproc) as p:
        saida = []
        for i, r in enumerate(p.imap_unordered(trabalho, tarefas), 1):
            saida.append(r)
            if i % 10 == 0:
                el = time.time() - t0
                print(f"  [{i}/{len(tarefas)}] {el:.0f}s")
                sys.stdout.flush()
    el = time.time() - t0
    print(f"\n{len(tarefas)} tarefas em {el:.0f}s ({el/len(tarefas):.1f}s/tarefa)")
    print()

    cel = {}
    div = {}
    for seed, eb, st, d, err in saida:
        if d is None:
            div[(eb, st)] = div.get((eb, st), 0) + 1
        else:
            cel.setdefault((eb, st), []).append(d)

    for eb in ebs:
        print(f"--- emit_bonds = {eb:.1f} ---")
        print(f"{'steps':>6s} {'n':>3s} {'div':>4s} {'G_med':>7s} {'sig0':>7s} "
              f"{'R':>6s} {'Nint':>5s} {'f_in':>8s} {'sd':>7s} {'classe':>11s}")
        for st in janelas:
            ds = cel.get((eb, st), [])
            nd = div.get((eb, st), 0)
            if not ds:
                print(f"{st:6d} {0:3d} {nd:4d}  (todas falharam)")
                continue
            fi = np.array([d["fin"] for d in ds])
            print(f"{st:6d} {len(ds):3d} {nd:4d} "
                  f"{np.mean([d['g'] for d in ds]):7.3f} "
                  f"{np.mean([d['sig0'] for d in ds]):7.4f} "
                  f"{np.mean([d['R'] for d in ds]):6.3f} "
                  f"{np.mean([d['nint'] for d in ds]):5.1f} "
                  f"{fi.mean():8.4f} "
                  f"{fi.std(ddof=1) if len(fi)>1 else 0:7.4f} "
                  f"{max(set(d['cls'] for d in ds), key=[d['cls'] for d in ds].count):>11s}")
            sys.stdout.flush()
        print()

    # veredito no braco de campo alto
    print("VEREDITO (emit=16):")
    for st in janelas:
        ds = cel.get((16.0, st), [])
        if ds:
            g = np.mean([d["g"] for d in ds])
            f = np.mean([d["fin"] for d in ds])
            s = np.mean([d["sig0"] for d in ds])
            print(f"  {st:5d}: G {g:6.3f}  f_in {f:.4f}  sig0 {s:.4f}")
    ult = [st for st in janelas if cel.get((16.0, st))]
    if len(ult) >= 3:
        gs = [np.mean([d["g"] for d in cel[(16.0, st)]]) for st in ult[-3:]]
        fs = [np.mean([d["fin"] for d in cel[(16.0, st)]]) for st in ult[-3:]]
        ss = [np.mean([d["sig0"] for d in cel[(16.0, st)]]) for st in ult[-3:]]
        print()
        print(f"  G nas ultimas 3 janelas: {['%.3f'%x for x in gs]}")
        print(f"  f_in nas ultimas 3:      {['%.4f'%x for x in fs]}")
        print(f"  sigma0 nas ultimas 3:    {['%.4f'%x for x in ss]}")
        if max(gs) <= 1.5 * min(gs) and max(fs) <= 1.5 * max(min(fs), 1e-9):
            print("  => ESTAVEL: campo e f_in saturaram. O resultado nao e' transitorio.")
        elif gs[-1] > 1.5 * gs[0]:
            print("  => INSTAVEL: o campo cresce com o tempo. f_in pode ser transitorio.")
        else:
            print("  => DEGRADA: a estrutura se desfaz com o tempo.")
        if max(ss) > 2 * min(ss) or min(ss) < 0.1:
            print("     ATENCAO: sigma0 varia muito -- a membrana nao e' persistente.")


if __name__ == "__main__":
    main()
