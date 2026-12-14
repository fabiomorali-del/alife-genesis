"""L61: a curva de emit_bonds sobrevive no ESTADO ESTACIONARIO?

L60 mostrou que a curva da L58 foi medida em estado transiente: em 3000 passos
emit=16 estava a 0.39 da saturacao, enquanto emit baixo ja' saturava. Comparar
celulas em fases diferentes de relaxacao e' comparar coisas diferentes.

Aqui cada celula roda ATE' G_total/G_eq > 0.95 (ou um teto de passos), e so'
entao mede f_in, sigma0, Nint. G_eq = n_bonds*emit_bonds/decay.

Se o plato (0.066) e o salto (0.113) sobreviverem, o resultado e' real.
Se sumirem, eram transientes.

Controle: emit=0 roda ate' o mesmo teto (G_eq=0, nunca converge) -- e' o nulo.
"""
import argparse
import itertools
import sys
import time
from multiprocessing import Pool

import numpy as np


def trabalho(arg):
    seed, eb, maxsteps, grid, tol, decay, D, k_bar = arg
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
        cfg.D = D
        cfg.decay = decay
        cfg.k_bar = k_bar
        cfg.chi = 2.0 if eb > 0 else 0.0
        cfg.chi_adapt = 0.0
        cfg.g_ref = 1.5
        cfg.adapt_beta = 6.0
        cfg.chi_species = np.array([False, True, False, False, False, False])
        u = G.Universe(cfg)

        C = cfg.C
        convergiu = False
        t = 0
        # roda ate' G_total/G_eq > tol (checando a cada 500 passos)
        while t < maxsteps:
            passo = min(500, maxsteps - t)
            for _ in range(passo):
                try:
                    u.step()
                except Exception:
                    return (seed, eb, None, "step")
                if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
                    return (seed, eb, None, "div")
            t += passo
            if eb <= 0:
                if t >= maxsteps:
                    break
                continue
            Gm = u.G.reshape(grid, grid, C)[:, :, 0]
            geq = u.n_bonds * eb / cfg.decay
            if geq > 0 and Gm.sum() / geq > tol:
                convergiu = True
                break

        bi, _, _ = u.active_bonds()
        wm = wall_mask(u, grid, grid)
        Gm = u.G.reshape(grid, grid, C)[:, :, 0]
        geq = u.n_bonds * eb / cfg.decay if eb > 0 else 0.0
        frac_eq = Gm.sum() / geq if geq > 0 else 0.0
        if wm.sum() == 0:
            return (seed, eb, dict(lig=len(bi), sig0=0.0, R=0.0, fin=0.0,
                                   nint=0, cls="VAZIO", g=0.0, t=t,
                                   conv=convergiu, feq=frac_eq), None)
        sp = spectrum(wm, r_max=8)
        W, H = cfg.W, cfg.H
        lab, n = ndimage.label(~wm, structure=np.ones((3, 3)))
        fin, ni = 0.0, 0
        if n > 0:
            border = set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1])
            border.discard(0)
            tot = float(Gm.sum())
            if tot > 0:
                ins = 0.0
                for k in range(1, n + 1):
                    if k in border:
                        continue
                    ni += 1
                    ins += float(Gm[lab == k].sum())
                fin = ins / tot
        return (seed, eb, dict(lig=len(bi), sig0=sp["sigma0"], R=sp["R"],
                               fin=fin, nint=ni, cls=classify(sp),
                               g=float(np.abs(Gm).mean()), t=t,
                               conv=convergiu, feq=frac_eq), None)
    except Exception as e:
        return (seed, eb, None, repr(e)[:80])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maxsteps", type=int, default=40000)
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nproc", type=int, default=16)
    ap.add_argument("--tol", type=float, default=0.95)
    ap.add_argument("--decay", type=float, default=0.02)
    ap.add_argument("--D", type=float, default=0.35)
    ap.add_argument("--k-bar", dest="k_bar", type=float, default=0.0)
    a = ap.parse_args()

    ebs = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
    tarefas = [(9500 + s, eb, a.maxsteps, a.grid, a.tol, a.decay, a.D, a.k_bar)
               for eb in ebs for s in range(a.seeds)]
    print("CURVA NO ESTADO ESTACIONARIO (G_total/G_eq > %.2f)" % a.tol)
    print(f"{len(ebs)} intensidades x {a.seeds} seeds, teto {a.maxsteps} passos")
    print(f"grid={a.grid}  D={a.D}  decay={a.decay}  k_bar={a.k_bar}")
    print()

    t0 = time.time()
    with Pool(a.nproc) as p:
        saida = []
        for i, r in enumerate(p.imap_unordered(trabalho, tarefas), 1):
            saida.append(r)
            if i % 8 == 0:
                el = time.time() - t0
                print(f"  [{i}/{len(tarefas)}] {el:.0f}s")
                sys.stdout.flush()
    el = time.time() - t0
    print(f"\n{len(tarefas)} tarefas em {el:.0f}s ({el/len(tarefas):.1f}s/tarefa)")
    print()

    cel = {}
    fal = {}
    for seed, eb, d, err in saida:
        if d is None:
            fal[eb] = fal.get(eb, 0) + 1
        else:
            cel.setdefault(eb, []).append(d)

    print(f"{'emit':>6s} {'n':>3s} {'fal':>4s} {'t_relax':>8s} {'conv':>5s} "
          f"{'G_eq':>6s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} {'f_in':>8s} "
          f"{'sd':>7s} {'classe':>11s}")
    for eb in ebs:
        ds = cel.get(eb, [])
        if not ds:
            print(f"{eb:6.2f}  0 {fal.get(eb,0):4d}  (todas falharam)")
            continue
        fi = np.array([d["fin"] for d in ds])
        print(f"{eb:6.2f} {len(ds):3d} {fal.get(eb,0):4d} "
              f"{np.mean([d['t'] for d in ds]):8.0f} "
              f"{sum(d['conv'] for d in ds)}/{len(ds)}  "
              f"{np.mean([d['feq'] for d in ds]):6.2f} "
              f"{np.mean([d['sig0'] for d in ds]):7.4f} "
              f"{np.mean([d['R'] for d in ds]):6.3f} "
              f"{np.mean([d['nint'] for d in ds]):5.1f} "
              f"{fi.mean():8.4f} "
              f"{fi.std(ddof=1) if len(fi)>1 else 0:7.4f} "
              f"{max(set(d['cls'] for d in ds), key=[d['cls'] for d in ds].count):>11s}")
        sys.stdout.flush()

    print()
    print("COMPARACAO COM A L58 (medida em 3000 passos, transiente):")
    print("  L58: 0.0000 0.0383 0.0784 0.0645 0.0551 0.0619 0.0711 0.1134")
    cur = [np.mean([d["fin"] for d in cel.get(eb, [])]) if cel.get(eb) else float("nan")
           for eb in ebs]
    print("  L61: " + " ".join("%.4f" % v for v in cur))
    if all(v == v for v in cur):
        from scipy import stats
        r, p = stats.spearmanr(ebs, cur)
        print(f"  Spearman emit x f_in: rho={r:+.3f} p={p:.4f}")


if __name__ == "__main__":
    main()
