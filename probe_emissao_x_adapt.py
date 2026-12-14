"""L57: a emissao por ligacao precisa da ADAPTACAO, ou funciona sozinha?

L56 achou: com populacao fixa, f_in vai de 0 a 0.1122 em funcao de emit_bonds.
Mas nao testou se o elo e' a adaptacao de receptor (chi_adapt) ou a emissao
sozinha. Isso decide se e' mecanismo ou coincidencia.

Fatorial 2x2: emit_bonds {0, 8} x chi_adapt {0, 1}, com chi=2 sempre que ha'
campo. Populacao fixa em todas as celulas (N=1500, n_lip=100, n_emit=0).

Se o efeito so' aparecer com adapt=1:
   o mecanismo e' ligacao -> campo -> ANEL -> membrana -> mais ligacao.
   E' a cadeia da L53 com a fonte trocada, e fecha a L56.
Se aparecer com adapt=0:
   e' so' quimiotaxia comum reagindo a um campo de ligacoes. Menos novo,
   mas ainda nao injetado.

8 seeds por celula para resolver a bimodalidade da L54.
"""
import argparse
import itertools
import sys
import time
from multiprocessing import Pool

import numpy as np


def trabalho(arg):
    seed, eb, adapt, gref, steps, grid = arg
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
        cfg.chi_adapt = 1.0 if adapt else 0.0
        cfg.g_ref = gref
        cfg.adapt_beta = 6.0
        cfg.chi_species = np.array([False, True, False, False, False, False])
        u = G.Universe(cfg)
        for _ in range(steps):
            try:
                u.step()
            except Exception:
                return (seed, eb, adapt, None, "step")
            if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
                return (seed, eb, adapt, None, "div")
        bi, _, _ = u.active_bonds()
        wm = wall_mask(u, grid, grid)
        if wm.sum() == 0:
            return (seed, eb, adapt, dict(lig=len(bi), sig0=0.0, R=0.0,
                                          fin=0.0, nint=0, cls="VAZIO"), None)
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
        return (seed, eb, adapt, dict(lig=len(bi), sig0=sp["sigma0"], R=sp["R"],
                                      fin=fin, nint=ni, cls=classify(sp)), None)
    except Exception as e:
        return (seed, eb, adapt, None, repr(e)[:90])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nproc", type=int, default=16)
    a = ap.parse_args()

    tarefas = [(9500 + s, eb, ad, 1.5, a.steps, a.grid)
               for eb, ad in itertools.product([0.0, 8.0], [0, 1])
               for s in range(a.seeds)]
    print("A EMISSAO POR LIGACAO PRECISA DA ADAPTACAO?")
    print(f"fatorial emit_bonds{{0,8}} x adapt{{0,1}}, populacao fixa, "
          f"{a.seeds} seeds")
    print()

    t0 = time.time()
    with Pool(a.nproc) as p:
        saida = list(p.imap_unordered(trabalho, tarefas))
    el = time.time() - t0
    print(f"{len(tarefas)} tarefas em {el:.0f}s ({el/len(tarefas):.1f}s/tarefa)")
    print()

    cel = {}
    fal = []
    for seed, eb, ad, d, err in saida:
        if d is None:
            fal.append((seed, eb, ad, err))
        else:
            cel.setdefault((eb, ad), []).append(d)
    if fal:
        print(f"{len(fal)} falhas; exemplo: {fal[0]}")
        print()

    print(f"{'emit':>5s} {'adapt':>6s} {'lig':>5s} {'sig0':>7s} {'R':>6s} "
          f"{'Nint':>5s} {'f_in':>8s} {'sd':>7s} {'classe':>11s}")
    tab = {}
    for eb, ad in itertools.product([0.0, 8.0], [0, 1]):
        ds = cel.get((eb, ad), [])
        if not ds:
            print(f"{eb:5.1f} {ad:6d}  (vazio)")
            continue
        fi = np.array([d["fin"] for d in ds])
        tab[(eb, ad)] = fi
        print(f"{eb:5.1f} {ad:6d} {np.mean([d['lig'] for d in ds]):5.0f} "
              f"{np.mean([d['sig0'] for d in ds]):7.4f} "
              f"{np.mean([d['R'] for d in ds]):6.3f} "
              f"{np.mean([d['nint'] for d in ds]):5.1f} {fi.mean():8.4f} "
              f"{fi.std(ddof=1) if len(fi)>1 else 0:7.4f} "
              f"{max(set(d['cls'] for d in ds), key=[d['cls'] for d in ds].count):>11s}")
        sys.stdout.flush()

    print()
    print("DECOMPOSICAO (f_in):")
    for (eb, ad), v in sorted(tab.items()):
        print(f"  emit {eb:.0f} adapt {ad}: {v.mean():.4f}")
    if (8.0, 1) in tab and (8.0, 0) in tab and (0.0, 1) in tab:
        a8, b8 = tab[(8.0, 1)], tab[(8.0, 0)]
        print()
        print(f"  emissao COM adaptacao: {a8.mean():.4f}")
        print(f"  emissao SEM adaptacao: {b8.mean():.4f}")
        if a8.mean() > 2 * max(b8.mean(), 1e-9):
            print("  => A ADAPTACAO E' O ELO. Sem ela a emissao nao cerca.")
            print("     Cadeia: ligacao -> campo -> ANEL -> membrana -> ligacao.")
        elif a8.mean() > 0 and b8.mean() > 0.5 * a8.mean():
            print("  => AMBOS. A adaptacao amplifica mas nao e' necessaria.")
        else:
            print("  => A ADAPTACAO NAO E' O ELO -- o efeito vem da emissao so'.")


if __name__ == "__main__":
    main()
