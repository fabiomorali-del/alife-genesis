"""L58: a curva de emit_bonds SEM adaptacao -- cresce, satura ou explode?

L57 achou: sem adaptacao, f_in=0.0711+-0.0313 t=+6.4 com emit_bonds=8.
Ficaram duas pendencias:
  (a) so' um ponto de intensidade -- falta a curva
  (b) Nint=30 com sigma0=0.34 MEMBRANA: a L55 dizia que Nint alto vinha de
      fragmentacao (sigma0 cai). Aqui nao caiu. Precisa ser testado.

Desenho: 7 intensidades x 8 seeds, SEM adaptacao, populacao fixa.
Mede ao mesmo tempo: forma da curva (satura?) e Nint vs sigma0 no regime.

Se f_in saturar, ha' um teto fisico -- e o teto e' a resposta.
Se crescer sem limite, o sistema tem instabilidade e a "membrana" e' artefato.
Se Nint subir enquanto sigma0 fica constante, entao Nint NAO e' fragmentacao
neste regime, e a L55 era especifica da injecao.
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
        cfg.chi_adapt = 0.0          # <<< SEM adaptacao (L57)
        cfg.g_ref = 1.5
        cfg.adapt_beta = 6.0
        cfg.chi_species = np.array([False, True, False, False, False, False])
        u = G.Universe(cfg)
        for _ in range(steps):
            try:
                u.step()
            except Exception:
                return (seed, eb, None, "step")
            if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
                return (seed, eb, None, "div")
        bi, _, _ = u.active_bonds()
        wm = wall_mask(u, grid, grid)
        if wm.sum() == 0:
            return (seed, eb, dict(lig=len(bi), sig0=0.0, R=0.0, fin=0.0,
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
        return (seed, eb, dict(lig=len(bi), sig0=sp["sigma0"], R=sp["R"],
                               fin=fin, nint=ni, cls=classify(sp), g=gr), None)
    except Exception as e:
        return (seed, eb, None, repr(e)[:80])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nproc", type=int, default=16)
    a = ap.parse_args()

    ebs = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
    tarefas = [(9500 + s, eb, a.steps, a.grid)
               for eb in ebs for s in range(a.seeds)]
    print("CURVA de emit_bonds SEM adaptacao -- satura ou explode?")
    print(f"populacao fixa, {len(ebs)} intensidades x {a.seeds} seeds, "
          f"steps={a.steps}")
    print()

    t0 = time.time()
    with Pool(a.nproc) as p:
        saida = list(p.imap_unordered(trabalho, tarefas))
    el = time.time() - t0
    print(f"{len(tarefas)} tarefas em {el:.0f}s ({el/len(tarefas):.1f}s/tarefa)")
    print()

    cel = {}
    fal = []
    for seed, eb, d, err in saida:
        if d is None:
            fal.append((seed, eb, err))
        else:
            cel.setdefault(eb, []).append(d)
    if fal:
        print(f"{len(fal)} falhas; exemplo: {fal[0]}")
        print()

    print(f"{'emit':>6s} {'lig':>5s} {'sig0':>7s} {'sd':>6s} {'R':>6s} "
          f"{'Nint':>5s} {'f_in':>8s} {'sd':>7s} {'t':>6s} {'G':>6s} {'classe':>11s}")
    cur = {}
    for eb in ebs:
        ds = cel.get(eb, [])
        if not ds:
            continue
        fi = np.array([d["fin"] for d in ds])
        s0 = np.array([d["sig0"] for d in ds])
        ni = np.array([d["nint"] for d in ds], float)
        cur[eb] = (fi.mean(), fi.std(ddof=1) if len(fi) > 1 else 0.0,
                   s0.mean(), ni.mean())
        se = cur[eb][1] / np.sqrt(len(fi))
        t = fi.mean() / se if se > 0 else 0.0
        print(f"{eb:6.2f} {np.mean([d['lig'] for d in ds]):5.0f} {s0.mean():7.4f} "
              f"{s0.std(ddof=1) if len(s0)>1 else 0:6.4f} "
              f"{np.mean([d['R'] for d in ds]):6.3f} {ni.mean():5.1f} "
              f"{fi.mean():8.4f} {cur[eb][1]:7.4f} {t:6.1f} "
              f"{np.mean([d['g'] for d in ds]):6.3f} "
              f"{max(set(d['cls'] for d in ds), key=[d['cls'] for d in ds].count):>11s}")
        sys.stdout.flush()

    print()
    ks = [k for k in ebs if k in cur]
    if len(ks) >= 4:
        f = [cur[k][0] for k in ks]
        print("FORMA DA CURVA (f_in por emit_bonds):")
        for k in ks:
            bar = "#" * int(70 * cur[k][0] / max(max(f), 1e-9))
            print(f"  {k:6.2f} {cur[k][0]:8.4f} |{bar}")
        # saturou?
        n_last = max(1, len(ks) // 3)
        ini = np.mean(f[-2*n_last:-n_last]) if len(f) >= 2*n_last else f[-2]
        fim = np.mean(f[-n_last:])
        print()
        print(f"  media do terco final {fim:.4f} vs anterior {ini:.4f} "
              f"(razao {fim/max(ini,1e-12):.2f})")
        if fim <= 1.25 * ini:
            print("  => SATURA. Ha' um teto fisico.")
        elif fim <= 2.0 * ini:
            print("  => cresce devagar -- sublinear.")
        else:
            print("  => CRESCE. Sem teto nesta faixa; testar estabilidade.")

        # Nint vs sigma0 neste regime
        ni = [cur[k][3] for k in ks]
        s0 = [cur[k][2] for k in ks]
        from scipy import stats
        r, p = stats.spearmanr(s0, ni)
        print()
        print(f"  Nint x sigma0 (neste regime): rho={r:+.3f} p={p:.4f}")
        if p > 0.10:
            print("  => Nint NAO acompanha queda de sigma0 aqui.")
            print("     A fragmentacao da L55 era especifica da injecao de emissores,")
            print("     nao propriedade geral de Nint.")
        else:
            print("  => Nint acompanha sigma0 -- mesmo artefato da L55.")


if __name__ == "__main__":
    main()
