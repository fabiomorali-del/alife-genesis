"""L56: EMISSAO PELA LIGACAO -- a fonte e' produzida pela quimica, nao injetada.

A L55 matou a L53/L54: f_in crescia com n_emit, que EU injeto. A metrica media
a injecao.

Aqui o sitio emissor e' o POLIMERO: cada ligacao de lipidio deposita sinal no
ponto medio do par (_field_emit_bonds). O numero de fontes e' o numero de
ligacoes, que e' PRODUZIDO pela quimica. Ninguem injeta fonte.

Predicao falsificavel: se f_in ainda for funcao do numero de particulas que eu
coloco, entao a metrica continua medindo injecao e a L55 estava certa em
termos gerais. Se f_in passar a depender de emit_bonds (intensidade por
ligacao) e do estado quimico (numero de ligacoes), entao a retroalimentacao
ligacao->campo->quimiotaxia->ligacao e' real.

Desenho: varredura em emit_bonds, com a MESMA populacao em todas as celulas.
A populacao nao muda. So' a constante de emissao por ligacao muda. Se o efeito
aparecer, nao pode ser injecao -- nao injetei nada de diferente.

Controle nulo: emit_bonds=0 (sem emissao). Devem dar f_in=0 e Nint~0.
"""
import argparse
import itertools
import sys
import time
from multiprocessing import Pool

import numpy as np


def trabalho(arg):
    seed, eb, gref, steps, grid = arg
    from probe_L43_mais_campo import run
    import genesis_v1 as G
    # monkey-patch: run() nao conhece emit_bonds, entao fazemos aqui
    try:
        import probe_L43_mais_campo as P
        # copiamos run com emit_bonds
        N = 1500
        n_lip, n_emit = 100, 0
        import math
        from scipy import ndimage
        from geometria_separacao import wall_mask
        from espectro_dilatacao import spectrum, classify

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
        # campo: SEM emissores injetados. So' a ligacao emite.
        cfg.emit_rate = 0.0
        cfg.emit_bonds = eb      # <<< a UNICA variavel
        cfg.phi_kappa = 2.2
        cfg.rad_base = 0.0
        cfg.rad_pattern = 0.0
        cfg.cons_mult = np.zeros(6)
        cfg.D = 0.35
        cfg.decay = 0.02
        cfg.chi = 2.0 if eb > 0 else 0.0
        cfg.chi_adapt = 1.0
        cfg.g_ref = gref
        cfg.adapt_beta = 6.0
        cfg.chi_species = np.array([False, True, False, False, False, False])
        u = G.Universe(cfg)
        for _ in range(steps):
            try:
                u.step()
            except Exception:
                return (seed, eb, gref, None, "step fail")
            if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
                return (seed, eb, gref, None, "divergiu")

        bi, _, _ = u.active_bonds()
        wm = wall_mask(u, grid, grid)
        if wm.sum() == 0:
            return (seed, eb, gref, dict(lig=len(bi), sig0=0.0, R=0.0, fin=0.0,
                                         nint=0, cls="VAZIO", g=0.0), None)
        sp = spectrum(wm, r_max=8)
        # fracao interna
        W, H, C = cfg.W, cfg.H, cfg.C
        lab, n = ndimage.label(~wm, structure=np.ones((3, 3)))
        fin = 0.0
        ni = 0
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
        return (seed, eb, gref, dict(lig=len(bi), sig0=sp["sigma0"], R=sp["R"],
                                     fin=fin, nint=ni, cls=classify(sp), g=gr), None)
    except Exception as e:
        return (seed, eb, gref, None, repr(e)[:100])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nproc", type=int, default=12)
    a = ap.parse_args()

    ebs = [0.0, 0.5, 2.0, 8.0]
    grefs = [1.5]
    tarefas = [(9500 + s, eb, gr, a.steps, a.grid)
               for eb, gr in itertools.product(ebs, grefs)
               for s in range(a.seeds)]

    print("EMISSAO PELA LIGACAO: fonte produzida pela quimica, nao injetada")
    print(f"populacao FIXA (n_lip=100, n_emit=0) -- so' emit_bonds varia")
    print(f"grid={a.grid} steps={a.steps} seeds={a.seeds} nproc={a.nproc}")
    print()

    t0 = time.time()
    with Pool(a.nproc) as p:
        saida = list(p.imap_unordered(trabalho, tarefas))
    el = time.time() - t0
    print(f"{len(tarefas)} tarefas em {el:.0f}s ({el/len(tarefas):.1f}s/tarefa)")
    print()

    cel = {}
    falhas = []
    for seed, eb, gr, d, err in saida:
        if d is None:
            falhas.append((seed, eb, err))
            continue
        cel.setdefault(eb, []).append(d)
    if falhas:
        print(f"{len(falhas)} falhas; exemplo: {falhas[0]}")
        print()

    print(f"{'emit_bonds':>10s} {'lig':>5s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} "
          f"{'f_in':>8s} {'sd':>7s} {'G_med':>6s} {'classe':>11s}")
    for eb in ebs:
        ds = cel.get(eb, [])
        if not ds:
            print(f"{eb:10.1f}  (vazio)")
            continue
        fi = np.array([d["fin"] for d in ds])
        print(f"{eb:10.1f} {np.mean([d['lig'] for d in ds]):5.0f} "
              f"{np.mean([d['sig0'] for d in ds]):7.4f} "
              f"{np.mean([d['R'] for d in ds]):6.3f} "
              f"{np.mean([d['nint'] for d in ds]):5.1f} {fi.mean():8.4f} "
              f"{fi.std(ddof=1) if len(fi) > 1 else 0:7.4f} "
              f"{np.mean([d['g'] for d in ds]):6.3f} "
              f"{max(set(d['cls'] for d in ds), key=[d['cls'] for d in ds].count):>11s}")
        sys.stdout.flush()

    print()
    zero = cel.get(0.0, [])
    alto = cel.get(8.0, [])
    if zero and alto:
        z = np.array([d["fin"] for d in zero])
        h = np.array([d["fin"] for d in alto])
        print(f"CONTROLE nulo (emit_bonds=0): f_in {z.mean():.4f} +- "
              f"{z.std(ddof=1) if len(z)>1 else 0:.4f}")
        print(f"MAXIMO    (emit_bonds=8): f_in {h.mean():.4f} +- "
              f"{h.std(ddof=1) if len(h)>1 else 0:.4f}")
        if h.mean() > 10 * max(z.mean(), 1e-9):
            print("=> A FONTE E' PRODUZIDA PELA QUIMICA: f_in aparece sem")
            print("   nenhuma fonte injetada. A populacao nunca mudou.")
        else:
            print("=> NAO: mesmo sem injetar fonte, f_in nao aparece.")


if __name__ == "__main__":
    main()
