"""O espectral substitui o explicito sem mudar a FISICA?

O teste de conservacao (`difusao_espectral.py`) prova que o operador e' exato
para um campo isolado. Mas o que importa para a L61 e' outra coisa: rodar o
UNIVERSO com um solver e com outro, e ver se o resultado fisico (f_in, sigma0,
Nint, ligacoes) muda.

Se mudar, o resultado da L58/L61 depende do erro numerico da difusao e nao da
fisica -- e nenhum dos dois numeros vale. Se nao mudar, o espectral e' um
drop-in mais rapido.

Metodo: monkeypatch de `genesis_v1._diffuse` para a versao espectral, rodando
os MESMOS seeds. O patch e' revertido no fim.
"""
import argparse
import math
import sys
import time
from multiprocessing import Pool

import numpy as np


# ---------------------------------------------------------------- patch global
def instalar_espectral():
    """Troca _diffuse pela versao espectral. Devolve o original."""
    import genesis_v1 as G
    from difusao_espectral import DifusaoEspectral

    original = G._diffuse
    cache = {}

    def _diffuse_espectral(G_, Gn, W, H, C, D, decay, dt, nsub, wall, k_bar, L):
        if k_bar > 0.0 or (wall is not None and wall.any() > 0.0):
            # parede ativa: condutividade varia no espaco, Fourier nao vale.
            return original(G_, Gn, W, H, C, D, decay, dt, nsub, wall, k_bar, L)
        key = (W, H, C, D, decay, dt, L)
        op = cache.get(key)
        if op is None:
            op = DifusaoEspectral(W, H, C, L=L, D=D, decay=decay, dt=dt)
            cache[key] = op
        op.passo(G_)

    G._diffuse = _diffuse_espectral
    return original


def rodar(arg):
    seed, eb, grid, solver, maxsteps, tol = arg
    try:
        import genesis_v1 as G
        # Blindagem: o pool reutiliza workers, e `instalar_espectral` e' GLOBAL no
        # modulo. Sem restaurar o original no inicio, uma tarefa "explicito" que
        # cai num worker que ja rodou "espectral" roda com o solver ERRADO.
        original = instalar_espectral()
        try:
            G._diffuse = original
            if solver == "espectral":
                instalar_espectral()
            return _rodar_um(seed, eb, grid, solver, maxsteps, tol)
        finally:
            G._diffuse = original
    except Exception as e:
        return (seed, eb, solver, None, repr(e)[:90])


def _rodar_um(seed, eb, grid, solver, maxsteps, tol):
    try:
        import genesis_v1 as G
        from scipy import ndimage
        from geometria_separacao import wall_mask
        from espectro_dilatacao import spectrum, classify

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

        C = cfg.C
        t = 0
        while t < maxsteps:
            passo = min(500, maxsteps - t)
            for _ in range(passo):
                try:
                    u.step()
                except Exception:
                    return (seed, eb, solver, None, "step")
                if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
                    return (seed, eb, solver, None, "div")
            t += passo
            if eb <= 0:
                if t >= maxsteps:
                    break
                continue
            Gm = u.G.reshape(grid, grid, C)[:, :, 0]
            geq = u.n_bonds * eb / cfg.decay
            if geq > 0 and Gm.sum() / geq > tol:
                break

        bi, _, _ = u.active_bonds()
        wm = wall_mask(u, grid, grid)
        Gm = u.G.reshape(grid, grid, C)[:, :, 0]
        geq = u.n_bonds * eb / cfg.decay if eb > 0 else 0.0
        feq = Gm.sum() / geq if geq > 0 else 0.0
        sp = spectrum(wm, r_max=8)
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
        d = {"lig": len(bi), "sig0": sp["sigma0"], "R": sp["R"], "fin": fin,
             "nint": ni, "cls": classify(sp), "t": t, "feq": feq,
             "gm": float(np.abs(Gm).mean())}
        return (seed, eb, solver, d, None)
    except Exception as e:
        return (seed, eb, solver, None, repr(e)[:90])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maxsteps", type=int, default=40000)
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nproc", type=int, default=16)
    ap.add_argument("--tol", type=float, default=0.95)
    a = ap.parse_args()

    ebs = [0.0, 1.0, 4.0, 16.0]
    tarefas = []
    for eb in ebs:
        for s in range(a.seeds):
            for solver in ("explicito", "espectral"):
                tarefas.append((9500 + s, eb, a.grid, solver, a.maxsteps, a.tol))

    print("EXPLICITO vs ESPECTRAL -- mesma fisica?")
    print(f"{len(ebs)} intensidades x {a.seeds} seeds x 2 solvers = {len(tarefas)} tarefas")
    print()

    t0 = time.time()
    with Pool(a.nproc) as p:
        saida = []
        for i, r in enumerate(p.imap_unordered(rodar, tarefas), 1):
            saida.append(r)
            if i % 8 == 0:
                el = time.time() - t0
                print(f"  [{i}/{len(tarefas)}] {el:.0f}s")
                sys.stdout.flush()
    el = time.time() - t0
    print(f"\n{len(tarefas)} tarefas em {el:.0f}s\n")

    res = {}
    for seed, eb, solver, d, err in saida:
        res.setdefault((eb, solver), []).append(d)

    # Tarefas que falharam nao entram na tabela. Sem contar, "delta=0" e'
    # indistinguivel de "as duas condicoes falharam e sobraram 0 amostras".
    falhas = {}
    for seed, eb, solver, d, err in saida:
        if d is None:
            falhas.setdefault((eb, solver), []).append((seed, err))
    if falhas:
        print("FALHAS (descartadas da tabela):")
        for (eb, solver), lst in sorted(falhas.items()):
            print(f"  emit={eb:5.2f} {solver:>10s}: {len(lst)} falhas -> "
                  + "; ".join(f"seed{s}:{e}" for s, e in lst[:3]))
        print()
    else:
        print("FALHAS: nenhuma (todas as tarefas produziram dados)\n")

    print(f"{'emit':>6s} {'solver':>10s} {'n':>3s} {'t_relax':>8s} {'G_med':>7s} "
          f"{'sig0':>7s} {'R':>6s} {'Nint':>5s} {'f_in':>8s} {'sd':>7s}")
    for eb in ebs:
        for solver in ("explicito", "espectral"):
            ds = [d for d in res.get((eb, solver), []) if d is not None]
            if not ds:
                print(f"{eb:6.2f} {solver:>10s}  0  (falhou)")
                continue
            fi = np.array([d["fin"] for d in ds])
            print(f"{eb:6.2f} {solver:>10s} {len(ds):3d} "
                  f"{np.mean([d['t'] for d in ds]):8.0f} "
                  f"{np.mean([d['gm'] for d in ds]):7.4f} "
                  f"{np.mean([d['sig0'] for d in ds]):7.4f} "
                  f"{np.mean([d['R'] for d in ds]):6.3f} "
                  f"{np.mean([d['nint'] for d in ds]):5.1f} "
                  f"{fi.mean():8.4f} "
                  f"{fi.std(ddof=1) if len(fi) > 1 else 0:7.4f}")

    print()
    print("DIFERENCA POR INTENSIDADE (espectral - explicito):")
    from scipy import stats
    for eb in ebs:
        a_ = [d["fin"] for d in res.get((eb, "explicito"), []) if d]
        b_ = [d["fin"] for d in res.get((eb, "espectral"), []) if d]
        if len(a_) > 1 and len(b_) > 1:
            t_, p_ = stats.ttest_ind(a_, b_)
            print(f"  emit={eb:5.2f}: f_in exp={np.mean(a_):.4f} "
                  f"esp={np.mean(b_):.4f} delta={np.mean(b_)-np.mean(a_):+.4f} "
                  f"t={t_:+.2f} p={p_:.3f}")
            sa = [d["sig0"] for d in res.get((eb, "explicito"), []) if d]
            sb = [d["sig0"] for d in res.get((eb, "espectral"), []) if d]
            t2, p2 = stats.ttest_ind(sa, sb)
            print(f"           sig0 exp={np.mean(sa):.4f} esp={np.mean(sb):.4f} "
                  f"t={t2:+.2f} p={p2:.3f}")


if __name__ == "__main__":
    main()
