"""L49d: adaptacao NO MOTOR -- o anel aparece agora?

BUG ANTERIOR: eu somava em u.F e chamava u.step(), mas step() COMECA com
_forces(...) que SOBRESCREVE F. Minha forca morria antes de _integrate.
Por isso as 9 celulas da varredura deram numeros identicos ate' a 3a casa:
nenhuma delas aplicava forca alguma. Era L18 puro (mecanismo inativo).

Agora _chemotaxis_adapt esta' DENTRO do step, no mesmo ponto onde
_chemotaxis ja' funcionava (depois de _field_gradient, antes de _integrate).

Predicao da L48: com adaptacao ligada o lipidio para em ANEL (r_peak > 0)
em vez de caroco no maximo (r_peak ~ 0).

Controles:
    chi=0                 sem forca alguma      -> caroco (difusao+drift termico)
    chi>0, adapt off      quimiotaxia pura      -> caroco (maximo)
    chi>0, adapt on       com desensitizacao    -> ANEL?
"""
import argparse
import sys

import numpy as np

import genesis_v1 as G
from probe_adaptacao_radial import radial_profile, summarize


def gauss_field(u, c, amp=3.0, sigma=0.14):
    Wc, Hc, C = c.W, c.H, c.C
    xs = (np.arange(Wc) + 0.5) / Wc
    ys = (np.arange(Hc) + 0.5) / Hc
    X, Y = np.meshgrid(xs, ys)
    acc = np.zeros_like(X)
    for ox in (-1.0, 0.0, 1.0):
        for oy in (-1.0, 0.0, 1.0):
            dx = X - 0.5 - ox
            dy = Y - 0.5 - oy
            acc += np.exp(-(dx * dx + dy * dy) / (2.0 * sigma * sigma))
    Gm = u.G.reshape(Hc, Wc, C)
    Gm[:, :, 0] = amp * acc


def run(seed, chi, adapt, g_ref=1.5, steps=1500, W=64, n_lip=400,
        n_solv=400, amp=3.0, sigma=0.14, beta=6.0):
    c = G.CosmologyConfig(seed=seed, form_prob=0.0, W=W, H=W)
    c.pop = np.array([n_solv, n_lip, 0, 0, 0, 0], dtype=np.int64)
    c.N = int(c.pop.sum())
    c.V = np.zeros(6, dtype=np.int64)
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    c.rbreak = 1.0
    c._arrays()
    c.chi = chi
    c.chi_adapt = 1.0 if adapt else 0.0
    c.g_ref = g_ref
    c.adapt_beta = beta
    c.chi_species = np.array([False, True, False, False, False, False])
    c.cons_mult = np.zeros(6)
    c.D = 0.35
    c.decay = 0.0
    u = G.Universe(c)

    for _ in range(steps):
        gauss_field(u, c, amp, sigma)   # reinjeta o molde ANTES do step
        u.step()

    lip = u.sp == 1
    dens, centers = radial_profile(u.x[lip, 0], u.x[lip, 1])
    s = summarize(dens, centers)
    s.update(n=int(lip.sum()))
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=64)
    ap.add_argument("--gref", type=float, default=1.5)
    a = ap.parse_args()

    print("ADAPTACAO NO MOTOR: caroco ou anel?")
    print(f"A=3 sigma=0.14 g_ref={a.gref} steps={a.steps} seeds={a.seeds}")
    print()
    rng = np.random.default_rng(0)
    nl = [summarize(*radial_profile(rng.random(400), rng.random(400)))
          for _ in range(50)]
    print("NULO uniforme: r_peak {:.3f}  contraste {:.2f}  c/pico {:.3f}".format(
        np.nanmean([x["r_peak"] for x in nl]),
        np.nanmean([x["contrast"] for x in nl]),
        np.nanmean([x["c_over_p"] for x in nl])))
    print()
    print(f"{'config':>22s} {'r_peak':>8s} {'sd':>6s} {'contraste':>10s} "
          f"{'c/pico':>8s}")

    cases = [("sem chi", "sem chi", 0.0, False),
             ("chi=2 quimio pura", "chi=2 pure", 2.0, False),
             ("chi=20 quimio pura", "chi=20 pure", 20.0, False),
             ("chi=2  ADAPT", "chi=2 adapt", 2.0, True),
             ("chi=20 ADAPT", "chi=20 adapt", 20.0, True)]
    res = {}
    for nome, chave, chi, ad in cases:
        ds = [run(7100 + s, chi, ad, g_ref=a.gref, steps=a.steps, W=a.grid)
              for s in range(a.seeds)]
        rp = np.array([d["r_peak"] for d in ds], dtype=float)
        res[chave] = ds
        print(f"{nome:>22s} {np.nanmean(rp):8.3f} "
              f"{np.nanstd(rp, ddof=1):6.3f} "
              f"{np.nanmean([d['contrast'] for d in ds]):10.2f} "
              f"{np.nanmean([d['c_over_p'] for d in ds]):8.3f}")
        sys.stdout.flush()

    print()
    for chi in (2, 20):
        a0 = np.array([d["r_peak"] for d in res[f"chi={chi} pure"]])
        a1 = np.array([d["r_peak"] for d in res[f"chi={chi} adapt"]])
        c0 = np.mean([d["contrast"] for d in res[f"chi={chi} pure"]])
        c1 = np.mean([d["contrast"] for d in res[f"chi={chi} adapt"]])
        print(f"chi={chi}: r_peak {np.nanmean(a0):.3f} -> {np.nanmean(a1):.3f}"
              f"   contraste {c0:.1f} -> {c1:.1f}")
    print()
    print("ANEL = r_peak longe de 0 E contraste acima do nulo (1.85).")


if __name__ == "__main__":
    main()
