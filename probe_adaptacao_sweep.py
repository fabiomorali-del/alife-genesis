"""L49c: varredura de chi x g_ref no regime de adaptacao.

A L49b mostrou: sem adaptacao da' caroco (contraste 15.8), com adaptacao
DISPERSIONA (contraste 1.87 = nulo). O mecanismo tem a direcao certa
(repulsao dentro do anel, atracao fora) mas o poco e' raso demais para
segurar contra o batimento termico.

Aqui varro chi (forca) e g_ref (raio do anel) para achar se ha' algum
regime onde o anel aparece e e' ESTAVEL (sd baixo entre seeds).

Criterio de sucesso (declarado antes da medicao):
    contraste > 3      (bem acima do nulo 1.85)
    r_peak > 0.05      (longe do centro)
    c/pico < 0.5       (buraco no centro)
    sd(r_peak) < 0.05  (estavel, nao depende da seed)
"""
import argparse
import sys

import numpy as np

from probe_adaptacao_radial import gauss_field, radial_profile, summarize
import genesis_v1 as G


def run(seed, chi, g_ref, amp=3.0, steps=1200, W=64, n_lip=400, n_solv=400,
        beta=6.0, sigma=0.14):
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
    c.chi = 0.0
    c.chi_species = np.array([False, True, False, False, False, False])
    c.cons_mult = np.zeros(6)
    c.D = 0.35
    c.decay = 0.0
    u = G.Universe(c)
    lip = u.sp == 1
    Wc, Hc, C = c.W, c.H, c.C

    for _ in range(steps):
        gauss_field(u, c, amp, sigma)
        gx = np.zeros(u.x.shape[0]); gy = np.zeros(u.x.shape[0])
        G._field_gradient(u.G, Wc, Hc, C, u.x, c.L, gx, gy)
        Gm0 = u.G.reshape(Hc, Wc, C)[:, :, 0]
        ix = np.clip((u.x[:, 0] * Wc).astype(int) % Wc, 0, Wc - 1)
        iy = np.clip((u.x[:, 1] * Hc).astype(int) % Hc, 0, Hc - 1)
        gloc = Gm0[iy, ix]
        w = 0.5 * (1.0 - np.tanh(beta * (gloc - g_ref)))
        sign = 2.0 * w - 1.0
        u.F[lip, 0] += chi * gx[lip] * sign[lip]
        u.F[lip, 1] += chi * gy[lip] * sign[lip]
        u.step()

    lip = u.sp == 1
    dens, centers = radial_profile(u.x[lip, 0], u.x[lip, 1])
    return summarize(dens, centers)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=64)
    a = ap.parse_args()

    print("VARREDURA: existe regime de ANEL estavel?")
    print(f"steps={a.steps} seeds={a.seeds} grid={a.grid}")
    print("criterio: contraste>3, r_peak>0.05, c/pico<0.5, sd<0.05")
    print()
    print(f"{'chi':>6s} {'g_ref':>6s} {'contraste':>10s} {'r_peak':>8s} "
          f"{'sd':>7s} {'c/pico':>8s} {'veredito':>12s}")

    best = None
    for chi in (2.0, 8.0, 30.0):
        for g_ref in (0.8, 1.5, 2.2):
            ds = [run(6100 + s, chi, g_ref, steps=a.steps, W=a.grid)
                  for s in range(a.seeds)]
            ct = np.nanmean([d["contrast"] for d in ds])
            rp = np.array([d["r_peak"] for d in ds], dtype=float)
            cp = np.nanmean([d["c_over_p"] for d in ds])
            sd = float(np.nanstd(rp, ddof=1)) if len(rp) > 1 else 0.0
            rm = float(np.nanmean(rp))
            ok = (ct > 3.0 and rm > 0.05 and cp < 0.5 and sd < 0.05)
            verdict = "ANEL" if ok else ("disperso" if ct < 3.0 else "parcial")
            print(f"{chi:6.1f} {g_ref:6.1f} {ct:10.2f} {rm:8.3f} {sd:7.3f} "
                  f"{cp:8.3f} {verdict:>12s}")
            sys.stdout.flush()
            if ok and (best is None or ct > best[0]):
                best = (ct, chi, g_ref, rm, sd)
    print()
    if best:
        print(f"MELHOR: contraste {best[0]:.1f} com chi={best[1]} g_ref={best[2]}"
              f"  r_peak {best[3]:.3f} sd {best[4]:.3f}")
    else:
        print("NENHUM regime atende ao criterio: a adaptacao nao forma anel")
        print("estavel nestas condicoes. O poco e' raso demais.")


if __name__ == "__main__":
    main()
