"""L49b: adaptacao testada com fonte RADIAL (o instrumento anterior mediu 1/r).

FALHA DO TESTE ANTERIOR: o perfil senoidal acumula o lipidio numa FAIXA
vertical em x=0. Densidade radial medida a partir de um ponto da faixa cai
como 1/r por geometria -- da' "anel" sem existir anel. O ratio 0.385 nao
distinguia anel de faixa.

Aqui: fonte GAUSSIANA radial no centro da caixa (periodica, somando as 9
imagens para nao cortar na borda). Geometria radial de verdade.

Predicao (L48):
    sem adaptacao: F = chi*grad  -> sobe o gradiente -> empilha no CENTRO
                   ratio = dens(anel)/dens(centro) < 1? NAO: empilhado no
                   centro da' ratio BAIXO em ambos... cuidado.
    Metrica melhor: POSICAO DO PICO RADIAL r_peak.
      sem adapt: r_peak ~ 0 (caroco no centro)
      com adapt: r_peak ~ raio onde G = G_ref (anel)

    E a densidade no centro vs no pico: d_centro/d_pico
      sem adapt: ~1 (o pico esta' no centro)
      com adapt: <<1 (buraco no centro)

Nulo: particulas uniformes -> densidade radial PLANA, r_peak indefinido.
"""
import argparse
import sys

import numpy as np

import genesis_v1 as G


def gauss_field(u, c, amp=3.0, sigma=0.14):
    """Gaussiana radial periodica no canal 0 (soma as 9 imagens)."""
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


def radial_profile(xs, ys, nb=20):
    """Densidade radial em torno do centro (0.5,0.5), distancia periodica."""
    dx = xs - 0.5; dy = ys - 0.5
    dx -= np.round(dx); dy -= np.round(dy)
    r = np.sqrt(dx * dx + dy * dy)
    edges = np.linspace(0.0, 0.5, nb + 1)
    h, _ = np.histogram(r, bins=edges)
    area = np.pi * (edges[1:] ** 2 - edges[:-1] ** 2)
    dens = h / area
    centers = 0.5 * (edges[1:] + edges[:-1])
    return dens, centers


def summarize(dens, centers):
    """r_peak, ratio centro/pico, e contraste pico/vale."""
    if dens.sum() <= 0:
        return dict(r_peak=np.nan, c_over_p=np.nan, contrast=np.nan)
    ip = int(np.argmax(dens))
    dpeak = dens[ip]
    dcent = dens[:2].mean()          # os dois primeiros bins = centro
    return dict(r_peak=float(centers[ip]),
                c_over_p=float(dcent / dpeak) if dpeak > 0 else np.nan,
                contrast=float(dpeak / max(dens.mean(), 1e-12)))


def run(seed, adapt, chi=2.0, amp=3.0, steps=1200, W=64,
        n_lip=400, n_solv=400, g_ref=1.5, beta=6.0, sigma=0.14):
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
    c.chi_species = np.array([False, True, False, False, False, False])
    c.cons_mult = np.zeros(6)
    c.D = 0.35
    c.decay = 0.0
    u = G.Universe(c)

    lip = u.sp == 1
    Wc, Hc, C = c.W, c.H, c.C

    for step in range(steps):
        gauss_field(u, c, amp, sigma)
        if adapt == 0.0:
            u.step()
        else:
            gx = np.zeros(u.x.shape[0]); gy = np.zeros(u.x.shape[0])
            G._field_gradient(u.G, Wc, Hc, C, u.x, c.L, gx, gy)
            Gm0 = u.G.reshape(Hc, Wc, C)[:, :, 0]
            ix = np.clip((u.x[:, 0] * Wc).astype(int) % Wc, 0, Wc - 1)
            iy = np.clip((u.x[:, 1] * Hc).astype(int) % Hc, 0, Hc - 1)
            gloc = Gm0[iy, ix]
            # w=1 em campo baixo, w=0 em campo alto
            w = 0.5 * (1.0 - np.tanh(beta * (gloc - g_ref)))
            sign = 2.0 * w - 1.0
            u.F[lip, 0] += chi * gx[lip] * sign[lip]
            u.F[lip, 1] += chi * gy[lip] * sign[lip]
            cs = c.chi
            c.chi = 0.0
            u.step()
            c.chi = cs

    lip = u.sp == 1
    dens, centers = radial_profile(u.x[lip, 0], u.x[lip, 1])
    s = summarize(dens, centers)
    s.update(adapt=adapt, dens=dens, centers=centers, n=int(lip.sum()))
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=64)
    ap.add_argument("--gref", type=float, default=1.5)
    a = ap.parse_args()

    print("ADAPTACAO com fonte RADIAL (gaussiana no centro)")
    print(f"A=3 sigma=0.14 G_ref={a.gref} steps={a.steps} seeds={a.seeds}")
    print()
    # nulo: particulas uniformes
    rng = np.random.default_rng(0)
    nl = [summarize(*radial_profile(rng.random(400), rng.random(400)))
          for _ in range(50)]
    print("NULO uniforme: r_peak {:.3f}  c/pico {:.3f}  contraste {:.2f}".format(
        np.nanmean([x["r_peak"] for x in nl]),
        np.nanmean([x["c_over_p"] for x in nl]),
        np.nanmean([x["contrast"] for x in nl])))
    print()

    print(f"{'modo':>12s} {'r_peak':>8s} {'sd':>6s} {'c/pico':>8s} "
          f"{'contraste':>10s}")
    res = {}
    for adapt in (0.0, 1.0):
        ds = [run(4400 + s, adapt, steps=a.steps, W=a.grid, g_ref=a.gref)
              for s in range(a.seeds)]
        rp = np.array([d["r_peak"] for d in ds], dtype=float)
        cp = np.array([d["c_over_p"] for d in ds], dtype=float)
        res[adapt] = (rp, cp)
        nome = "sem adapt" if adapt == 0.0 else "com adapt"
        print(f"{nome:>12s} {np.nanmean(rp):8.3f} {np.nanstd(rp, ddof=1):6.3f} "
              f"{np.nanmean(cp):8.3f} "
              f"{np.nanmean([d['contrast'] for d in ds]):10.2f}")
        sys.stdout.flush()

    print()
    a0, a1 = res[0.0][0], res[1.0][0]
    se = float(np.hypot(np.nanstd(a0, ddof=1), np.nanstd(a1, ddof=1))
               / np.sqrt(a.seeds)) if a.seeds > 1 else 0.0
    print(f"r_peak: com adapt - sem adapt = {np.nanmean(a1)-np.nanmean(a0):+.3f}"
          f"  se {se:.3f}")
    if np.nanmean(a1) > np.nanmean(a0) + 2 * se and np.nanmean(a1) > 0.05:
        print("CONFIRMADO: adaptacao empurra o pico para FORA -> anel.")
    else:
        print("NAO CONFIRMADO: adaptacao nao afasta o pico do centro.")


if __name__ == "__main__":
    main()
