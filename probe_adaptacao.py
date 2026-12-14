"""L49: ADAPTACAO -- o mecanismo que faz o lipidio parar em ANEL, nao no centro.

A L48 refutou curvatura+ciclo com um motivo fisico preciso:
  quimiotaxia pura (F = chi*grad) leva o lipidio ao MAXIMO do campo e la'
  empilha. Nada o faz parar na PERIFERIA. A curvatura fecha aneis onde estao',
  nao em volta do sinal.

Predicao da L48: resposta com o SINAL TROCADO em campo alto produziria
acumulo em anel. Acontece que isso e' fisica conhecida e tem mecanismo:
**adaptacao/desensitizacao de receptor**.

O receptor mede o desvio do campo em relacao a um nivel de referencia:
    F = chi * (grad G) * (1 - 2*H(G - G_ref))
onde H e' a funcao de Heaviside. Em campo BAIXO sobe o gradiente (vai para
onde ha' mais sinal). Em campo ALTO desce o gradiente (foge do saturado).
G_ref e' um parametro do meio, nao uma decisao.

Isso e' a equacao de Keller-Segel com saturacao de receptor -- e' fisica,
nao regra de comportamento. O lipidio nao "decide" nada: a forca simplesmente
muda de sinal quando o receptor satura.

Predicao falsificavel:
    sem adaptacao (adapt=0):   acumulo no centro (razao interna/borda > 1)
    com adaptacao (adapt=1):   acumulo em ANEL     (razao interna/borda < 1)

Metrica: anel_ratio = densidade a meia-distancia / densidade no centro do
maximo. < 1 = anel (buraco no centro). > 1 = caroco (empilhado no meio).
"""
import argparse
import sys

import numpy as np

import genesis_v1 as G


def inject_profile(u, c, amp=3.0):
    """Perfil senoidal no CANAL DO SINAL (canal 0), convencao linear (L46)."""
    Wc, Hc, C = c.W, c.H, c.C
    xs = (np.arange(Wc) + 0.5) / Wc
    prof = amp * (1.0 + np.cos(2.0 * np.pi * xs))
    Gm = u.G.reshape(Hc, Wc, C)
    Gm[:, :, 0] = prof[None, :]


def radial_hist(xs, ys, cx, cy, L=1.0, nb=12):
    """Histograma radial em torno de (cx,cy) com distancia periodica."""
    dx = xs - cx; dy = ys - cy
    dx -= np.round(dx); dy -= np.round(dy)
    r = np.sqrt(dx * dx + dy * dy)
    edges = np.linspace(0.0, 0.5, nb + 1)
    h, _ = np.histogram(r, bins=edges)
    # normaliza por area do anel (em 2D) -> densidade
    area = np.pi * (edges[1:] ** 2 - edges[:-1] ** 2)
    return h / area, edges


def run(seed, adapt, chi=2.0, amp=3.0, steps=1500, W=96,
        n_lip=400, n_solv=400, g_ref=1.5, beta=6.0):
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
    for _ in range(steps):
        inject_profile(u, c, amp)          # reinjeta: o campo e' o molde
        if adapt == 0.0:
            u.step()
        else:
            # adaptacao: troca o sinal da forca onde o campo esta' alto
            gx = np.zeros(u.x.shape[0]); gy = np.zeros(u.x.shape[0])
            G._field_gradient(u.G, c.W, c.H, c.C, u.x, c.L, gx, gy)
            # campo local na posicao (bilinear no canal 0)
            Wc, Hc, C = c.W, c.H, c.C
            Gm = u.G.reshape(Hc, Wc, C)[:, :, 0]
            ix = np.clip((u.x[:, 0] * Wc).astype(int) % Wc, 0, Wc - 1)
            iy = np.clip((u.x[:, 1] * Hc).astype(int) % Hc, 0, Hc - 1)
            gloc = Gm[iy, ix]
            w = 0.5 * (1.0 - np.tanh(beta * (gloc - g_ref)))  # 1 baixo, 0 alto
            sign = 2.0 * w - 1.0                              # +1 baixo, -1 alto
            u.F[lip, 0] += chi * gx[lip] * sign[lip]
            u.F[lip, 1] += chi * gy[lip] * sign[lip]
            # neutro no chi normal para nao contar duas vezes
            chi_save = c.chi
            c.chi = 0.0
            u.step()
            c.chi = chi_save

    lip = u.sp == 1
    xs, ys = u.x[lip, 0], u.x[lip, 1]
    dens, edges = radial_hist(xs, ys, 0.0, 0.0)
    # centro = r < 0.06 ; anel = 0.15 < r < 0.30
    rc = edges[:-1] < 0.06
    ra = (edges[:-1] >= 0.15) & (edges[:-1] < 0.30)
    dc = dens[rc].mean() if rc.any() else 0.0
    da = dens[ra].mean() if ra.any() else 0.0
    ratio = da / dc if dc > 0 else float("inf")
    return dict(adapt=adapt, dc=dc, da=da, ratio=ratio, dens=dens, n=int(lip.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--gref", type=float, default=1.5)
    a = ap.parse_args()

    print("ADAPTACAO: o lipidio para em ANEL em vez de empilhar no centro?")
    print(f"perfil senoidal A=3, G_ref={a.gref}, steps={a.steps} "
          f"seeds={a.seeds}")
    print()
    print(f"{'modo':>12s} {'dens_centro':>12s} {'dens_anel':>10s} "
          f"{'anel/centro':>12s} {'sd':>7s}")

    res = {}
    for adapt in (0.0, 1.0):
        ds = [run(3300 + s, adapt, steps=a.steps, W=a.grid, g_ref=a.gref)
              for s in range(a.seeds)]
        r = np.array([d["ratio"] for d in ds])
        res[adapt] = r
        nome = "sem adapt" if adapt == 0.0 else "com adapt"
        print(f"{nome:>12s} {np.mean([d['dc'] for d in ds]):12.1f} "
              f"{np.mean([d['da'] for d in ds]):10.1f} {r.mean():12.3f} "
              f"{r.std(ddof=1):7.3f}")
        sys.stdout.flush()

    print()
    se = float(np.hypot(res[0.0].std(ddof=1), res[1.0].std(ddof=1))
               / np.sqrt(a.seeds))
    t = float((res[1.0].mean() - res[0.0].mean()) / se) if se > 0 else 0.0
    print(f"com adapt - sem adapt = {res[1.0].mean()-res[0.0].mean():+.3f} "
          f"se {se:.3f}  t={t:+.1f}")
    print()
    if res[1.0].mean() < res[0.0].mean() and t < -2.0:
        print("CONFIRMADO: adaptacao reduz anel/centro -> acumulo em ANEL.")
    elif t < -1.0:
        print("FRACO: direcao certa, sem significancia.")
    else:
        print("NAO CONFIRMADO: adaptacao nao mudou a geometria do acumulo.")


if __name__ == "__main__":
    main()
