"""L46: chi move o lipidio? Diagnostico com indexacao correta do campo.

BUG ANTERIOR: eu escrevia em u.G[1] acreditando ser "canal 1". Mas u.G e'
LINEAR (W*H*C): u.G[1] e' a SEGUNDA CELULA DO CANAL 0. O canal 0 e' o sinal
que _field_gradient le'. Entao eu escrevia uma celula isolada e o gradiente
que o lipidio sente continuava nulo -> chi inativo por bug de instrumento,
nao por fisica.

Aqui injeto um degrau no CANAL 0 com a indexacao certa:
    idx(iy,ix,ch) = (iy*W + ix)*C + ch
e mantenho a cada passo para que o gradiente seja estavel.

Tres leituras por chi:
  dx      deslocamento medio em x do lipidio (deve ser POSITIVO: sobe o grad)
  |grad|  gradiente medio sentido pelo lipidio (deve ser > 0)
  dphi    variacao da fase (o sensor le o gradiente)
"""
import argparse
import sys

import numpy as np

import genesis_v1 as G

DT = 0.005


def run(seed, chi, steps=400, W=96, H=96, n_lip=400, n_solv=800):
    c = G.CosmologyConfig(seed=seed, form_prob=0.0, W=W, H=H)
    c.pop = np.array([n_solv, n_lip, 0, 0, 0, 0], dtype=np.int64)
    c.N = int(c.pop.sum())
    c.V = np.zeros(6, dtype=np.int64)          # nada liga: lipidio livre
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    c.rbreak = 1.0
    c._arrays()
    c.chi = chi
    # lipidio (sp=1) e' sensivel ao sinal
    c.chi_species = np.array([False, True, False, False, False, False])
    u = G.Universe(c)

    C = c.C
    ch = 0                                    # canal do SINAL (o que o grad le)

    def set_step_field():
        """Degrau em x: metade esquerda alta. Mantido a cada passo."""
        Gm = u.G.reshape(H, W, C)
        Gm[:, : W // 2, ch] = 3.0
        Gm[:, W // 2:, ch] = 0.0

    lip0 = u.sp == 1
    x0 = u.x[lip0].copy()
    set_step_field()
    u.step()

    g_accum = np.zeros(int(lip0.sum()))
    for _ in range(steps):
        set_step_field()      # reimpoe ANTES do step (step le o gradiente)
        u.step()
        if chi != 0.0:
            _field_gradient = G._field_gradient
            gx = np.zeros(u.x.shape[0])
            gy = np.zeros(u.x.shape[0])
            _field_gradient(u.G, c.W, c.H, c.C, u.x, c.L, gx, gy)
            g_accum += np.abs(gx[lip0])

    lip = u.sp == 1
    n = min(int(lip.sum()), int(lip0.sum()))
    x1 = u.x[lip][:n]
    dx = x1[:, 0] - x0[:n, 0]
    # deslocamento na caixa periodica, sem cruzar a fronteira
    dx -= np.round(dx)
    return dict(
        chi=chi,
        n=int(lip.sum()),
        dx=float(dx.mean()),
        dx_sd=float(dx.std(ddof=1)) if n > 1 else 0.0,
        gmag=float(g_accum.mean() / max(1, steps)) if chi != 0.0 else 0.0,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("chi MOVE O LIPIDIO? (indexacao correta do canal do sinal)")
    print(f"degrau em x: metade esquerda 3.0, direita 0.0 | steps={a.steps}")
    print(f"{'chi':>7s} {'n_lip':>6s} {'dx_med':>9s} {'dx_sd':>8s} "
          f"{'|grad|':>8s}")

    rows = []
    for chi in (0.0, 2.0, 20.0):
        d = [run(7700 + s, chi, a.steps, a.grid) for s in range(a.seeds)]
        dxs = np.array([r["dx"] for r in d])
        row = dict(chi=chi, dx=dxs.mean(),
                   sd=dxs.std(ddof=1) if len(dxs) > 1 else 0.0,
                   g=np.mean([r["gmag"] for r in d]),
                   n=np.mean([r["n"] for r in d]))
        rows.append(row)
        print(f"{chi:7.2f} {row['n']:6.0f} {row['dx']:+9.4f} {row['sd']:8.4f} "
              f"{row['g']:8.5f}")
        sys.stdout.flush()

    print()
    base = rows[0]
    ok = 0
    for r in rows[1:]:
        if r["sd"] == 0 or base["sd"] == 0:
            se = abs(r["dx"])
        else:
            se = float(np.hypot(r["sd"], base["sd"]) / np.sqrt(a.seeds))
        t = (r["dx"] - base["dx"]) / se if se > 0 else 0.0
        moves = abs(r["dx"]) > 3.0 * r["sd"] and abs(r["dx"]) > 1e-3
        ok += bool(moves)
        print(f"chi={r['chi']:.1f}: dx - dx(chi=0) = {r['dx'] - base['dx']:+.4f}"
              f"  se {se:.4f}  t={t:+.1f}  {'MOVE' if moves else 'NAO MOVE'}")
    print()
    print(f"conclusao: chi {'MOVE o lipidio' if ok else 'NAO move o lipidio'}")
    print("(se |grad| = 0, o campo nao chegou no lipidio: bug de injecao)")
    return ok > 0


if __name__ == "__main__":
    main()
