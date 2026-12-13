"""LITOGRAFIA POR INTERFERENCIA -- superposicao aplicada como molde.

A PERGUNTA QUE ISSO RESPONDE
============================
"Principio da Superposicao da mecanica quantica serve para nosso problema?"

ONDE NAO SERVE (e e' preciso dizer)
-----------------------------------
1500 particulas, banho termico T=0.050, dinamica de Langevin classica com
colisao. Isso e' regime classico por margem enorme: nao ha' superposicao de
estados de particula, e qualquer afirmacao nesse sentido seria falsa.

ONDE SERVE, EXATAMENTE
----------------------
1. A formula de Yamakawa-Stockmayer (L39) E' uma integral de caminho:
       G(0;L) = soma sobre caminhos de exp(-E[caminho]/T)
   Soma de amplitudes sobre caminhos alternativos, com interferencia. E' o
   mesmo objeto matematico da superposicao, aplicado a polimeros. Nao e'
   metafora -- e' literalmente a quantidade que governa o fechamento de anel.

2. O campo de difusao e' LINEAR:  D*nabla^2 f = fonte
   Equacao linear => vale superposicao EXATA dos modos do campo.
   Dois emissores com fases diferentes produzem padrao de interferencia
   ESTACIONARIO no campo. Se o lipidio responde ao gradiente, o padrao
   vira molde espacial.

Isso e' fisica classica real (analogo de dielectroforese / optical lattice),
mas o USO e' nosso: usar interferencia de campo como molde de auto-montagem,
em vez de tentar separar por parede.

O QUE MEDE
==========
Sem litografia (fase 0)  vs  com dois emissores coerentes (fase pi):
   - se o lipidio se acumula nos NOS do padrao, a modulacao espacial aparece
   - mede-se a razao de densidade lipidica nos maximos vs minimos do padrao
   - controle: emissores sem fase (incoerentes) devem dar razao ~ 1

Se a razao > 1.5 com coerencia e ~1 sem, a superposicao (via linearidade do
campo) e' um mecanismo de molde real e nosso.
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G


def interference_pattern(W, H, k_vectors, phases, lam):
    """Padrao de interferencia de ondas planas (solucao do Laplaciano).

    f(x) = sum_i cos(k_i . x + phi_i), |k_i| = 2*pi/lam.
    Superposicao exata porque o operador de difusao e' linear.
    """
    y, x = np.mgrid[0:H, 0:W]
    X = x / W
    Y = y / H
    f = np.zeros((H, W))
    for (kx, ky), phi in zip(k_vectors, phases):
        f += np.cos(2 * math.pi * (kx * X + ky * Y) / lam + phi)
    return f / max(len(k_vectors), 1)


def run(seed, mode, steps, W, n_lip=300, k_vectors=None, lam=0.25, chi=0.0):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.95, W=W, H=W)
    cfg.pop = np.array([1500 - n_lip, n_lip, 0, 0, 0, 0], dtype=np.int64)
    cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
    cfg.l0 = np.full((6, 6), 0.040)
    cfg.Eact = np.zeros((6, 6))
    cfg.Ebond = np.full((6, 6), 4.0)
    cfg.rbind = 0.048
    cfg.rbreak = 1.0
    cfg._arrays()
    cfg.k_bend = 0.20
    cfg.bond_angle = math.radians(165.0)
    # ACOPLAMENTO CAMPO -> MOVIMENTO (a peca que faltava).
    # `_chemotaxis` ja existe no motor e e' fisica pura (F = chi * grad G),
    # nao regra de decisao. Sem isto o lipidio consome nutriente mas nunca
    # se move em resposta -- MI ficava 0.0000.
    cfg.chi = chi
    cfg.chi_species = np.array([False, True, False, False, False, False])
    u = G.Universe(cfg)

    if k_vectors is None:
        k_vectors = [(1, 0), (1, 0)]
    if mode == "coerente":
        phases = [0.0, math.pi]          # fase oposta -> padrao estacionario
    elif mode == "incoerente":
        rng = np.random.default_rng(seed)
        phases = list(rng.uniform(0, 2 * math.pi, len(k_vectors)))
    else:
        phases = [0.0, 0.0]

    pat = interference_pattern(W, W, k_vectors, phases, lam)
    # campo externo: modula o nutriente (o lipidio responde ao gradiente)
    for _ in range(steps):
        try:
            u.step()
        except Exception:
            return None
        if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
            return None
        # injeta o padrao no canal de nutriente (superposicao como molde)
        if u.G.ndim == 2 and u.G.shape[0] >= 2:
            u.G[1] = np.clip(u.G[1] + 0.02 * (pat.reshape(-1) - u.G[1]),
                             0.0, 5.0)
    return u, cfg, pat


def density_contrast(u, cfg, pat, W):
    """Razao de densidade lipidica nos maximos vs minimos do padrao."""
    sp = u.sp
    lip = sp == 1
    if lip.sum() < 10:
        return None
    ix = np.clip((u.x[lip, 0] * W).astype(int), 0, W - 1)
    iy = np.clip((u.x[lip, 1] * W).astype(int), 0, W - 1)
    p = pat.reshape(-1)
    grid_count = np.zeros(W * W)
    np.add.at(grid_count, iy * W + ix, 1.0)
    # celulas com dado
    occ = grid_count > 0
    if occ.sum() < 20:
        return None
    pv = p[occ]
    dv = grid_count[occ]
    thr_hi = np.percentile(p, 80)
    thr_lo = np.percentile(p, 20)
    hi = pv >= thr_hi
    lo = pv <= thr_lo
    if hi.sum() < 5 or lo.sum() < 5:
        return None
    return float(dv[hi].mean() / max(dv[lo].mean(), 1e-9))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=600)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("LITOGRAFIA POR INTERFERENCIA -- superposicao como molde")
    print("razao densidade lipidica: maximos do padrao / minimos")
    print(f"{'chi':>6s} {'modo':>12s} {'seed':>4s} {'razao':>7s}")
    res = {}
    for chi in (0.0, 2.0):
        for mode in ("coerente", "incoerente"):
            vs = []
            for s in range(a.seeds):
                r = run(11000 + s, mode, a.steps, a.grid, chi=chi)
                if r is None:
                    continue
                u, cfg, pat = r
                c = density_contrast(u, cfg, pat, a.grid)
                if c is None:
                    continue
                vs.append(c)
                print(f"{chi:6.1f} {mode:>12s} {11000+s:4d} {c:7.3f}")
                sys.stdout.flush()
            if vs:
                res[(chi, mode)] = (float(np.mean(vs)),
                                    float(np.std(vs, ddof=1))
                                    if len(vs) > 1 else 0.0)
    print()
    for (chi, m), (mu, sd) in res.items():
        print(f"  chi={chi:.1f} {m:>12s}: razao {mu:.3f} +- {sd:.3f}")
    print()
    for chi in (0.0, 2.0):
        kc, ki = (chi, "coerente"), (chi, "incoerente")
        if kc in res and ki in res:
            d = res[kc][0] - res[ki][0]
            se = math.sqrt(res[kc][1] ** 2 + res[ki][1] ** 2)
            veredito = ("PADRAO ORGANIZA" if d > 0.5 else "sem efeito")
            print(f"  chi={chi:.1f}: coerente - incoerente = {d:+.3f} "
                  f"(se {se:.3f})  -> {veredito}")


if __name__ == "__main__":
    main()
