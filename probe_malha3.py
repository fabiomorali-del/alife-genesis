"""O corpo e' membrana ou malha? Mede cobertura de parede dentro vs fora do anel.

O k_bar so' pode separar dentro/fora se a parede for CONCENTRADA no anel.
Se o corpo cobre o grid todo (medido: 100% com ~400 ligacoes), bloquear onde
ha' ligacao congela o universo e nao separa nada.
"""
import argparse
import math

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles
from probe_parede import mask_of

L = 1.0


def run(seed=11, l0=0.045, k_bend=0.15, k_wall=4.0, r_wall=0.035,
        steps=800, beta=120.0):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, Eact=np.zeros((6, 6)),
                            Ebond=np.full((6, 6), 3.0), rbreak=0.090,
                            rbind=0.045)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta)
    cfg.k_wall = k_wall
    cfg.r_wall = r_wall
    cfg.k_bar = 0.9
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    W, H = cfg.W, cfg.H
    wall = (u.wall[:cfg.W*cfg.H] > 0).reshape(H, W)
    print(f"lig={bi.size}  parede cobre {100*wall.mean():.1f}% do grid")
    if bi.size < 10:
        return
    cy = cycles(u, bi, bj, cfg.N, l0)
    if not cy:
        print("sem ciclo")
        return
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    m_in = mask_of(u, P, cfg.N)
    ix = (u.x[:, 0] * W).astype(np.int64) % W
    iy = (u.x[:, 1] * H).astype(np.int64) % H
    cell = iy * W + ix
    inside_cells = np.unique(cell[m_in])
    out_cells = np.setdiff1d(np.arange(W * H), inside_cells)
    if inside_cells.size < 3 or out_cells.size < 10:
        print("mascara degenerada")
        return
    w_in = wall.reshape(-1)[inside_cells].mean()
    w_out = wall.reshape(-1)[out_cells].mean()
    print(f"\nanel: {nn} nos, {int(m_in.sum())} particulas dentro")
    print(f"parede DENTRO do anel: {100*w_in:.1f}%")
    print(f"parede FORA  do anel: {100*w_out:.1f}%")
    rat = w_in / max(w_out, 1e-9)
    print(f"razao dentro/fora = {rat:.3f}")
    print()
    if w_out > 0.85:
        print("VEREDITO: o corpo e' uma MALHA, nao uma membrana.")
        print("A parede cobre o grid inteiro, entao k_bar congela o campo em")
        print("vez de separar dentro/fora. Aumentar k_bar nao pode funcionar")
        print("com esta topologia -- a ligacao domina o espaco todo.")
    elif rat > 1.5:
        print("VEREDITO: a parede e' CONCENTRADA no anel.")
        print("Ha' condicao para k_bar separar dentro/fora.")
    else:
        print("VEREDITO: parede uniforme; k_bar atenua tudo por igual.")
        print("Bloquear nao separa -- so' reduz a difusao global.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=800)
    a = ap.parse_args()
    run(steps=a.steps)


if __name__ == "__main__":
    main()
