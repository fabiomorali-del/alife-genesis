import numpy as np, math, genesis_v1 as G
from probe_compartimento import ponto_em_poligono

ESP = ["solvente", "lipidio", "catalisador", "MonA", "MonB", "sensor"]
L = 1.0


def tvd(a, b):
    pa, pb = a / max(a.sum(), 1), b / max(b.sum(), 1)
    return 0.5 * float(np.sum(np.abs(pa - pb)))


def mask_of(u, poly, N):
    m = np.zeros(N, dtype=bool)
    for dx in (-L, 0.0, L):
        for dy in (-L, 0.0, L):
            sh = np.array([dx, dy])
            for i in range(N):
                if not m[i] and ponto_em_poligono(u.x[i] + sh, poly):
                    m[i] = True
    return m


def main():
    cfg = G.CosmologyConfig(seed=11, form_prob=0.85, Eact=np.zeros((6, 6)),
                            Ebond=np.full((6, 6), 3.0), rbreak=0.090,
                            rbind=0.045)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), 0.045)
    cfg._arrays()
    cfg.k_bend = 0.15
    cfg.bond_angle = math.radians(120.0)
    u = G.Universe(cfg)
    for _ in range(1500):
        u.step()
    bi, bj, _ = u.active_bonds()
    print(f"ligacoes={bi.size}")

    # pega o maior ciclo usando o mesmo utilitario do outro probe
    from probe_anel_dentro import cycles
    cy = cycles(u, bi, bj, cfg.N, 0.045)
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    print(f"maior ciclo: {nn} nos, area {A:.5f} ({100*A:.2f}% da caixa)")

    m_in = mask_of(u, P, cfg.N)
    obs = tvd(np.bincount(u.sp[m_in], minlength=6).astype(float),
              np.bincount(u.sp[~m_in], minlength=6).astype(float))
    print(f"TVD observado (dentro vs fora)      = {obs:.4f}")

    # CONTROLE NULO: mesma area, mesma FORMA, posicao aleatoria.
    # Se TVD_nulo ~ TVD_obs, o efeito e' densidade local, nao o anel.
    c = P.mean(axis=0)
    rel = P - c
    rng = np.random.default_rng(7)
    nulos = []
    for _ in range(200):
        shift = rng.uniform(0, L, size=2)
        Q = (rel + shift) % L
        m = mask_of(u, Q, cfg.N)
        if m.sum() < 5:
            continue
        nulos.append(tvd(
            np.bincount(u.sp[m], minlength=6).astype(float),
            np.bincount(u.sp[~m], minlength=6).astype(float)))
    nulos = np.array(nulos)
    print(f"TVD nulo: media {nulos.mean():.4f}  desvio {nulos.std():.4f}  "
          f"p95 {np.percentile(nulos, 95):.4f}  n={nulos.size}")
    z = (obs - nulos.mean()) / max(nulos.std(), 1e-9)
    print(f"z = {z:+.2f}   (|z| >= 3 exige significancia)")
    print()
    if abs(z) < 3.0:
        print("VEREDITO: o TVD NAO passa do controle nulo.")
        print("A diferenca de composicao e' densidade/localidade, nao o")
        print("anel cercando. Nao ha' compartimento.")
    else:
        print("VEREDITO: TVD passa do controle nulo em |z|>=3.")
        print("Ha' segregacao de composicao associada ao anel.")


if __name__ == "__main__":
    main()
