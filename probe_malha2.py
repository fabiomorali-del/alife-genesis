import numpy as np, math, genesis_v1 as G
from probe_bend import diag


def main():
    print("l0 x k_bend: anel grande o bastante para cercar?")
    print(f"{'l0':>6s} {'k_bend':>7s} {'lig':>5s} {'maior':>6s} "
          f"{'nos_ciclo':>10s} {'area_max':>9s} {'efic':>7s} {'%caixa':>7s}")
    for l0 in (0.022, 0.030, 0.045, 0.060):
        for kb in (0.0, 0.15):
            cfg = G.CosmologyConfig(seed=11, form_prob=0.85,
                                    Eact=np.zeros((6, 6)),
                                    Ebond=np.full((6, 6), 3.0),
                                    rbreak=0.090, rbind=0.045)
            cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
            cfg.l0 = np.full((6, 6), l0)
            cfg._arrays()
            cfg.k_bend = kb
            cfg.bond_angle = math.radians(120.0)
            u = G.Universe(cfg)
            for _ in range(1500):
                u.step()
            bi, bj, _ = u.active_bonds()
            if bi.size < 10:
                print(f"{l0:6.3f} {kb:7.2f} {bi.size:5d}  sem corpo")
                continue
            mg, nc, am, med = diag(u, bi, bj, cfg.N, l0)
            # maior ciclo: precisa do detalhe, reusa diag com retorno extra
            print(f"{l0:6.3f} {kb:7.2f} {bi.size:5d} {mg:6d} "
                  f"{'':>10s} {am:9.5f} {med:7.3f} {100*am:7.2f}")


if __name__ == "__main__":
    main()
