"""Diagnostico: por que chi nao move? Mede vx, F_quimio e centro de massa."""
import numpy as np
import genesis_v1 as G

for n_lip, n_solv in ((50, 50), (400, 800)):
    for chi in (0.0, 2.0):
        c = G.CosmologyConfig(seed=7700, form_prob=0.0, W=96, H=96)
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
        u = G.Universe(c)
        W, H, C = c.W, c.H, c.C
        ch = 0
        lip = u.sp == 1
        x0 = u.x.copy()

        def setf():
            Gm = u.G.reshape(H, W, C)
            Gm[:, : W // 2, ch] = 3.0
            Gm[:, W // 2:, ch] = 0.0

        vxs, cms, fs = [], [], []
        for k in range(300):
            setf()
            u.step()
            if k > 150:
                vxs.append(u.v[lip, 0].mean())
                cms.append(u.x[lip, 0].mean())
                if chi != 0:
                    gx = np.zeros(u.x.shape[0]); gy = np.zeros(u.x.shape[0])
                    G._field_gradient(u.G, W, H, C, u.x, c.L, gx, gy)
                    fs.append((chi * gx[lip]).mean())
        dx = u.x[lip, 0] - x0[lip, 0]
        dx -= np.round(dx)
        print(f"n_lip={n_lip:4d} chi={chi:4.1f} | vx_med={np.mean(vxs):+.4f} "
              f"| F_quimio_med={np.mean(fs) if fs else 0:+.4f} "
              f"| cm_x {cms[0]:.4f}->{cms[-1]:.4f} "
              f"| dx_med={dx.mean():+.4f} | dx_abs={np.abs(dx).mean():.4f}")
