import numpy as np, math, genesis_v1 as G
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, shortest_path
L = 1.0


def point_in_poly(pts, poly):
    """Ray casting vetorizado (numpy puro, sem matplotlib).

    pts: (M,2); poly: (V,2). Retorna mascara booleana (M,).
    Conta cruzamentos de um raio +x contra cada aresta do poligono.
    """
    x = pts[:, 0][:, None]
    y = pts[:, 1][:, None]
    xi = poly[:, 0][None, :]
    yi = poly[:, 1][None, :]
    xj = np.roll(poly[:, 0], -1)[None, :]
    yj = np.roll(poly[:, 1], -1)[None, :]
    # aresta que cruza a linha horizontal do ponto
    cond = ((yi > y) != (yj > y))
    with np.errstate(divide="ignore", invalid="ignore"):
        xint = (xj - xi) * (y - yi) / (yj - yi) + xi
    hits = cond & (x < xint)
    return (hits.sum(axis=1) % 2) == 1


def cycles(u, bi, bj, n, l0):
    """Ciclos fundamentais: (nos, area, eficiencia, poligono_mundo)."""
    v = np.union1d(bi, bj)
    rm = -np.ones(n, dtype=np.int64)
    rm[v] = np.arange(v.size)
    ei, ej = rm[bi], rm[bj]
    nv = v.size
    g = coo_matrix((np.ones(ei.size), (ei, ej)), shape=(nv, nv))
    tr = minimum_spanning_tree(g).tocoo()
    ins = {(min(a, b), max(a, b)) for a, b in zip(tr.row, tr.col)}
    out = []
    for k in range(ei.size):
        a, b = min(ei[k], ej[k]), max(ei[k], ej[k])
        if (a, b) in ins:
            continue
        m = ~((ei == ei[k]) & (ej == ej[k]))
        g2 = coo_matrix((np.ones(m.sum()), (ei[m], ej[m])), shape=(nv, nv))
        d, pred = shortest_path(g2, directed=False, return_predecessors=True)
        if not np.isfinite(d[ei[k], ej[k]]):
            continue
        p = [int(ej[k])]
        cur = int(ej[k])
        ok = True
        while cur != ei[k]:
            cur = int(pred[ei[k], cur])
            if cur < 0:
                ok = False
                break
            p.append(cur)
        if not ok or len(p) > nv:
            continue
        p = p[::-1]
        P = [u.x[v[p[0]]]]
        for t in range(1, len(p)):
            dd = u.x[v[p[t]]] - P[-1]
            dd -= L * np.round(dd / L)
            P.append(P[-1] + dd)
        s = 0.0
        for i in range(len(P)):
            x1, y1 = P[i]
            x2, y2 = P[(i + 1) % len(P)]
            s += 0.5 * (x1 * (y2 - y1) - y1 * (x2 - x1))
        A = abs(s)
        nn = len(p)
        areg = nn * l0 * l0 / (4 * math.tan(math.pi / nn))
        out.append((nn, A, A / areg if areg > 0 else 0.0, np.array(P)))
    return out


def inside(P):
    """Particulas dentro do poligono (mundo, com wrap replicado)."""
    return P


def main():
    print("MAIOR CICLO: quantos nos, que area, quantas particulas dentro?")
    print(f"{'l0':>6s} {'k_bend':>7s} {'lig':>5s} {'nos':>4s} {'area':>8s} "
          f"{'efic':>7s} {'%caixa':>7s} {'dentro':>7s}")
    for l0 in (0.030, 0.045):
        for kb in (0.10, 0.15, 0.25):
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
            cy = cycles(u, bi, bj, cfg.N, l0)
            if not cy:
                print(f"{l0:6.3f} {kb:7.2f} {bi.size:5d}  sem ciclo")
                continue
            cy.sort(key=lambda t: -t[1])
            nn, A, ef, P = cy[0]
            pts = u.x[:, :2]
            inside_mask = np.zeros(cfg.N, dtype=bool)
            for dx in (-L, 0.0, L):
                for dy in (-L, 0.0, L):
                    poly = P + np.array([dx, dy])
                    inside_mask |= point_in_poly(pts, poly)
            cnt = int(inside_mask.sum())
            print(f"{l0:6.3f} {kb:7.2f} {bi.size:5d} {nn:4d} {A:8.5f} "
                  f"{ef:7.3f} {100*A:7.2f} {cnt:7d}")


if __name__ == "__main__":
    main()
