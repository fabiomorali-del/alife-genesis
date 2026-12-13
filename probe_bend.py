import numpy as np, math, genesis_v1 as G
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, shortest_path, connected_components
L = 1.0


def diag(u, bi, bj, n, l0):
    v = np.union1d(bi, bj)
    rm = -np.ones(n, dtype=np.int64)
    rm[v] = np.arange(v.size)
    ei, ej = rm[bi], rm[bj]
    nv = v.size
    g = coo_matrix((np.ones(ei.size), (ei, ej)), shape=(nv, nv))
    nc, lab = connected_components(g, directed=False)
    sz = np.bincount(lab)
    tr = minimum_spanning_tree(g).tocoo()
    ins = {(min(a, b), max(a, b)) for a, b in zip(tr.row, tr.col)}
    ef = []
    for k in range(ei.size):
        a, b = min(ei[k], ej[k]), max(ei[k], ej[k])
        if (a, b) in ins:
            continue
        m = ~((ei == ei[k]) & (ej == ej[k]))
        g2 = coo_matrix((np.ones(m.sum()), (ei[m], ej[m])), shape=(nv, nv))
        d, pred = shortest_path(g2, directed=False, return_predecessors=True)
        if not np.isfinite(d[ei[k], ej[k]]):
            continue
        path = [int(ej[k])]
        cur = int(ej[k])
        ok = True
        while cur != ei[k]:
            cur = int(pred[ei[k], cur])
            if cur < 0:
                ok = False
                break
            path.append(cur)
        if not ok or len(path) > nv:
            continue
        path = path[::-1]
        P = [u.x[v[path[0]]]]
        for t in range(1, len(path)):
            dd = u.x[v[path[t]]] - P[-1]
            dd -= L * np.round(dd / L)
            P.append(P[-1] + dd)
        s = 0.0
        for i in range(len(P)):
            x1, y1 = P[i]
            x2, y2 = P[(i + 1) % len(P)]
            s += 0.5 * (x1 * (y2 - y1) - y1 * (x2 - x1))
        A = abs(s)
        nn = len(path)
        Areg = nn * l0 * l0 / (4 * math.tan(math.pi / nn))
        ef.append((nn, A, A / Areg if Areg > 0 else 0))
    if not ef:
        return int(max(sz)), 0, 0.0, 0.0
    ef.sort(key=lambda t: -t[1])
    e5 = [e[2] for e in ef if e[0] >= 5]
    med = float(np.median(e5)) if e5 else 0.0
    return int(max(sz)), len(ef), ef[0][1], med


def main():
    print("PONTO OTIMO DE k_bend (beta=120, l0=0.022)")
    print(f"{'k_bend':>7s} {'lig':>5s} {'maior':>6s} {'ciclos':>7s} "
          f"{'area_max':>9s} {'efic_med':>9s} {'%caixa':>7s}")
    for kb in (0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50):
        cfg = G.CosmologyConfig(seed=11, form_prob=0.85,
                                Eact=np.zeros((6, 6)),
                                Ebond=np.full((6, 6), 3.0), rbreak=0.090,
                                rbind=0.045)
        cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
        cfg.l0 = np.full((6, 6), 0.022)
        cfg._arrays()
        cfg.k_bend = kb
        cfg.bond_angle = math.radians(120.0)
        u = G.Universe(cfg)
        for _ in range(1500):
            u.step()
        bi, bj, _ = u.active_bonds()
        if bi.size < 10:
            print(f"{kb:7.2f} {bi.size:5d}  sem corpo")
            continue
        mg, nc, am, med = diag(u, bi, bj, cfg.N, 0.022)
        print(f"{kb:7.2f} {bi.size:5d} {mg:6d} {nc:7d} {am:9.5f} "
              f"{med:9.3f} {100*am:7.2f}")


if __name__ == "__main__":
    main()
