#!/usr/bin/env python3
"""H2 v3: perturbacao ONE-SHOT dentro do horizonte de Lyapunov.

POR QUE AS v1 E v2 FALHARAM (medido, L16)
-----------------------------------------
1. Rodavam 300-400 passos. O horizonte de predizibilidade do universo e' ~145
   passos (lambda=0.059/passo, medido em probe_lyapunov.py). Depois disso o
   dano satura em L/2 para QUALQUER causa -> metrica sem poder discriminativo.
2. Forcavam a posicao A CADA PASSO. Isso nao e' perturbacao: e' injecao
   continua de energia. Mesmo com 40 passos o controle ja' saida saturado.

A VERSAO VALIDA
---------------
Perturbar UMA vez (deslocamento eps), depois deixar a fisica evoluir sem
interferencia, e medir a NORMA do vetor de divergencia em funcao do tempo.

    D(t) = ||x_base(t) - x_pert(t)||  sobre os graus de liberdade observados

O que se mede: a TAXA de crescimento, lambda_efetivo = d ln D / dt nos primeiros
passos, enquanto D << L.

O TESTE ESTRUTURAL
------------------
Perturbar uma particula que esta' num CORPO (componente >= 4) deve transferir
energia para os vizinhos de grafo, aumentando a taxa de crescimento efetiva
comparada a perturbar uma particula ISOLADA.

Controle obrigatorio (L18): verificar que o MECANISMO estava ativo. Aqui o
mecanismo e' a rede de ligacoes, entao medimos tambem:

    lambda_local = taxa de crescimento da divergencia SO' nos vizinhos de grafo
    lambda_global = taxa de crescimento no resto do sistema

Se a rede conduz, lambda_local > lambda_global. Se o caos so' espalha por
difusao de fluido, sao iguais.

Uso:
    python3 probe_ablacao3.py --steps 60 --eps 1e-6 --reps 12
"""
import argparse
import json
import os
from collections import deque

import numpy as np

import genesis_v1 as G


def components(u):
    bi, bj, _ = u.active_bonds()
    n = u.cfg.N
    if bi.size == 0:
        return np.zeros(n, np.int64), np.ones(n, np.int64), bi, bj
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    return lab, sizes[lab], bi, bj


def adjacency(bi, bj, n):
    adj = [[] for _ in range(n)]
    for a, b in zip(bi.tolist(), bj.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    return adj


def bfs(adj, src, maxd=3):
    n = len(adj)
    d = np.full(n, -1, np.int64)
    d[src] = 0
    q = deque([src])
    while q:
        v = q.popleft()
        if d[v] >= maxd:
            continue
        for w in adj[v]:
            if d[w] < 0:
                d[w] = d[v] + 1
                q.append(w)
    return d


def clone_at(cfg, burn):
    """Cria DOIS universos identicos parados no mesmo estado (determinismo
    verificado: max|dx|=0). Devolve (u1, u2)."""
    a = G.Universe(cfg)
    for _ in range(burn):
        a.step()
    b = G.Universe(cfg)
    for _ in range(burn):
        b.step()
    return a, b


def growth(u1, u2, steps, L, eps):
    """D(t) global e por subconjunto, a partir de perturbacao ja' aplicada."""
    out = np.empty(steps)
    for t in range(steps):
        u1.step()
        u2.step()
        d = u1.x - u2.x
        d = d - L * np.round(d / L)
        out[t] = np.sqrt(np.mean(np.sum(d * d, axis=1)))
    return out


def fit_lambda(D, min_val, max_val):
    """Taxa de crescimento em ln D, so' na janela exponencial."""
    m = (D > min_val) & (D < max_val)
    if m.sum() < 8:
        return float("nan"), int(m.sum())
    t = np.nonzero(m)[0].astype(float)
    y = np.log(D[m])
    A = np.vstack([t, np.ones_like(t)]).T
    return float(np.linalg.lstsq(A, y, rcond=None)[0][0]), int(m.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=60)
    ap.add_argument("--burn", type=int, default=800)
    ap.add_argument("--eps", type=float, default=1e-6)
    ap.add_argument("--reps", type=int, default=12)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)
    cfg = G.CosmologyConfig(seed=args.seed)
    L = cfg.L

    print("=" * 78)
    print("PERTURBACAO ONE-SHOT: a rede de ligacoes conduz?")
    print("=" * 78)
    print(f"eps={args.eps} steps={args.steps} reps={args.reps} "
          f"(horizonte de Lyapunov ~145)\n")

    # catalogo de candidatos no estado de repouso
    u0 = G.Universe(cfg)
    for _ in range(args.burn):
        u0.step()
    lab, csz, bi, bj = components(u0)
    adj = adjacency(bi, bj, cfg.N)

    deg = np.array([len(a) for a in adj])
    conn = np.nonzero(csz >= 4)[0]
    isol = np.nonzero(csz == 1)[0]
    print(f"componentes: {int((csz>=4).sum())} particulas em corpos, "
          f"{int((csz==1).sum())} isoladas, grau maximo={int(deg.max())}")

    results = {}
    for kind, pool in (("corpo", conn), ("isolada", isol)):
        if pool.size == 0:
            print(f"  {kind}: sem candidatos")
            continue
        rng = np.random.default_rng(1234)
        pick = rng.choice(pool, size=min(args.reps, pool.size), replace=False)
        lams, lams_loc, lams_glob = [], [], []
        for idx in pick:
            idx = int(idx)
            a, b = clone_at(cfg, args.burn)
            b.x[idx] = (b.x[idx] + args.eps) % L
            gd = bfs(adj, idx, maxd=1)
            D = growth(a, b, args.steps, L, args.eps)
            lam, npts = fit_lambda(D, args.eps * 10, 0.02 * L)
            if np.isfinite(lam):
                lams.append(lam)
                # subconjuntos: vizinhos de grafo vs resto
                dd = a.x - b.x
                dd = dd - L * np.round(dd / L)
                loc = gd == 1
                glob = gd < 0
                if loc.sum() and glob.sum():
                    dl = np.linalg.norm(dd[loc], axis=1).mean()
                    dg = np.linalg.norm(dd[glob], axis=1).mean()
                    lams_loc.append(dl)
                    lams_glob.append(dg)
        if lams:
            results[kind] = dict(
                n=len(lams), lambda_=float(np.median(lams)),
                lambda_std=float(np.std(lams)),
                final_loc=float(np.median(lams_loc)) if lams_loc else np.nan,
                final_glob=float(np.median(lams_glob)) if lams_glob else np.nan,
            )
            r = results[kind]
            print(f"  {kind:9s} n={r['n']:2d}  lambda={r['lambda_']:+.4f} "
                  f"+-{r['lambda_std']:.4f}  \n"
                  f"            divergencia final: vizinhos={r['final_loc']:.3e} "
                  f"resto={r['final_glob']:.3e}  "
                  f"razao={r['final_loc']/max(1e-30,r['final_glob']):.2f}x")

    print()
    print("=" * 78)
    print("VEREDITO")
    print("=" * 78)
    if "corpo" in results and "isolada" in results:
        lc = results["corpo"]["lambda_"]
        li = results["isolada"]["lambda_"]
        R = lc / li if abs(li) > 1e-9 else float("inf")
        print(f"lambda(corpo)   = {lc:+.4f}")
        print(f"lambda(isolada) = {li:+.4f}")
        print(f"RAZAO = {R:.2f}")
        if R > 1.6:
            print("-> A REDE AMPLIFICA: perturbar um membro cresce mais rapido")
        elif R < 0.62:
            print("-> A REDE AMORTECE: o corpo absorve a perturbacao")
        else:
            print("-> sem diferenca mensuravel: o caos local domina, a rede nao")
            print("   altera a taxa de crescimento")
        results["ratio"] = R
    else:
        print("faltou um dos regimes")
    json.dump(results, open("relatorios/ablacao3.json", "w"), indent=2)
    print("\nsalvo em relatorios/ablacao3.json")


if __name__ == "__main__":
    main()
