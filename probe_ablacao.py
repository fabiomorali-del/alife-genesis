#!/usr/bin/env python3
"""H2 REAL: ABLACAO DO INDIVIDUO -- a estrutura transfere perturbacao?

INVENCAO
--------
Pergunta: se eu tomar UMA particula e obriga-la a seguir um caminho que nao e'
o dela, o COLETIVO sente? Se o individuo for irrelevante (gas), ninguem nota.
Se ele for membro de uma estrutura (fio de polimero), a perturbacao se propaga.

O CONTROLE QUE TORNA O TESTE VALIDO
-----------------------------------
Problema: o motor compartilha np.random global e o numero de sorteios por passo
depende das posicoes (listas de pares). Logo, no instante em que as posicoes
divergem, o fluxo do RNG dessincroniza e TODO universo diverge -- mesmo que a
particula forcada fosse irrelevante. Uma divergencia crua nao prova nada.

Solucao: dois experimentos com o MESMO deslocamento e o MESMO mecanismo de
dessincronizacao, diferindo so' na posicao estrutural da particula:

    D_conectada : forca uma particula que esta' num componente >= 4
    D_isolada   : forca uma particula que esta' sozinha (componente == 1)

    R = D_conectada / D_isolada

  R ~ 1  : a estrutura nao importa; o dano e' so' caos do RNG
  R >> 1 : estar dentro de uma estrutura faz a perturbacao viajar

Isto e' um teste de emergencia com controle de confundidor embutido -- o mesmo
rigor que faltou na MI do L12/L15.

Medida de dano (geometrica, nao euclidiana): distancia media entre as posicoes
das outras particulas, normalizada pelo tamanho da caixa. Imune a particulas
que atravessam a borda periodica.

Uso:
    python3 probe_ablacao.py --steps 400 --delta 0.05
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G


def components(u):
    bi, bj, _ = u.active_bonds()
    n = u.cfg.N
    if bi.size == 0:
        return np.zeros(n, dtype=np.int64), np.ones(n, dtype=np.int64)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    return lab, sizes[lab]


def run(cfg, steps, burn, force_idx=None, traj=None, delta=0.0):
    """Roda o universo. Se force_idx dado, sobrepoe x e v daquela particula.

    `traj` = array (steps,2) de posicoes que a particula DEVE seguir, ja com o
    delta aplicado. A velocidade e' derivada da trajetoria para que a imposicao
    seja fisicamente consistente (nao teleporte).
    """
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    frames = []
    for t in range(steps):
        u.step()
        if force_idx is not None and t < len(traj):
            prev = u.x[force_idx].copy()
            u.x[force_idx] = traj[t]
            u.v[force_idx] = (traj[t] - prev) / max(1e-9, G.DT)
        if t % 20 == 0:
            frames.append(u.x.copy())
    return u, np.array(frames)


def damage(frames_a, frames_b, exclude):
    """Distancia media entre configuracoes, em unidades de L, sem `exclude`."""
    L = 1.0
    tot, n = 0.0, 0
    for fa, fb in zip(frames_a, frames_b):
        d = fa - fb
        d = d - L * np.round(d / L)      # minimum image
        m = np.ones(len(d), dtype=bool)
        m[exclude] = False
        tot += float(np.mean(np.linalg.norm(d[m], axis=1)))
        n += 1
    return tot / max(1, n)


def pick(cfg, burn, kind):
    """Escolhe o alvo: 'conectada' (comp >= 4) ou 'isolada' (comp == 1)."""
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    lab, csz = components(u)
    if kind == "conectada":
        cands = np.nonzero(csz >= 4)[0]
        # pega a maior componente e escolhe quem esta' mais no meio dela
        big = csz.max()
        cands = np.nonzero(csz == big)[0]
    else:
        cands = np.nonzero(csz == 1)[0]
    if cands.size == 0:
        return None, u, lab, csz
    if kind == "conectada":
        c = cands
        dmed = np.array([np.mean(np.linalg.norm(
            u.x[cands] - u.x[i], axis=1)) for i in c])
        idx = int(cands[np.argmin(dmed)])
    else:
        others = u.x
        dmin = np.array([np.min(np.linalg.norm(others - u.x[i], axis=1)
                                + np.eye(len(others))[i] * 1e9)
                         for i in cands[:200]])
        idx = int(cands[np.argmax(dmin)])
    return idx, u, lab, csz


def trajectory_of(cfg, burn, steps, idx):
    """Trajetoria de referencia da particula idx a partir do estado de repouso."""
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    tr = np.empty((steps, 2))
    for t in range(steps):
        u.step()
        tr[t] = u.x[idx]
    return tr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--burn", type=int, default=800)
    ap.add_argument("--delta", type=float, default=0.05)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)
    cfg = G.CosmologyConfig(seed=args.seed)

    print("=" * 78)
    print("ABLACAO DO INDIVIDUO: a estrutura traslada a perturbacao?")
    print("=" * 78)
    print(f"delta = {args.delta} L, steps = {args.steps}, burn = {args.burn}")

    # baseline
    base_u, base_f = run(cfg, args.steps, args.burn)
    print(f"baseline: {base_u.step_idx} passos, {base_u.active_bonds()[0].size} ligacoes")

    res = {}
    for kind in ("conectada", "isolada"):
        idx, _, lab, csz = pick(cfg, args.burn, kind)
        if idx is None:
            print(f"  {kind}: sem candidato")
            continue
        tr = trajectory_of(cfg, args.burn, args.steps, idx)
        # desloca a trajetoria: mesmo caminho, posicao diferente
        tr_shift = (tr + args.delta) % 1.0
        ab_u, ab_f = run(cfg, args.steps, args.burn, force_idx=idx,
                         traj=tr_shift, delta=args.delta)
        D = damage(base_f, ab_f, exclude=[idx])
        res[kind] = dict(idx=int(idx), comp_size=int(csz[idx]), damage=D)
        print(f"  {kind:10s} idx={idx:4d} comp={int(csz[idx]):3d}  dano={D:.6f}")

    print()
    if "conectada" in res and "isolada" in res:
        dc, di = res["conectada"]["damage"], res["isolada"]["damage"]
        R = dc / di if di > 1e-12 else float("inf")
        print("-" * 78)
        print(f"  dano forcando CONECTADA : {dc:.6f} (comp={res['conectada']['comp_size']})")
        print(f"  dano forcando ISOLADA   : {di:.6f} (comp={res['isolada']['comp_size']})")
        print(f"  RAZAO R = {R:.2f}")
        if R > 3:
            print("  -> A ESTRUTURA IMPORTA: perturbar um membro viaja para o coletivo")
        elif R > 1.3:
            print("  -> efeito fraco mas presente")
        else:
            print("  -> sem efeito estrutural: o dano e' caos do RNG, nao propagacao")
        res["ratio"] = R

    json.dump(res, open("relatorios/ablacao.json", "w"), indent=2)
    print("\nsalvo em relatorios/ablacao.json")


if __name__ == "__main__":
    main()
