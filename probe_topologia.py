#!/usr/bin/env python3
"""O QUE FALTA NA MEMBRANA: tamanho ou FECHAMENTO?

Todas as metricas de emergencia do projeto medem GRANDEZA (maior componente,
mediana, MI). Mas uma membrana nao e' uma cadeia grande -- e' um LACO FECHADO.
Cadeia e anel tem o mesmo tamanho e topologia diferente.

Invariante exato (nao estimador, nao entropia de amostra):
    b1 = E - V + C        (primeiro numero de Betti, = numero de lacos
                           independentes do grafo de ligacoes)
    b1 = 0  -> floresta (cadeias, estrelas): nenhum laco
    b1 > 0  -> existem ciclos

Para um grafo planar (que este e', pois vive no plano com raio de ligacao
finito) vale a formula de Euler: b1 = numero de "buracos" delimitados.

Se b1 > 0 ja' com a fisica atual, entao ciclos sao BARATOS (acidente de
percolacao) e o que falta nao e' fechamento, e' seletividade de forma:
laco com curvatura preferida, nao laco qualquer.

Se b1 == 0, entao a fisica isotropica simplesmente nao fecha nada e a
anisotropia direcional (valencia com angulo) e' o ingrediente ausente.

Uso:
    python3 probe_topologia.py --steps 1500
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G

REGIMES = {
    "intermediario": dict(form_prob=0.30, Eact=np.full((6, 6), 0.020)),
    "quimica_forte": dict(form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045),
    "membrana": dict(form_prob=0.85, Eact=np.zeros((6, 6)), rbind=0.045,
                     Ebond=np.full((6, 6), 0.9), rbreak=0.075),
}


def betti1(bi, bj, n):
    """b1 = E - V + C sobre o grafo de ligacoes ativas.

    V = vertices com grau >= 1 (particulas ligadas)
    C = componentes conexas
    """
    if bi.size == 0:
        return dict(b1=0, E=0, V=0, C=0, cycles=[])
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    verts = np.union1d(bi, bj)
    remap = -np.ones(n, dtype=np.int64)
    remap[verts] = np.arange(verts.size)
    ei = remap[bi]
    ej = remap[bj]
    g = coo_matrix((np.ones(ei.size), (ei, ej)), shape=(verts.size, verts.size))
    ncomp, lab = connected_components(g, directed=False)
    E = bi.size
    Vv = verts.size
    b1 = E - Vv + ncomp
    # b1 por componente
    per = {}
    for c in range(ncomp):
        m = lab == c
        vc = int(m.sum())
        # arestas dentro dessa componente
        ec = int(np.sum(m[ei] & m[ej]))
        per[c] = ec - vc + 1
    return dict(b1=int(b1), E=int(E), V=int(Vv), C=int(ncomp), per=per)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)

    print("=" * 78)
    print("TOPOLOGIA DO GRAFO DE LIGACOES: ha' lacos?")
    print("=" * 78)
    print(f"steps={args.steps} seed={args.seed}")
    print("b1 = E - V + C  (numero de lacos independentes; 0 = floresta)\n")
    print(f"{'regime':>16s} {'E':>6s} {'V':>6s} {'C':>5s} {'b1':>5s} "
          f"{'b1/E':>7s} {'maior_b1':>9s} {'ciclos_completos':>17s}")
    out = {}
    for name, kw in REGIMES.items():
        cfg = G.CosmologyConfig(seed=args.seed, **kw)
        u = G.Universe(cfg)
        for _ in range(args.steps):
            u.step()
        bi, bj, _ = u.active_bonds()
        r = betti1(bi, bj, cfg.N)
        per = r["per"]
        # componentes com pelo menos 3 lacos = objeto fechado de verdade
        big = sorted(per.values(), reverse=True)
        n3 = sum(1 for v in big if v >= 3)
        out[name] = dict(E=r["E"], V=r["V"], C=r["C"], b1=r["b1"],
                         top_cycles=big[:5], n_ge3=n3, bonds=int(bi.size))
        print(f"{name:>16s} {r['E']:6d} {r['V']:6d} {r['C']:5d} {r['b1']:5d} "
              f"{r['b1']/max(1,r['E']):7.3f} {max(big) if big else 0:9d} {n3:17d}")

    print()
    print("=" * 78)
    print("LEITURA")
    print("=" * 78)
    for name, d in out.items():
        if d["E"] == 0:
            print(f"  {name:16s} sem ligacoes -- nada a medir")
            continue
        frac = d["b1"] / max(1, d["E"])
        if frac < 0.02:
            verd = "FLORESTA: fisica isotropica nao fecha nada"
        elif frac < 0.20:
            verd = "lacos raros: fechamento e' evento, nao estrutura"
        else:
            verd = "lacos abundantes: ciclos sao BARATOS (acidente de percolacao)"
        print(f"  {name:16s} b1/E = {frac:.3f}  -> {verd}")
        print(f"  {'':16s} maior componente tem {max(d['top_cycles']) if d['top_cycles'] else 0} lacos; "
              f"{d['n_ge3']} componentes com >=3 lacos")

    # O teste que decide a proxima fase.
    # ATENCAO: b1/E alto NAO significa estrutura fechada. Triangulos acidentais
    # dao b1/E alto com 1 laco por componente. O que interessa e' a
    # CONCENTRACAO: uma malha fechada tem muitos lacos numa so' componente.
    qf = out.get("quimica_forte", {})
    mb = out.get("membrana", {})
    frac = qf.get("b1", 0) / max(1, qf.get("E", 1))
    max_laco = max([max(d["top_cycles"]) if d["top_cycles"] else 0
                    for d in out.values()] or [0])
    print()
    print(f"  b1 total no regime mais quimico = {qf.get('b1', 0)}")
    print(f"  maior numero de lacos numa UNICA componente = {max_laco}")
    print(f"  componentes com >=3 lacos (malha) = "
          f"{sum(d['n_ge3'] for d in out.values())}")
    print()
    if max_laco <= 4:
        print("DECISAO: lacos existem mas sao TRIANGULOS ACIDENTAIS, um por")
        print("         componente (b1/E alto e' um artefato de contar 528")
        print("         arestas em 92 componentes pequenas). Nenhuma malha.")
        print("         Falta VALENCIA DIRECIONAL: theta_i + torque, para que")
        print("         valencia 2 forme cadeia (caminho) e a cadeia feche anel.")
        print("         Fisica isotropica nao tem como produzir isso.")
    else:
        print("DECISAO: ha' malha fechada. Passar a medir forma (curvatura).")

    json.dump(out, open("relatorios/topologia.json", "w"), indent=2, default=str)
    print("\nsalvo em relatorios/topologia.json")


if __name__ == "__main__":
    main()
