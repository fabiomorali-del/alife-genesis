#!/usr/bin/env python3
"""Calibracao empirica das metricas de emergencia.

Roda regimes com resultado conhecido (gas ideal, cristal, quimica)
e mede H normalizada, LZ normalizado por controle e MI corrigida.
Serve para fixar as faixas do fitness e do diagnostico com dados.
"""
import math, json
import numpy as np
import genesis_v1 as G

def regime(nome):
    c = G.CosmologyConfig()
    if nome == "gas":
        c.A = np.zeros((G.K, G.K))
        c.T_bath = 0.35
        c.form_prob = 0.0
        c.rad_base = 0.0
    elif nome == "cristal":
        c.A = np.full((G.K, G.K), 0.55)
        np.fill_diagonal(c.A, 0.8)
        c.T_bath = 0.004
        c.gamma = 6.0
        c.form_prob = 0.0
        c.rad_base = 0.0
    elif nome == "quimica_forte":
        c.Eact = np.full((G.K, G.K), 0.004)
        c.form_prob = 0.9
        c.rbind = 0.045
    elif nome == "membrana":
        # hidrofobia forte + valencia lipidica: deve fechar aneis
        c.A[0, 1] = -0.60
        c.A[1, 1] = 0.55
        c.Eact[1, 1] = 0.006
        c.form_prob = 0.8
    c.seed = 11
    return c

rows = []
for nome in ("gas", "cristal", "intermediario", "quimica_forte", "membrana"):
    cfg = regime(nome)
    tel = G.TelemetryEngine(cfg)
    u = G.Universe(cfg)
    for _ in range(600):
        u.step()
    rep = tel.measure(u)
    row = dict(regime=nome, bonds=rep["bonds"], largest=rep["largest_component"],
               meanC=rep["mean_component"], kinds=rep["size_kinds"],
               bondfrac=rep["bond_fraction"], MI=rep["mutual_info_bits"],
               MInull=rep["mutual_info_null_bits"], NE=rep["noneq_ratio"],
               Hn=rep["shannon_norm"], cv=rep["clustering_cv"],
               LZ=rep["lz_ratio"], phi=rep["fitness_cosmos"],
               diag=rep["diagnosis"], note=rep["note"])
    rows.append(row)
    print(json.dumps(row, ensure_ascii=False, indent=1))

print("\n=== RESUMO ===")
print(f"{'regime':16s} {'lig':>5s} {'maior':>6s} {'medC':>6s} {'kinds':>6s} "
      f"{'MI':>7s} {'NE':>7s} {'Hn':>6s} {'cv':>6s} {'LZ':>6s} {'phi':>6s}  diag")
for r in rows:
    print(f"{r['regime']:16s} {r['bonds']:5d} {r['largest']:6d} {r['meanC']:6.2f} "
          f"{r['kinds']:6d} {r['MI']:7.4f} {r['NE']:7.3f} {r['Hn']:6.3f} "
          f"{r['cv']:6.2f} {r['LZ']:6.3f} {r['phi']:6.3f}  {r['diag']}")
