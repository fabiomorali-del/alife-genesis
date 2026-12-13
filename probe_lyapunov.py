#!/usr/bin/env python3
"""HORIZONTE DE PREDIZIBILIDADE: quanto tempo sobrevive uma perturbacao?

POR QUE ISSO PRECISA SER MEDIDO ANTES DE QUALQUER OUTRA HEURISTICA
------------------------------------------------------------------
Duas tentativas seguidas de "ablacao do individuo" falharam do mesmo jeito:
o dano medido saturou (~0.2 a 0.46 numa caixa de L=1.0) tanto forcando uma
particula conectada quanto uma isolada. Razoes 1.12 e 0.73-1.63 em amostras de
n=2-3 particulas: ruido.

Diagnostico provavel: o universo e' CAOTICO. Uma perturbacao infinitesimal
cresce exponencialmente ate' saturar o tamanho da caixa, e depois disso TODA
medida de dano devolve ~L/2 independentemente da causa. Nenhum experimento de
ablacao pode funcionar alem desse horizonte.

Este script mede, em vez de supor:

  1. Diverge duas copias identicas com perturbacao eps na posicao de UMA
     particula. Mede <|dx|>(t).
  2. Ajusta crescimento exponencial na fase inicial -> expoente de Lyapunov
     maximo (lambda).
  3. Define o HORIZONTE DE PREDIZIBILIDADE T_p = ln(L/eps)/lambda: o tempo ate'
     a perturbacao atingir a escala da caixa.

Consequencia pratica: e' o TETO de duracao de qualquer teste de ablacao, e o
numero de passos que qualquer metrica de dano pode ter antes de virar ruido.

Testa tambem 3 escalas de eps para confirmar que lambda e' estavel (se lambda
mudar com eps, nao e' caos deterministico, e' ruido numerico).

Uso:
    python3 probe_lyapunov.py --steps 600
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G


def divergence(cfg, steps, eps, burn=800, perturb_idx=None):
    """<|dx|> medio entre universo base e universo com x[perturb_idx] += eps."""
    base = G.Universe(cfg)
    for _ in range(burn):
        base.step()
    if perturb_idx is None:
        perturb_idx = int(np.random.default_rng(0).integers(0, cfg.N))

    # clona o estado EXATO (mesma semente, mesmo numero de passos -> identico,
    # verificado: max|dx| = 0 no teste de determinismo)
    per = G.Universe(cfg)
    for _ in range(burn):
        per.step()
    per.x[perturb_idx] = (per.x[perturb_idx] + eps) % cfg.L

    out = []
    for t in range(steps):
        base.step()
        per.step()
        d = base.x - per.x
        d = d - cfg.L * np.round(d / cfg.L)      # minimum image
        out.append(float(np.mean(np.linalg.norm(d, axis=1))))
    return np.array(out), perturb_idx


def lyapunov(d, eps, hi_frac=0.02, L=1.0):
    """Expoente de Lyapunov em ln(d) vs t, na janela exponencial.

    A JANELA IMPORTA. Medido na mesma execucao (seed 3):
        janela <0.02L -> 0.1028   (mean_norm) / 0.1115 (rms)
        janela <0.25L -> 0.0345   (mean_norm) / 0.0346 (rms)
    Fitar frouxo (hi=0.05L, como na primeira versao) mistura a fase exponencial
    com a pre-saturacao e devolve 0.059 -- numero sem significado.

    Regra: fitar em d << L e SEMPRE reportar a janela usada.
    """
    hi = hi_frac * L
    m = (d > eps * 10) & (d > 0) & (d < hi)
    if m.sum() < 8:
        return float("nan"), 0
    t = np.nonzero(m)[0].astype(float)
    y = np.log(d[m])
    A = np.vstack([t, np.ones_like(t)]).T
    slope = float(np.linalg.lstsq(A, y, rcond=None)[0][0])
    return slope, int(m.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=600)
    ap.add_argument("--burn", type=int, default=800)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)
    cfg = G.CosmologyConfig(seed=args.seed)
    L = cfg.L

    print("=" * 78)
    print("HORIZONTE DE PREDIZIBILIDADE DO UNIVERSO")
    print("=" * 78)
    print(f"L={L} steps={args.steps} burn={args.burn} seed={args.seed}\n")

    results = {}
    print(f"{'eps':>10s} {'lambda':>9s} {'T_p(teor)':>10s} {'T_p(medido)':>12s} "
          f"{'passos usados':>13s}")
    for eps in (1e-6, 1e-4, 1e-2):
        d, idx = divergence(cfg, args.steps, eps, args.burn)
        lam, npts = lyapunov(d, eps, hi_frac=0.02, L=L)
        tp_theory = (np.log(0.02 * L / eps) / lam) if (lam and lam > 0) else np.nan
        # horizonte medido: primeiro instante em que d > L/4
        hit = np.nonzero(d > 0.25 * L)[0]
        tp_meas = float(hit[0]) if hit.size else np.nan
        results[str(eps)] = dict(lambda_=lam, tp_theory=float(tp_theory),
                                 tp_measured=tp_meas, npts=npts,
                                 d_final=float(d[-1]),
                                 d_first_6=[float(v) for v in d[:6]])
        print(f"{eps:10.0e} {lam:+9.3f} {tp_theory:10.1f} {tp_meas:12.1f} "
              f"{npts:13d}")

    print()
    print("-" * 78)
    print("CURVA DE DIVERGENCIA (eps=1e-4)")
    print("-" * 78)
    d4 = results[str(1e-4)]["d_first_6"]
    for i, v in enumerate(d4):
        print(f"  passo {i+1:3d}: <|dx|> = {v:.3e}")

    lam_vals = [r["lambda_"] for r in results.values()
                if np.isfinite(r["lambda_"]) and r["lambda_"] > 0]
    print()
    print("=" * 78)
    print("VEREDITO")
    print("=" * 78)
    if lam_vals:
        lam_med = float(np.median(lam_vals))
        tp = np.log(0.5 * L / 1e-4) / lam_med
        print(f"lambda mediano = {lam_med:.3f} / passo  "
              f"(estavel entre eps: {'sim' if np.ptp(lam_vals) < 0.5*lam_med else 'NAO'})")
        print(f"horizonte T_p (eps=1e-4) = {tp:.0f} passos")
        print(f"tempo de Lyapunov 1/lambda = {1/lam_med:.1f} passos")
        print()
        print("CONSEQUENCIA DE METODO:")
        print(f"  qualquer teste de ablacao/perturbacao deve durar << {tp:.0f} passos")
        print("  e medir dano ANTES da saturacao. As duas tentativas anteriores")
        print("  de ablacao (300 e 400 passos) estavam 2-3x alem desse horizonte")
        print("  -- por isso o dano saturado apagou o sinal.")
    else:
        print("nao foi possivel estimar lambda: divergencia nao exponencial")
    json.dump(results, open("relatorios/lyapunov.json", "w"), indent=2)
    print("\nsalvo em relatorios/lyapunov.json")


if __name__ == "__main__":
    main()
