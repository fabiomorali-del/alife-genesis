#!/usr/bin/env python3
"""O patch espectral esta REALMENTE instalado?

Risco: se a assinatura do wrapper nao bater com a do `_diffuse`, o monkeypatch
e' ignorado em silencio e os dois "solvers" sao o mesmo codigo -- nesse caso
"resultado identico" nao e fisica, e' a mesma funcao rodando duas vezes.

Assinatura real: _diffuse(G, Gn, W, H, C, D, decay, dt, nsub, wall, k_bar, L)
  G  = campo de entrada (1-D, W*H*C, canal mais interno)
  Gn = buffer de saida

Uso: python teste_patch_espectral.py
"""
import inspect
import sys

import numpy as np

sys.path.insert(0, "/media/fabio/NVME Dados/alife")
import genesis_v1 as G
from probe_espectral_vs_explicito import instalar_espectral

W = H = 48
C = 6
L = 1.0
D, decay, dt = 0.35, 0.02, 0.005
DX2 = (L / W) ** 2
NSUB = max(1, int(np.ceil(D * dt / (0.2 * DX2))))


def campo(seed):
    rng = np.random.default_rng(seed)
    return (rng.random(W * H * C) * 0.1).astype(np.float64)


def roda(nsub):
    a = campo(7)
    b = np.zeros(W * H * C)
    wall = np.zeros(W * H * C)   # njit exige array, nao None
    G._diffuse(a, b, W, H, C, D, decay, dt, nsub, wall, 0.0, L)
    return b.copy()


def main():
    orig_sig = inspect.signature(G._diffuse)
    original = instalar_espectral()
    new_sig = inspect.signature(G._diffuse)
    n_ok = len(orig_sig.parameters) == len(new_sig.parameters)
    print(f"assinatura original : {orig_sig}")
    print(f"assinatura instalada: {new_sig}")
    print(f"mesma aridade: {n_ok}")

    # Com nsub=1 o explicito e' grosseiramente impreciso; o espectral e' exato.
    # Se o patch estiver ativo, a diferenca tem de ser visivel.
    a = roda(1)
    G._diffuse = new_sig and G._diffuse  # mantem instalado
    b = roda(1)
    # roda de novo com o original para comparar contra si mesmo
    G._diffuse = original
    a2 = roda(1)
    G._diffuse = instalar_espectral() and G._diffuse  # reinstala

    d_patch = np.abs(a - b).max()      # espectral vs espectral (deve ser 0)
    d_real = np.abs(a - a2).max()      # espectral vs explicito (deve ser > 0)
    print(f"\n|espectral - espectral|  (sanidade, deve ser 0): {d_patch:.3e}")
    print(f"|espectral - explicito|  (nsub=1, deve ser >0): {d_real:.3e}")

    G._diffuse = original
    ok = n_ok and d_patch == 0.0 and d_real > 1e-10
    print(f"\nVEREDITO: {'PATCH FUNCIONA' if ok else 'PATCH NAO ESTA SENDO APLICADO'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
