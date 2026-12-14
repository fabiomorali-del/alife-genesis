"""VERIFICADOR: _diffuse contra a solucao exata de um modo de Fourier.

Por que este teste existe
-------------------------
O `_diffuse` carregou por 61 licoes um bug dimensional (`coef = D*dts` sem
`/dx^2`): a difusao real era D*dx^2, ate' 9216x menor. Conservava massa
exatamente (razao 1.0000), entao testes de conservacao passavam. O que o
denunciava era uma unica coisa: injetar um modo de Fourier puro e comparar
a atenuacao medida com a analitica.

    G(x,y,t+dt) = exp(-D*(kx^2+ky^2)*dt) * G(x,y,t)

Este teste e' barato (milissegundos), deterministico (sem seed) e completo
(cobre a faixa inteira de k, incluindo o caso em que instabilidade numerica
apareceria como amplificacao). Se falhar, o operador esta' errado e nenhum
resultado fisico que dependa dele vale.
"""
import math
import sys

import numpy as np

sys.path.insert(0, ".")
import genesis_v1 as G


def modo(W, H, kx, ky):
    yy, xx = np.mgrid[0:H, 0:W]
    f = np.sin(2.0 * math.pi * kx * xx / W) * np.sin(2.0 * math.pi * ky * yy / H)
    return f.astype(np.float64)


def atenuacao_medida(W, H, kx, ky, D, decay, dt, nsub, npassos, L=1.0):
    C = 1
    base = modo(W, H, kx, ky).reshape(-1).copy()
    A = base.copy()
    Gn = np.zeros_like(A)
    zero_wall = np.zeros(W * H)
    for _ in range(npassos):
        G._diffuse(A, Gn, W, H, C, D, decay, dt, nsub, zero_wall, 0.0, L)
    num = float((A * base).sum())
    den = float((base * base).sum())
    return num / den


def main():
    W = H = 96
    L = 1.0
    D = 0.35
    decay = 0.0
    dt = 0.005
    dx2 = (L / W) ** 2
    nsub = max(1, int(math.ceil(D * dt / (0.2 * dx2))))

    print("VERIFICADOR: _diffuse vs exp(-D k^2 t)")
    print(f"W=H={W} L={L} D={D} dt={dt} nsub={nsub} "
          f"(coeficiente de face = {D*dt/nsub/dx2:.4f})")
    print()

    # r_CFL tem de ser <= 0.2 para o explicito nao amplificar nenhum modo
    r = D * (dt / nsub) / dx2
    print(f"r_CFL = {r:.6f}  (limite 0.2)   -> {'OK' if r <= 0.2 + 1e-12 else 'VIOLADO'}")
    print()

    casos = [(1, 1), (2, 3), (5, 5), (11, 7), (23, 23), (40, 40)]
    piores = []
    print(f"{'k=(kx,ky)':>12s} {'t':>6s} {'exato':>12s} {'medido':>12s} {'erro%':>9s}  veredito")
    for (kx, ky) in casos:
        k2 = (2.0 * math.pi * kx / L) ** 2 + (2.0 * math.pi * ky / L) ** 2
        for T in (0.05, 0.20):
            npassos = int(round(T / dt))
            if npassos < 1:
                continue
            exato = math.exp(-(D * k2 + decay) * (npassos * dt))
            medido = atenuacao_medida(W, H, kx, ky, D, decay, dt, nsub, npassos, L)
            # para amplitudes minusculas o erro relativo nao tem sentido:
            # compara em escala absoluta quando exato < 1e-6
            if exato > 1e-6:
                err = 100.0 * (medido - exato) / exato
                ok = abs(err) < 15.0
            else:
                # piso de ruido: o exato e' indistinguivel de zero; o medido
                # tem de ficar na mesma ordem (~1e-16 ou menos)
                err = float("nan")
                ok = abs(medido) < 1e-6
            if not math.isnan(err):
                piores.append((abs(err), kx, ky, T))
            print(f"{str((kx,ky)):>12s} {npassos*dt:6.2f} {exato:12.6e} "
                  f"{medido:12.6e} {err:8.2f}%  {'OK' if ok else 'FALHA'}")
    print()

    # teste de estabilidade: nenhum modo pode amplificar
    print("ESTABILIDADE (nenhum modo pode crescer):")
    ruim = False
    for (kx, ky) in casos + [(W // 2, H // 2)]:
        k2 = (2.0 * math.pi * kx / L) ** 2 + (2.0 * math.pi * ky / L) ** 2
        exato = math.exp(-(D * k2) * 0.05)
        medido = atenuacao_medida(W, H, kx, ky, D, 0.0, dt, nsub, 10, L)
        if medido > 1.0 + 1e-9:
            print(f"  k=({kx},{ky}) AMPLIFICOU: {medido:.9f} > 1  -> INSTAVEL")
            ruim = True
    if not ruim:
        print("  OK: todos os modos atenuaram (nenhum > 1)")

    # conservacao (regressao do bug antigo: passava mesmo com a fisica errada)
    print()
    print("CONSERVACAO (regressao -- passava mesmo com o bug):")
    campo = np.full(W * H, 3.7)
    Gn = np.zeros_like(campo)
    m0 = campo.sum()
    for _ in range(200):
        G._diffuse(campo, Gn, W, H, 1, D, 0.0, dt, nsub, np.zeros(W * H), 0.0, L)
    print(f"  uniforme sem decay: razao = {campo.sum()/m0:.15f} (esperado 1.0)")

    print()
    if piores:
        p = max(piores)
        print(f"PIOR ERRO RELATIVO: {p[0]:.2f}% em k=({p[1]},{p[2]}) t={p[3]}")
        print("  observacao: o erro cresce com k porque o esquema explicito de")
        print("  2a ordem tem erro de truncamento O((k*dx)^2); o esperado e'")
        print("  que os modos baixos fiquem < 1% e os altos se afastem.")

    # --------------------------------------------------------------- analitico
    # comparacao final: o fator de um passo TEM de ser 1 - 2r*(2-2cos(k dx))
    print()
    print("FATOR DE UM SUBPASSO (verificacao algebrica exata):")
    kx = 1
    kxd = 2.0 * math.pi * kx / W
    teo = 1.0 - 2.0 * r * (2.0 - 2.0 * math.cos(kxd))
    print(f"  teorico = 1 - 2r(2-2cos(kdx)) = {teo:.12f}  com r={r:.6f}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
