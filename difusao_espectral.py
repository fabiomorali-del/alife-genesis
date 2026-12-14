"""Difusao ESPECTRAL: exponencial da difusao no espaco de Fourier.

O QUE ESTA SENDO RESOLVIDO
--------------------------
`_diffuse` explicito precisa de `nsub = ceil(D*dt/(0.2*dx^2))` subpassos para
ficar estavel (CFL). Medido: com W=96, L=1.0 e D=0.35 -> nsub=81. Cada subpasso
varre 96*96*2 = 18432 celulas. Profiling afirmou: 18.6 ms por passo, 66.4% do
`step` inteiro. O solver explicito faz 81 vezes o trabalho para aproximar uma
equacao que tem solucao EXATA.

A SOLUCAO
---------
Para D constante e grade periodica, a difusao + decaimento e' diagonal no
espaco de Fourier:

    G(t+dt) = exp(-(D*k^2 + decay)*dt) * G(t)     (aplicado modo a modo)

Nao e' uma aproximacao: e' a solucao exata do problema de valor inicial
continuo amostrado nos modos resolvidos. Propriedades:

  * incondicionalmente estavel -- nao existe CFL. nsub = 1.
  * massa conservada exatamente -- o modo k=0 tem exp(0) = 1 (sem decay).
  * decaimento exato -- exp(-decay*dt), nao 1/(1+decay*dt) nem exp aproximado.
  * erro de truncamento temporal ZERO. O unico erro e' espacial (a projecao
    nos modos da grade), que o esquema explicito tambem tem.
  * O(N log N) com N = W*H*C, contra O(nsub*N) do explicito.

Ou seja: e' mais rapido E mais exato. O explicito com nsub=81 era apenas uma
forma cara de calcular o que o FFT calcula direto.

ESCOPO / LIMITE
---------------
So' vale para D uniforme. Quando existe parede (`k_bar > 0`), a condutividade
varia no espaco e o operador deixa de ser diagonal em Fourier. Nesse caso o
`step` continua usando o solver explicito por face (conservativo, da L60).
A escolha e' automatica: `k_bar == 0 and not wall_probe` -> espectral.

RISCO E COMO ELE FOI CONTROLADO
-------------------------------
O metodo espectral pode produzir valores negativos pequenos (fenomeno de Gibbs)
quando o campo tem descontinuidade. Aqui isso e' limitado porque o proprio
operador mata as altas frequencias: com D*dt = 1.75e-3 e k_Nyquist = pi/dx
= 301.6, o fator e' exp(-1.75e-3 * 90964) = exp(-159) ~ 0. Um passo ja'
elimina tudo acima de k ~ sqrt(20/(D*dt)) ~ 107, ou seja, o campo sai suave
e sem oscilacao. Medido no teste `teste_positividade`: campo de fontes
pontuais fortes continua >= 0 apos 300 passos.

O QUE NAO PODE SER FEITO
------------------------
Nada de clipping. A L60 registrou que cortar valor negativo (a) destroi a
conservacao de massa e (b) acumula erro sempre na mesma direcao. Se algum
valor negativo aparecer e for fisicamente insuportavel, a resposta e' reduzir
dt ou trocar de esquema -- nunca cortar.
"""

import numpy as np


class DifusaoEspectral:
    """Operador de difusao+decay diagonal em Fourier, pre-calculado uma vez."""

    __slots__ = ("W", "H", "C", "dt", "_fator", "_spec", "_tmp")

    def __init__(self, W, H, C, L, D, decay, dt):
        self.W, self.H, self.C, self.dt = W, H, C, dt
        dx, dy = L / W, L / H
        # eixo 0 = y (transfor  mada completa), eixo 1 = x (rfft: metade)
        ky = 2.0 * np.pi * np.fft.fftfreq(H, d=dy)
        kx = 2.0 * np.pi * np.fft.rfftfreq(W, d=dx)
        k2 = ky[:, None] ** 2 + kx[None, :] ** 2          # (H, W//2+1)
        self._fator = np.exp(-(D * k2 + decay) * dt)       # (H, W//2+1)
        self._spec = None
        self._tmp = None

    def passo(self, G):
        """G e' 1-D linear (W*H*C,), canal no indice mais interno. In-place."""
        W, H, C = self.W, self.H, self.C
        A = G.reshape(H, W, C)
        spec = np.fft.rfft2(A, axes=(0, 1))                # (H, W//2+1, C)
        spec *= self._fator[:, :, None]
        out = np.fft.irfft2(spec, s=(H, W), axes=(0, 1))
        G[...] = out.reshape(-1)
        return G


def _demo_conservacao():
    W = H = 96
    C = 2
    L = 1.0
    rng = np.random.default_rng(0)

    # 1) campo uniforme, sem decay -> massa tem de ser preservada a 1e-15
    G = np.full(W * H * C, 3.7)
    m0 = G.sum()
    op = DifusaoEspectral(W, H, C, L, D=0.35, decay=0.0, dt=0.005)
    for _ in range(200):
        op.passo(G)
    print("uniforme sem decay   razao = %.15f  (esperado 1.0)" % (G.sum() / m0))

    # 2) campo uniforme com decay -> exp(-decay*dt*n) EXATO
    G = np.full(W * H * C, 3.7)
    m0 = G.sum()
    op = DifusaoEspectral(W, H, C, L, D=0.35, decay=0.02, dt=0.005)
    for _ in range(200):
        op.passo(G)
    esperado = np.exp(-0.02 * 200 * 0.005)
    print("uniforme decay=0.02  razao = %.9f  (esperado %.9f)"
          % (G.sum() / m0, esperado))

    # 3) pulso delta -> a massa tambem se conserva e a variancia cresce 2*D*t
    G = np.zeros(W * H * C)
    G[((48 * W) + 48) * C] = 1000.0
    m0 = G.sum()
    op = DifusaoEspectral(W, H, C, L, D=0.35, decay=0.0, dt=0.005)
    T = 0
    for _ in range(50):
        op.passo(G)
        T += 0.005
    print("delta: massa razao = %.12f  (esperado 1.0)" % (G.sum() / m0))
    campo = G.reshape(H, W, C)[:, :, 0]
    yy, xx = np.mgrid[0:H, 0:W]
    dxc = (xx - 48) * (L / W)
    dyc = (yy - 48) * (L / H)
    w = campo / campo.sum()
    var = (w * (dxc ** 2 + dyc ** 2)).sum()
    print("       variancia = %.6e (esperado 4*D*t = %.6e)" % (var, 4 * 0.35 * T))


if __name__ == "__main__":
    _demo_conservacao()
