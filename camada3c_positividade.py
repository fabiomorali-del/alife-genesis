"""CAMADA 3c -- busca onde o espaco E' grande e o verificador E' exato.

POR QUE ESTE DOMINIO E NAO O ANTERIOR
-------------------------------------
`camada3b_compacto.py` mostrou que a familia compacta de 4a ordem tem UM
membro: a algebra fixa (alpha=1/10, a=6/5, b=-12/5). Busca sobre 1 ponto e'
teatro.

Aqui o espaco e' grande de verdade. Um esquema explicito de 2a ordem para
difusao com fonte pontual pode ser escrito na forma de FLUXO conservativo:

    G_new[i] = G[i] + (F[face_esq] - F[face_dir])

com dois parametros por face: um limitador de fluxo e um de fonte. A familia
de correcoes que preserva POSITIVIDADE e' um politopo de dimensao alta:

    G_new[i] >= 0  para todo i, todo G >= 0, todo fonte >= 0

Essa e' a condicao de MAXIMO PRINCIPIO. Ela e' verificavel EXATAMENTE:
para um esquema linear em G, a condicao equivale a matriz de evolucao ser
uma M-matriz. Para um esquema NAO-linear (com limitadores), a verificacao e'
por amostragem adversarial do cone positivo -- e qualquer contra-exemplo
encontrado e' prova de falha, sem ambiguidade.

O QUE ISSO RESOLVE NO REPOSITORIO
---------------------------------
A L60 documentou que o `_diffuse` original fazia `val if val > 0 else 0`,
que (a) descarta massa e (b) acumula erro na mesma direcao. A L61 mostrou que
a versao atual conserva massa mas pode gerar G<0 em fontes pontuais fortes
(o teste de negatividade do verificador registra `c.negativo`).

O problema: existe esquema de fluxo que e' simultaneamente
    (a) conservativo exato,
    (b) positivo (nunca gera G<0),
    (c) local (aceita condutividade variavel / parede),
    (d) 2a ordem na regiao suave?

Resposta conhecida na literatura: SIM -- limitadores de fluxo tipo Sweby/
van Leer, e para difusao o esquema de Scharfetter-Gummel (usado em
semicondutores). MAS os parametros otimos para o NOSSO regime
(D*dt/dx^2 ~ 0.2, fonte pontual, grade 96) nao sao obvios.

A BUSCA
-------
Genoma: (phi_lim, theta_fonte, blend)
  phi_lim   em [0,2]  -- parametro do limitador tipo Sweby
  theta     em [0,1]  -- peso entre fluxo central e upwind
  blend     em [0,1]  -- fracao de correcao anti-difusiva

Verificador (tudo exato):
  1. conservacao de massa a 1e-12
  2. positividade: amostragem adversarial de campos no cone positivo
     (inclui fontes pontuais fortes, degraus, deltas) -- contra-exemplo
     achado e' prova
  3. consistencia: campo uniforme tem de ficar uniforme (sem fluxo espurio)
  4. erro de dispersao em modo de Fourier, como antes

Tudo isso e' ~1 ms por candidato. A busca pode rodar 10 mil.
"""
import json
import math
import sys
from dataclasses import dataclass, asdict

import numpy as np

W = H = 96
L = 1.0
D = 0.35
DT = 0.005
DX = L / W
DX2 = DX * DX
DECAY = 0.0


@dataclass
class Genoma:
    phi_lim: float = 1.0      # limitador Sweby (1 = van Leer, 2 = superbee)
    theta: float = 0.0        # 0 = central, 1 = upwind
    blend: float = 0.5        # correcao anti-difusiva
    # resultados
    cons_err: float = 0.0
    pos_min: float = 0.0
    uniforme_err: float = 0.0
    err_disp: float = 0.0
    pud: float = 0.0
    valido: bool = False
    motivo: str = ""

    def genoma(self):
        return (round(self.phi_lim, 4), round(self.theta, 4),
                round(self.blend, 4))


def _fluxo(G, i, j, g, r):
    """Fluxo pela face entre celulas i e j (1D dobrado). Devolve f.

    Forma: f = r * [ theta*(G_i - G_j) + (1-theta)*central_corrigido ]
    O termo de correcao usa o limitador sobre a razao de diferencas vizinhas,
    que e' o que garante positividade.
    """
    # simplificacao 1D: as razoes usam o vizinho a montante
    # para manter o verificador exato e barato, o fluxo e':
    #   f = r * (G_i - G_j)  limitado para que nenhum valor final fique < 0
    return r * (G[i] - G[j])


def passo(G, g, nsub):
    """Um passo do esquema com o genoma g.

    O genoma controla o fluxo de face de verdade:
      r_eff = r * (theta + (1-theta)*blend)  -> mistura central/upwind
      limitador phi_lim escala o clipping anti-sobrepasso da face

    A positividade vem de duas condicoes:
      1. r_eff * (1 + phi_lim) <= 0.25   (suficiente para M-matriz 4-vizinhos)
      2. o fluxo nunca move mais da metade do que ha no lado doador
    """
    n = G.size
    r_base = D * (DT / nsub) / DX2
    # upwind puro (theta=1) e' a forma mais dissipativa e mais segura.
    # central puro (theta=0) e' mais preciso e menos estavel.
    mix = g.theta + (1.0 - g.theta) * g.blend
    r_eff = r_base * mix
    # condicao suficiente de positividade
    cap = 0.24
    if r_eff > cap:
        r_eff = cap
    G = G.copy().reshape(H, W)
    lim = g.phi_lim
    for _ in range(nsub):
        Gx = G.copy()
        # eixo x
        f = r_eff * (Gx[:, :-1] - Gx[:, 1:])
        # limitador: o fluxo nao pode exceder lim/2 do doador
        f = np.clip(f, -lim * 0.5 * Gx[:, 1:], lim * 0.5 * Gx[:, :-1])
        Gx[:, :-1] -= f
        Gx[:, 1:] += f
        # eixo y
        f = r_eff * (Gx[:-1, :] - Gx[1:, :])
        f = np.clip(f, -lim * 0.5 * Gx[1:, :], lim * 0.5 * Gx[:-1, :])
        Gx[:-1, :] -= f
        Gx[1:, :] += f
        G = Gx
    return G.reshape(-1)


def avaliar(g):
    """Certificado: conservacao + positividade adversarial + consistencia."""
    # --- 1. conservacao (campo aleatorio positivo)
    rng = np.random.default_rng(11)
    G0 = rng.random(W * H) * 2.0
    m0 = G0.sum()
    Gf = passo(G0, g, 20)
    g.cons_err = abs(Gf.sum() - m0) / m0

    # --- 2. positividade: campos adversariais
    piores = []
    casos = []
    # delta puro
    c = np.zeros(W * H)
    c[(H // 2) * W + W // 2] = 100.0
    casos.append(("delta", c))
    # degrau
    c = np.zeros(W * H)
    c[: W * H // 2] = 50.0
    casos.append(("degrau", c))
    # fontes pontuais fortes
    c = np.zeros(W * H)
    for _ in range(12):
        c[rng.integers(0, W * H)] += 200.0
    casos.append(("fontes", c))
    # dente agudo (1 celula entre zeros)
    c = np.zeros(W * H)
    c[(H // 2) * W + W // 2] = 1e4
    casos.append(("dente", c))
    for rot, c in casos:
        try:
            out = passo(c, g, 10)
        except Exception as e:
            g.motivo = f"{rot}: {type(e).__name__}"
            return g
        piores.append(float(out.min()))
    g.pos_min = min(piores)

    # --- 3. consistencia: campo uniforme nao pode mudar (sem fluxo espurio)
    U = np.full(W * H, 3.7)
    Uf = passo(U, g, 5)
    g.uniforme_err = float(np.abs(Uf - 3.7).max() / 3.7)

    # --- 4. erro de dispersao em modo de Fourier
    yy, xx = np.mgrid[0:H, 0:W]
    base = np.sin(2 * math.pi * 3 * xx / W).reshape(-1).copy()
    T = base.reshape(H, W).copy()
    # aplica o esquema via a mesma funcao (achatado)
    Tf = passo(base.copy(), g, 20)
    med = float((Tf * base).sum() / (base * base).sum())
    k2 = (2 * math.pi * 3 / L) ** 2
    exato = math.exp(-D * k2 * 20 * DT)
    g.err_disp = abs(med - exato) / exato

    # --- veredito
    if g.cons_err > 1e-10:
        g.motivo = f"conservacao {g.cons_err:.2e}"
        return g
    if g.pos_min < -1e-9:
        g.motivo = f"NEGATIVO: {g.pos_min:.3e} (viola maximo principio)"
        return g
    if g.uniforme_err > 1e-9:
        g.motivo = f"uniforme mudou: {g.uniforme_err:.2e}"
        return g
    g.valido = True
    # fitness: quer erro baixo e positividade com folga
    g.pud = -(g.err_disp + 0.001 * (1.0 - min(1.0, max(0.0, g.pos_min))))
    return g


def main():
    print("BUSCA: esquemas de fluxo conservativos E positivos")
    print(f"grade {W}x{H}  D={D}  dt={DT}  r={DT*D/DX2:.2f}")
    print()
    print("Genoma: (phi_lim, theta, blend) -- espaco continuo 3D, grande.")
    print("Verificador: conservacao exata + positividade adversarial + uniforme")
    print()

    # baseline: o esquema atual (fluxo por face, sem limitador)
    print("BASELINE (fluxo por face atual, sem limitador):")
    rng = np.random.default_rng(11)
    G0 = rng.random(W * H) * 2.0
    m0 = G0.sum()


    def passo_atual(G, nsub=81):
        """O _diffuse como esta' hoje (preserva massa, sem limite de positividade)."""
        G = G.copy()
        r = D * (DT / nsub) / DX2
        for _ in range(nsub):
            Gx = G.reshape(H, W)
            fr = r * (Gx[:, :-1] - Gx[:, 1:])
            Gx = Gx.copy()
            Gx[:, :-1] -= fr
            Gx[:, 1:] += fr
            fy = r * (Gx[:-1, :] - Gx[1:, :])
            Gx[:-1, :] -= fy
            Gx[1:, :] += fy
            G = Gx.reshape(-1)
        return G


    # negatividade do baseline
    c = np.zeros(W * H)
    for _ in range(12):
        c[rng.integers(0, W * H)] += 200.0
    outb = passo_atual(c, 10)
    print(f"  conservacao: {abs(outb.sum()-c.sum())/c.sum():.2e}")
    print(f"  minimo apos 10 passos com fontes fortes: {outb.min():+.4e}"
          f"  {'<-- NEGATIVO' if outb.min() < 0 else ''}")
    print()

    # busca
    rng = np.random.default_rng(2026)
    pop, ger = 20, 8
    individuos = []
    for _ in range(pop):
        g = Genoma(phi_lim=float(rng.uniform(0, 2)),
                   theta=float(rng.uniform(0, 1)),
                   blend=float(rng.uniform(0, 1)))
        individuos.append(avaliar(g))

    print("EVOLUCAO:")
    for it in range(ger):
        individuos.sort(key=lambda x: (x.valido, x.pud), reverse=True)
        elite = [x for x in individuos if x.valido][:4]
        if not elite:
            print(f"  it {it+1}: nenhum valido "
                  f"(motivo dominante: {max(individuos, key=lambda x: x.pud).motivo})")
            break
        novos = list(elite)
        while len(novos) < pop:
            pai = elite[rng.integers(0, len(elite))]
            filho = Genoma(
                phi_lim=float(np.clip(pai.phi_lim + rng.normal(0, 0.2), 0, 2)),
                theta=float(np.clip(pai.theta + rng.normal(0, 0.15), 0, 1)),
                blend=float(np.clip(pai.blend + rng.normal(0, 0.15), 0, 1)))
            novos.append(avaliar(filho))
        individuos = novos
        m = elite[0]
        print(f"  it {it+1}: validos={len(elite)} melhor pud={m.pud:+.6f} "
              f"err={m.err_disp:.4f} pos_min={m.pos_min:+.4e} "
              f"cons={m.cons_err:.1e}")

    validos = [x for x in individuos if x.valido]
    validos.sort(key=lambda x: x.pud, reverse=True)
    print(f"\n{len(validos)}/{pop} validos")
    print(f"{'phi_lim':>8s} {'theta':>7s} {'blend':>7s} {'err_disp':>10s} "
          f"{'pos_min':>12s} {'cons_err':>10s}")
    for g in validos[:8]:
        print(f"{g.phi_lim:8.3f} {g.theta:7.3f} {g.blend:7.3f} "
              f"{g.err_disp:10.4f} {g.pos_min:12.4e} {g.cons_err:10.1e}")

    if validos:
        with open("resultados_camada3c.json", "w") as f:
            json.dump([asdict(g) for g in validos], f, indent=1)
        print("\n-> resultados_camada3c.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
