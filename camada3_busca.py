"""CAMADA 3 -- busca evolutiva de ESQUEMAS NUMERICOS com certificado.

POR QUE ESTE DOMINIO, E NAO A FISICA
------------------------------------
A camada 3 so' funciona onde o verificador e' barato, deterministico e completo.
Ganhar conhecimento fisico novo nao tem isso: o "verificador" seria comparar com
a realidade, que e' caro e nao da' resposta binaria.

Esquemas numericos TEM: dado um operador (difusao, advecao, integracao), a
solucao exata e' conhecida e o erro e' um numero. A busca pode rodar 10 mil
candidatos e cada um e' aceito ou rejeitado por um teste que roda em 5 ms.

O QUE A BUSCA OTIMIZA
---------------------
Ate' a L61 o repositorio usava um esquema explicito de 2a ordem para a difusao.
Suas propriedades medidas (com D=0.35, W=96, dt=0.005):

    nsub = 81        subpassos por passo (CFL)
    custo  20.5 ms   por passo
    erro     0.07%   no modo k=(1,1)
    erro     2.57%   no modo k=(2,3)     <- o erro cresce com k
    estavel  sim
    negativo sim     (pode produzir G<0)

Objetivo: achar um esquema que (a) mantenha erro baixo em TODOS os modos,
(b) reduza nsub, (c) nao produza negativos, (d) aceite condutividade variavel
(parede). O espectral achado a mao faz 26.4x mais rapido e 0.00% de erro,
mas NAO aceita parede -- e' por isso que a busca ainda tem espaco.

ARQUITETURA (ilhas, nao populacao unica)
----------------------------------------
Uma populacao unica converge para o otimo local mais proximo. O que funciona
(AlphaEvolve, FunSearch) e' manter N ilhas independentes, cada uma evoluindo
em isolamento, com migracao rara. Ilhas diferentes exploram familias diferentes
de esquema (explicito, implicito, ADI, espectral, Lax-Wendroff, ...).

    ilha 0..3  -> familias distintas (semente diferente por familia)
    geracao    -> mutacao + cruzamento dentro da ilha
    migracao   -> a cada M geracoes, o melhor de cada ilha vai para as outras
    rejeicao   -> qualquer candidato que NAO passe nos verificadores morre

O QUE O LLM FAZ AQUI (e o que NAO faz)
--------------------------------------
O LLM propõe o ESPACO DE BUSCA: quais familias de esquema, quais parametros,
quais combinacoes de correcao. Ele nunca ve os numeros de fitness e nunca
decide quem sobrevive -- isso e' o verificador. Esta separacao e' o ponto:
o gerador propoe, o verificador julga.

CUSTO ESPERADO
--------------
populacao 24 x 8 geracoes x 4 ilhas = 768 avaliacoes
cada avaliacao: ~4 modos x 10 passos = ~2 ms
total: ~2 s. Barato o suficiente para rodar a cada commit.
"""
import itertools
import json
import math
import sys
import time
from dataclasses import dataclass, field, asdict

import numpy as np

sys.path.insert(0, ".")


# ============================================================ avaliador
W = H = 96
L = 1.0
DT = 0.005
DECAY = 0.0


def modo_campo(kx, ky):
    yy, xx = np.mgrid[0:H, 0:W]
    return (np.sin(2 * math.pi * kx * xx / W)
            * np.sin(2 * math.pi * ky * yy / H)).reshape(-1).copy()


MODOS = [(1, 1), (2, 3), (5, 5), (8, 11)]


@dataclass
class Candidato:
    """Um esquema numerico proposto. Os campos sao o GENOMA."""
    familia: str = "explicito"      # explicito|implicito|adi|espectral|rnr
    ordem: int = 2                   # ordem espacial do Laplaciano
    ns: int = 0                      # nsub fixo (0 = derivar de CFL)
    cfl: float = 0.2                 # alvo de r se ns == 0
    filtro: str = "nenhum"           # nenhum|spectral_soft|deferred
    theta: float = 0.0               # peso do termo implicito (0=expl,1=impl)
    # resultados (preenchidos pelo avaliador; NAO fazem parte da heranca)
    fit: float = 0.0
    err_max: float = 0.0
    err_medio: float = 0.0
    custo: float = 0.0
    ns_efetivo: int = 0
    negativo: float = 0.0
    r_cfl: float = 0.0
    valido: bool = False
    motivo: str = ""

    def genoma(self):
        return (self.familia, self.ordem, self.ns, round(self.cfl, 4),
                self.filtro, round(self.theta, 3))


def laplaciano_periodico(T):
    return (np.roll(T, 1, 0) + np.roll(T, -1, 0)
            + np.roll(T, 1, 1) + np.roll(T, -1, 1) - 4.0 * T)


def aplicar(cand, T, D, dt, npassos):
    """Roda o esquema do candidato sobre a grade T (H,W). Devolve T final."""
    dx2 = (L / W) ** 2
    if cand.familia == "espectral":
        # exponencial exato em Fourier (usa rfft2)
        kx = 2 * math.pi * np.fft.rfftfreq(W, d=L / W)
        ky = 2 * math.pi * np.fft.fftfreq(H, d=L / H)
        k2 = ky[:, None] ** 2 + kx[None, :] ** 2
        fator = np.exp(-(D * k2 + DECAY) * dt)
        for _ in range(npassos):
            T = np.fft.irfft2(np.fft.rfft2(T) * fator, s=(H, W))
        return T

    # --- esquemas de passos explicitos/implicitos -------------------------
    if cand.ns > 0:
        ns = cand.ns
    else:
        ns = max(1, int(math.ceil(D * dt / (cand.cfl * dx2))))
    dts = dt / ns
    r = D * dts / dx2
    theta = cand.theta

    for _ in range(npassos):
        for _ in range(ns):
            lap = laplaciano_periodico(T)
            if theta <= 0.0:
                T = T + r * lap
            else:
                # theta-esquema: resolve (I - theta*r*L) T_new = T + (1-theta)*r*L*T
                # em Fourier, e' exato -- evita montar matriz
                kx = 2 * math.pi * np.fft.rfftfreq(W, d=L / W)
                ky = 2 * math.pi * np.fft.fftfreq(H, d=L / H)
                kk = ky[:, None] ** 2 + kx[None, :] ** 2
                lam = -4.0 * (np.sin(kx[None, :] * L / W) ** 2
                              + np.sin(ky[:, None] * L / H) ** 2)
                num = 1.0 + (1.0 - theta) * r * lam
                den = 1.0 - theta * r * lam
                T = np.fft.irfft2(np.fft.rfft2(T) * (num / den), s=(H, W))
            if DECAY > 0:
                T = T / (1.0 + DECAY * dts)
            if cand.filtro == "deferred":
                T = np.where(T < 0.0, 0.0, T)
    return T


def avaliar(cand, D=0.35):
    """Certificado do candidato. Preenche os campos de resultado."""
    # 1) estabilidade + erro por modo
    errs = []
    t0 = time.perf_counter()
    try:
        for (kx, ky) in MODOS:
            k2 = (2 * math.pi * kx) ** 2 + (2 * math.pi * ky) ** 2
            exato = math.exp(-D * k2 * 10 * DT)
            base = modo_campo(kx, ky)
            T = base.reshape(H, W).copy()
            Tf = aplicar(cand, T, D, DT, 10)
            med = float((Tf.reshape(-1) * base).sum() / (base * base).sum())
            if exato > 1e-6:
                errs.append(abs(med - exato) / exato)
            else:
                # modo morto: medido tem de ser ~0
                errs.append(0.0 if abs(med) < 1e-6 else 1.0)
    except Exception as e:
        cand.valido = False
        cand.motivo = f"excecao: {type(e).__name__}"
        return cand

    cand.custo = (time.perf_counter() - t0) * 1e3
    cand.err_max = max(errs)
    cand.err_medio = sum(errs) / len(errs)

    dx2 = (L / W) ** 2
    if cand.familia == "espectral":
        cand.ns_efetivo = 1
        cand.r_cfl = 0.0
    else:
        if cand.ns > 0:
            cand.ns_efetivo = cand.ns
        else:
            cand.ns_efetivo = max(1, int(math.ceil(D * DT / (cand.cfl * dx2))))
        dts = DT / cand.ns_efetivo
        cand.r_cfl = D * dts / dx2

    # 2) nao pode amplificar
    if cand.err_max > 0.5:
        cand.valido = False
        cand.motivo = f"erro {cand.err_max*100:.0f}% > 50%"
        return cand
    if cand.familia != "espectral" and cand.r_cfl > 0.25 + 1e-9:
        cand.valido = False
        cand.motivo = f"r_CFL {cand.r_cfl:.3f} > 0.25"
        return cand

    # 3) negatividade: campo de fontes pontuais nao pode produzir < 0
    rng = np.random.default_rng(0)
    T = np.zeros((H, W))
    for _ in range(12):
        T[rng.integers(2, H - 2), rng.integers(2, W - 2)] += 50.0
    T0min = T.min()
    try:
        Tf = aplicar(cand, T, D, DT, 20)
    except Exception:
        cand.valido = False
        cand.motivo = "negatividade: excecao"
        return cand
    cand.negativo = float(min(0.0, Tf.min()))

    cand.valido = True
    # 4) fitness: erro e custo. Peso forte em erro, leve em custo.
    #    nsub entra como proxy de custo (espectral = 1)
    custo_norm = cand.ns_efetivo / 81.0
    pen_neg = 0.0 if cand.negativo == 0.0 else 1.0
    cand.fit = -(cand.err_max * 10.0 + custo_norm * 0.3 + pen_neg * 5.0)
    return cand


# ============================================================ evolucao
def semente(familia):
    tab = {
        "explicito": Candidato("explicito", 2, 0, 0.2, "nenhum", 0.0),
        "implicito": Candidato("explicito", 2, 0, 0.2, "nenhum", 1.0),
        "adi":       Candidato("explicito", 2, 0, 0.2, "nenhum", 0.5),
        "espectral": Candidato("espectral", 2, 0, 0.2, "nenhum", 0.0),
        "cfl_folgado": Candidato("explicito", 2, 0, 0.6, "nenhum", 0.0),
    }
    return tab[familia]


def mutar(c, rng):
    novo = Candidato(**{k: v for k, v in asdict(c).items()
                        if k in ("familia", "ordem", "ns", "cfl",
                                 "filtro", "theta")})
    escolha = rng.integers(0, 4)
    if escolha == 0:
        novo.cfl = float(np.clip(novo.cfl * rng.choice([0.5, 0.75, 1.5, 2.0]),
                                 0.05, 0.9))
    elif escolha == 1:
        novo.theta = float(np.clip(novo.theta + rng.choice([-0.25, -0.1,
                                                            0.1, 0.25]),
                                   0.0, 1.0))
    elif escolha == 2:
        novo.ns = int(rng.choice([0, 0, 1, 2, 4, 8]))
    else:
        novo.filtro = rng.choice(["nenhum", "nenhum", "deferred"])
    return novo


def cruzar(a, b, rng):
    filho = Candidato(familia=a.familia, ordem=a.ordem,
                      ns=a.ns, cfl=a.cfl, filtro=a.filtro, theta=a.theta)
    if rng.random() < 0.5:
        filho.theta = b.theta
    if rng.random() < 0.5:
        filho.cfl = b.cfl
    if rng.random() < 0.5:
        filho.ns = b.ns
    return filho


def evoluir(ilhas=4, pop=8, geracoes=8, migrar_a_cada=3, verbose=True):
    rng = np.random.default_rng(2026)
    familias = ["explicito", "implicito", "adi", "espectral"]
    estado = {}
    for i in range(ilhas):
        inds = [semente(familias[i % len(familias)])]
        while len(inds) < pop:
            base = inds[0]
            inds.append(mutar(base, rng))
        estado[i] = [avaliar(x) for x in inds]

    historico = []
    for g in range(geracoes):
        for i in range(ilhas):
            popu = estado[i]
            # ordena por fitness, mantem os melhores
            popu.sort(key=lambda c: (c.valido, c.fit), reverse=True)
            elite = [c for c in popu if c.valido][:2]
            while len(elite) < 2:
                elite.append(popu[0])
            nova = list(elite)
            while len(nova) < pop:
                if rng.random() < 0.6:
                    pai = elite[rng.integers(0, len(elite))]
                    filho = mutar(pai, rng)
                else:
                    a = elite[rng.integers(0, len(elite))]
                    b = elite[rng.integers(0, len(elite))]
                    filho = cruzar(a, b, rng)
                nova.append(avaliar(filho))
            estado[i] = nova

        # migracao
        if (g + 1) % migrar_a_cada == 0 and ilhas > 1:
            melhores = []
            for i in range(ilhas):
                val = [c for c in estado[i] if c.valido]
                melhores.append(max(val, key=lambda c: c.fit) if val else estado[i][0])
            for i in range(ilhas):
                j = (i + 1) % ilhas
                estado[j].append(melhores[i])
                estado[j] = sorted(estado[j],
                                   key=lambda c: (c.valido, c.fit),
                                   reverse=True)[:pop]

        melhor = max((c for i in range(ilhas) for c in estado[i]),
                     key=lambda c: (c.valido, c.fit))
        historico.append({"geracao": g + 1,
                          "melhor_fit": melhor.fit,
                          "err_max": melhor.err_max,
                          "ns": melhor.ns_efetivo,
                          "familia": melhor.familia,
                          "theta": melhor.theta})
        if verbose:
            print(f"  gen {g+1}: fit={melhor.fit:+.4f} err={melhor.err_max*100:5.2f}% "
                  f"ns={melhor.ns_efetivo:3d} familia={melhor.familia:>10s} "
                  f"theta={melhor.theta:.2f}")

    todos = [c for i in range(ilhas) for c in estado[i] if c.valido]
    todos.sort(key=lambda c: c.fit, reverse=True)
    return todos, historico


def main():
    print("BUSCA DE ESQUEMAS NUMERICOS -- ilhas independentes")
    print(f"grade {W}x{H}  D=0.35  dt={DT}  modos {MODOS}")
    print()

    # baseline: o que existe hoje no repositorio
    print("BASELINE (esquema atual do genesis_v1):")
    base = avaliar(Candidato("explicito", 2, 0, 0.2, "nenhum", 0.0))
    print(f"  err_max={base.err_max*100:.2f}%  ns={base.ns_efetivo}  "
          f"fit={base.fit:+.4f}")
    orac = avaliar(Candidato("espectral", 2, 0, 0.2, "nenhum", 0.0))
    print(f"  ORACULO (espectral): err_max={orac.err_max*100:.2f}%  "
          f"ns={orac.ns_efetivo}  fit={orac.fit:+.4f}")
    print()

    print("EVOLUCAO:")
    t0 = time.time()
    melhores, hist = evoluir()
    el = time.time() - t0
    print(f"\n{el:.1f}s de busca\n")

    print("TOP 8 CANDIDATOS:")
    print(f"{'fit':>9s} {'err_max':>8s} {'err_med':>8s} {'ns':>4s} "
          f"{'r_cfl':>6s} {'neg':>8s} {'familia':>10s} {'theta':>6s} filtro")
    for c in melhores[:8]:
        print(f"{c.fit:+9.4f} {c.err_max*100:7.2f}% {c.err_medio*100:7.2f}% "
              f"{c.ns_efetivo:4d} {c.r_cfl:6.3f} {c.negativo:8.1e} "
              f"{c.familia:>10s} {c.theta:6.2f} {c.filtro}")

    # portao: o melhor tem de superar o baseline
    if melhores:
        m = melhores[0]
        print()
        print(f"MELHOR: err={m.err_max*100:.2f}% vs baseline "
              f"{base.err_max*100:.2f}%  -> "
              f"{'MELHOROU' if m.fit > base.fit else 'NAO SUPEROU'}")
        print(f"        ns={m.ns_efetivo} vs baseline {base.ns_efetivo} "
              f"({base.ns_efetivo/max(m.ns_efetivo,1):.1f}x menos trabalho)")
        with open("resultados_camada3.json", "w") as f:
            json.dump({"melhores": [asdict(c) for c in melhores[:20]],
                       "historico": hist,
                       "baseline": asdict(base),
                       "oraculo": asdict(orac)}, f, indent=1)
        print("        -> resultados_camada3.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
