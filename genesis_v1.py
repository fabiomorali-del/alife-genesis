#!/usr/bin/env python3
"""
genesis_v1.py - PROJETO GENESE / FASE 1
=======================================
Universo 2D toroidal continuo: fisica de materia ativa nao-reciproca,
quimica de ligacoes covalentes (valencia limite + barreira de ativacao),
campo de sinalizacao tipo reacao-difusao e telemetria matematica de emergencia.

Nao existe nenhuma regra de "vida" programada. Nenhuma linha do tipo
`if celula.fome: procurar_comida()`. Toda estrutura que aparecer
(micela, polimero, agregado, onda de sinal) emerge de:
  - forcas de medio alcance nao-reciprocas  (A_ij != A_ji)  -> materia ativa
  - repulsao de caroco duro (Pauli)
  - ligacoes harmonicas com valencia maxima e barreira de ativacao -> quimica
  - termostato de Langevin, dissipacao e radiacao de nutriente -> termodinamica
  - emissao/leitura de gradiente de campo pelos sensores -> sinalizacao

Uso
---
    python3 genesis_v1.py                                   # visual (pygame)
    python3 genesis_v1.py --headless --steps 5000 --seed 7 --out relatorios/r.json
    python3 genesis_v1.py --load genomas/g.json --headless --steps 3000 --out r.json
    python3 genesis_v1.py --headless --steps 400 --every 50      # smoke test

Teclas (modo visual)
--------------------
    [ESPACO] pausa         [M] muta as leis e faz novo big bang
    [R] novo big bang      [T]/[G] +/- temperatura do banho
    [S] salva genoma+relatorio JSON   [H] 1000 passos headless (turbo)
    [ESC] sair
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time
import zlib

import numpy as np
from numba import njit

# ----------------------------------------------------------------------------
# 0. GENOMA COSMOLOGICO
# ----------------------------------------------------------------------------

K = 6
DT = 0.005
SENSOR_SP = 5
CATALYST_SP = 2

SPECIES_NAMES = ["Solvente", "Lipidio", "Catalisador", "MonA", "MonB", "Sensor"]
SPECIES_COLORS = [
    ( 90, 150, 255),   # solvente
    (255, 200,  60),   # lipidio
    (255,  90, 200),   # catalisador
    ( 80, 240, 140),   # MonA
    (255, 130,  60),   # MonB
    (235, 235, 255),   # sensor
]


def _default_A() -> np.ndarray:
    """A[i, j] = forca que i sente por causa de j (negativo = repulsao).
    A NAO simetrica: a materia troca momento com um banho, nao com o par."""
    A = np.zeros((K, K))
    A[0, 0] = -0.10
    A[0, 1] = -0.28   # hidrofobia: solvente foge do lipidio
    A[0, 2] =  0.04
    A[0, 3] =  0.06
    A[0, 4] =  0.04
    A[0, 5] =  0.02
    A[1, 1] =  0.38   # cauda-cauda (bicamada)
    A[1, 0] =  0.04   # assimetrico
    A[1, 2] =  0.02
    A[1, 5] =  0.10
    A[2, 3] =  0.30   # catalisador aproxima monomeros
    A[2, 1] =  0.06
    A[3, 3] =  0.10
    A[3, 4] =  0.42   # complementaridade A-B
    A[3, 0] =  0.08
    A[3, 2] =  0.10
    A[4, 4] =  0.08
    A[4, 3] =  0.24   # assimetrico: B persegue A
    A[4, 0] =  0.06
    A[5, 5] =  0.16
    A[5, 0] =  0.18
    A[5, 1] =  0.08
    return A


class CosmologyConfig:
    """Theta: vetor de leis fisicas e quimicas do universo."""

    def __init__(self, **over) -> None:
        # populacao / espaco
        self.N = 1500
        self.L = 1.0
        self.pop = np.array([870, 300, 60, 90, 90, 90], dtype=np.int64)
        # forcas
        self.A = _default_A()
        self.rcut = 0.085
        self.rcore = 0.022
        self.kcore = 2.5
        # termodinamica
        self.T_bath = 0.050
        self.gamma = 0.60
        self.metab_rate = 0.30      # dissipacao da energia interna
        self.rad_base = 0.10        # energia livre injetada no campo por passo de tempo
        self.rad_pattern = 0.85     # contraste fonte hidrotermal / vacuo
        self.energy_yield = 4.0     # energia interna por unidade de nutriente
        self.cons_rate = 0.35       # consumo maximo por passo de tempo
        # AFINIDADE DE CONSUMO POR ESPECIE (mult. da cons_rate; 1.0 = todas).
        # POR QUE ISSO E' FISICA E NAO REGRA: e' a mesma afinidade quimica do
        # `Eact`/`Ebond` aplicada ao canal de nutriente. Um lipidio nao processa
        # nutriente do mesmo modo que um catalisador -- isso e' quimica, nao
        # comportamento. Nada aqui diz para onde ir ou o que fazer.
        # O 0.0 do lipidio e' o ingrediente central: a cadeia nao consome, entao
        # o interior de um anel lipidico drena o nutriente SEM reabastecer,
        # enquanto fora o solvente mantem o campo. Ver L28 (predicao) e L29.
        self.cons_mult = np.zeros(K) + 1.0
        # quimica
        self.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
        self.l0 = np.full((K, K), 0.030)
        self.kbond = np.full((K, K), 45.0)
        self.Eact = np.full((K, K), 0.020)
        self.Ebond = np.full((K, K), 0.40)
        self.rbind = 0.038
        self.rbreak = 0.058
        self.form_prob = 0.30
        self.bond_energy_cost = 0.08
        # sinalizacao
        self.W = 64
        self.H = 64
        self.C = 2                  # 0 = sinal, 1 = nutriente
        self.D = 0.020
        self.decay = 0.45
        self.emit_rate = 2.5
        self.phi_kappa = 2.2
        self.f_active = 1.6
        # quimiotaxia: sensores e lipidios sentem o gradiente do sinal.
        # chi=0 desliga (comportamento anterior). Termo (i) de IAS: e' fisica
        # local (forca proporcional a um gradiente, como eletroforese), nao
        # regra de decisao. Ver docs/FASE2-DECISOES.md.
        self.chi = 0.0
        self.chi_species = np.array([False, True, False, False, False, True])
        # ADAPTACAO DO RECEPTOR (desensitizacao). chi_adapt = 0 desliga.
        # Com adaptacao ligada a forca troca de sinal onde o campo e' alto:
        #   F = chi*grad * (2*w - 1),  w = 0.5*(1 - tanh(beta*(G - g_ref)))
        # Em campo baixo (G << g_ref) w->1, sign->+1: sobe o gradiente.
        # Em campo alto (G >> g_ref) w->0, sign->-1: desce o gradiente.
        # E' a equacao de Keller-Segel com saturacao de receptor -- fisica,
        # nao regra. Previsao (L48): acumulo em ANEL em vez de caroco.
        self.chi_adapt = 0.0
        self.g_ref = 1.5
        self.adapt_beta = 6.0
        # POLIMERIZACAO ASSISTIDA PELO CAMPO (catalise). k_aff = 0 desliga.
        # A barreira de ativacao da ligacao e' rebaixada onde o campo local
        # esta' perto de g_aff:
        #   p_form = form_prob * (1 + k_aff * exp(-((G-g_aff)/w)^2))
        # E' catalise por campo -- a mesma fisica de uma superficie que
        # catalisa uma reacao so' em certos sitios. Resolve o impasse da L51:
        # o lipidio LIVRE nada ate' o anel (chi) e LA' polimeriza, porque e'
        # onde a barreira e' baixa. Nao precisa ser livre e preso ao mesmo
        # tempo -- ele e' livre enquanto esta' indo e preso quando chega.
        self.k_aff = 0.0
        self.g_aff = 1.5
        self.aff_width = 0.4
        # EMISSAO PELA LIGACAO (L55). emit_bonds > 0 liga: cada ligacao de
        # lipidio deposita sinal no ponto medio do par. O numero de fontes
        # passa a ser PRODUZIDO pela quimica, nao injetado por mim -- fecha o
        # buraco de que "a metrica cresce com o que eu injeto".
        # 0 = desligado (comportamento antigo, emissores explicitos).
        self.emit_bonds = 0.0
        # janela do ICA (heuristica de causalidade ascendente, LICOES L17)
        self.ica_window = 64
        # RIGIDEZ DE CURVATURA (bending stiffness) -- energia de angulo triplo.
        # k_bend = 0 desliga (fisica isotropica, default).
        # Diferente do filtro de cone da v2: a ligacao EXISTE, mas dobrar custa
        # energia. Ver LICOES L22 (filtro mata quimica) e L26 (anel amassado).
        self.k_bend = 0.0
        self.bond_angle = math.pi
        self.bend_cap = math.radians(90.0)
        # VOLUME EXCLUIDO DO SEGMENTO: barreira de permeabilidade (L27).
        # k_wall = 0 desliga (ligacao e' so' atrator, atrai mas nao barra).
        # r_wall < distancia tipica entre particulas para nao travar o fluido.
        self.k_wall = 0.0
        self.r_wall = 0.020
        # PERMEABILIDADE DA MEMBRANA (barreira no CAMPO, nao na particula).
        # k_bar = 0 -> a ligacao e' transparente ao nutriente (default).
        # k_bar = 1 -> o segmento bloqueia a difusao quase por completo.
        # E' a peca que a L28 provou faltar: sem ela o campo reabastece o
        # interior em ~D*dt e nenhum anel pode separar dentro de fora.
        self.k_bar = 0.0
        # Bloqueia o campo (e computa a parede) sem barreira de difusao.
        # Existe como CONTROLE: sem ele, k_bar=0 nao gera wall[] e nao ha'
        # baseline para o salto de concentracao na parede.
        self.wall_probe = False
        # PERSISTENCIA DE CADEIA (polimero semi-flexivel).
        # Diferente de k_bend: k_bend pune o angulo local, nao cria DIRECAO.
        # k_pers alinha cada ligacao com a direcao dos vizinhos de cadeia,
        # dando comprimento de persistencia > l0. Caminho reto fecha laco
        # grande; caminho aleatorio so' fecha curto (L37).
        self.k_pers = 0.0
        self.l_pers = 2.0
        self.seed = 1

        for k, v in over.items():
            if not hasattr(self, k):
                raise KeyError(f"lei desconhecida: {k}")
            setattr(self, k, v)
        self._arrays()

    def _arrays(self) -> None:
        self.pop = np.asarray(self.pop, dtype=np.int64)
        self.V = np.asarray(self.V, dtype=np.int64)
        for name in ("A", "l0", "kbond", "Eact", "Ebond"):
            a = np.asarray(getattr(self, name), dtype=np.float64)
            if a.shape != (K, K):
                raise ValueError(f"{name} deve ser {K}x{K}")
            setattr(self, name, a)
        if int(self.pop.sum()) != int(self.N):
            raise ValueError(f"pop soma {int(self.pop.sum())} != N {self.N}")
        cm = np.asarray(self.cons_mult, dtype=np.float64)
        if cm.size == 1:
            cm = np.full(K, float(cm.reshape(-1)[0]))
        if cm.shape != (K,):
            raise ValueError(f"cons_mult deve ser {K} (ou escalar)")
        self.cons_mult = cm

    # -- serializacao ---------------------------------------------------------
    _SCALARS = ("N", "L", "rcut", "rcore", "kcore", "T_bath", "gamma",
                "metab_rate", "rad_base", "rad_pattern", "energy_yield",
                "cons_rate", "rbind", "rbreak", "form_prob", "bond_energy_cost",
                "W", "H", "C", "D", "decay", "emit_rate", "phi_kappa",
                "f_active", "chi", "ica_window", "k_bend", "bond_angle",
                "bend_cap", "k_wall", "r_wall", "k_bar", "wall_probe",
                "chi_adapt", "g_ref", "adapt_beta",
                "k_aff", "g_aff", "aff_width", "emit_bonds",
                "k_pers", "l_pers", "seed")

    def to_dict(self) -> dict:
        d = {n: getattr(self, n) for n in self._SCALARS}
        for n in ("pop", "V", "A", "l0", "kbond", "Eact", "Ebond", "cons_mult"):
            d[n] = np.asarray(getattr(self, n)).tolist()
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "CosmologyConfig":
        return cls(**d)

    def save(self, path: str) -> None:
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(self.to_dict(), fh, indent=2)

    @classmethod
    def load(cls, path: str) -> "CosmologyConfig":
        with open(path, "r", encoding="utf-8") as fh:
            return cls.from_dict(json.load(fh))

    # -- mutacao das leis -----------------------------------------------------
    def mutate_laws(self, rng: np.random.Generator, metrics: dict | None = None,
                    scale: float = 1.0) -> list[str]:
        """Perturba Theta. Com `metrics`, a mutacao e' dirigida pelo diagnostico
        da telemetria em vez de ser ruido cego. Devolve o log da intervencao."""
        log: list[str] = []
        diag = (metrics or {}).get("diagnosis", "")

        def jitter(name: str, rel: float, lo: float, hi: float) -> None:
            old = float(getattr(self, name))
            new = float(np.clip(old * (1.0 + rng.normal(0.0, rel * scale)), lo, hi))
            setattr(self, name, new)
            log.append(f"{name}: {old:.4g} -> {new:.4g}")

        if "MORTO" in diag:
            self.T_bath = float(np.clip(self.T_bath * 1.25, 0.005, 0.5))
            self.A = self.A * 0.85
            log.append(f"[cristal] T_bath -> {self.T_bath:.4g}; A *= 0.85")
        elif "CAOTICO" in diag:
            self.A = self.A * 1.15
            self.decay = float(np.clip(self.decay * 0.85, 0.01, 5.0))
            log.append(f"[gas] A *= 1.15; decay -> {self.decay:.4g}")
        elif metrics is not None:
            if metrics.get("bonds", 0) < 10:
                self.Eact = self.Eact * 0.80
                self.rbind = float(np.clip(self.rbind * 1.08, 0.02, 0.08))
                log.append(f"[sem ligacoes] Eact *= 0.8; rbind -> {self.rbind:.4g}")
            if metrics.get("largest_component", 0) < 5:
                self.kbond = self.kbond * 1.10
                log.append("[sem macromolecula] kbond *= 1.1")
            if metrics.get("mutual_info_bits", 0.0) < 0.005:
                self.emit_rate = float(np.clip(self.emit_rate * 1.25, 0.1, 30.0))
                self.phi_kappa = float(np.clip(self.phi_kappa * 1.2, 0.05, 20.0))
                log.append(f"[sem sinal] emit_rate -> {self.emit_rate:.4g}")

        self.A = np.clip(self.A + rng.normal(0.0, 0.035 * scale, (K, K)), -1.0, 1.0)
        np.fill_diagonal(self.A, np.clip(np.diag(self.A), -1.0, 1.0))
        log.append("A: perturbada (A_ij != A_ji preservado)")

        self.Eact = np.clip(self.Eact * (1 + rng.normal(0, 0.25 * scale, (K, K))), 1e-4, 0.5)
        self.Ebond = np.clip(self.Ebond * (1 + rng.normal(0, 0.20 * scale, (K, K))), 0.02, 5.0)
        self.kbond = np.clip(self.kbond * (1 + rng.normal(0, 0.15 * scale, (K, K))), 1.0, 400.0)
        log.append("Eact, Ebond, kbond: perturbadas")

        jitter("rcut", 0.08, 0.05, 0.16)
        jitter("T_bath", 0.10, 0.005, 0.5)
        jitter("gamma", 0.12, 0.05, 4.0)
        jitter("D", 0.15, 0.002, 0.2)
        jitter("decay", 0.15, 0.01, 5.0)
        jitter("f_active", 0.15, 0.0, 20.0)
        jitter("emit_rate", 0.15, 0.1, 30.0)
        jitter("form_prob", 0.15, 0.01, 1.0)
        jitter("rad_base", 0.12, 0.005, 3.0)
        self.seed = int(rng.integers(1, 2 ** 31 - 1))
        log.append(f"seed -> {self.seed}")
        return log


# ----------------------------------------------------------------------------
# 1. KERNELS (@njit)
# ----------------------------------------------------------------------------

@njit(cache=True, fastmath=True)
def _big_bang(x, v, sp, phi, e, pop, L, T, seed):
    np.random.seed(seed)
    idx = 0
    for k in range(pop.shape[0]):
        for _ in range(pop[k]):
            x[idx, 0] = np.random.random() * L
            x[idx, 1] = np.random.random() * L
            s = math.sqrt(T)
            v[idx, 0] = np.random.normal(0.0, s)
            v[idx, 1] = np.random.normal(0.0, s)
            sp[idx] = k
            phi[idx] = np.random.random() * 2.0 * math.pi - math.pi
            e[idx] = 0.3
            idx += 1


@njit(cache=True, fastmath=True)
def _forces(x, v, sp, A, rcut, rcore, kcore, pi, pj, ux, uy, dr, F):
    """Forcas nao-reciprocas de medio alcance + caroco duro.
    Devolve a potencia ABSOLUTA injetada pela parte antisimetrica: a soma
    assinada se cancela em media (pares atraem/repulsam), entao o fluxo de
    energia fora do equilibrio so aparece medindo o modulo."""
    F[:, 0] = 0.0
    F[:, 1] = 0.0
    power = 0.0
    for k in range(pi.shape[0]):
        i = pi[k]
        j = pj[k]
        r = dr[k]
        dx = ux[k]
        dy = uy[k]
        if r < rcut:
            t = 1.0 - r / rcut
            aij = A[sp[i], sp[j]]
            aji = A[sp[j], sp[i]]
            F[i, 0] += aij * t * dx
            F[i, 1] += aij * t * dy
            F[j, 0] -= aji * t * dx
            F[j, 1] -= aji * t * dy
            fas = 0.5 * (aij - aji) * t
            power += abs(fas * (dx * (v[i, 0] - v[j, 0]) + dy * (v[i, 1] - v[j, 1])))
        if r < rcore:
            f = kcore * (1.0 - r / rcore)
            F[i, 0] -= f * dx
            F[i, 1] -= f * dy
            F[j, 0] += f * dx
            F[j, 1] += f * dy
    return power


@njit(cache=True, fastmath=True)
def _catalyst_count(sp, pi, pj, dr, rcut, cat_sp, cat_n):
    cat_n[:] = 0
    for k in range(pi.shape[0]):
        if dr[k] >= rcut:
            continue
        i = pi[k]
        j = pj[k]
        if sp[i] == cat_sp:
            cat_n[j] += 1
        if sp[j] == cat_sp:
            cat_n[i] += 1


@njit(cache=True, fastmath=True)
def _bond_dynamics(x, L, sp, bi, bj, act, ages, n_bonds, l0, kbond, Ebond,
                   F, val_used, bonded, e, rbreak, T, dt):
    """Molas harmonicas + quebra por tensao mecanica ou flutuacao termica."""
    half = 0.5 * L
    for k in range(n_bonds):
        if not act[k]:
            continue
        i = bi[k]
        j = bj[k]
        dx = x[j, 0] - x[i, 0]
        dy = x[j, 1] - x[i, 1]
        if dx > half:
            dx -= L
        elif dx < -half:
            dx += L
        if dy > half:
            dy -= L
        elif dy < -half:
            dy += L
        r = math.sqrt(dx * dx + dy * dy)
        a = sp[i]
        b = sp[j]
        broke = r > rbreak
        if not broke:
            pb = math.exp(-Ebond[a, b] / max(T, 1e-6)) * dt * 4000.0
            if np.random.random() < pb:
                broke = True
        if broke:
            act[k] = False
            bonded[i, j] = False
            bonded[j, i] = False
            val_used[i] -= 1
            val_used[j] -= 1
            continue
        ages[k] += dt
        f = kbond[a, b] * (r - l0[a, b]) / max(r, 1e-12)
        F[i, 0] += f * dx
        F[i, 1] += f * dy
        F[j, 0] -= f * dx
        F[j, 1] -= f * dy


@njit(cache=True, fastmath=True)
def _wall_forces(x, L, bi, bj, act, n_bonds, F, k_wall, r_wall):
    """Volume excluido do SEGMENTO de ligacao -- a barreira de permeabilidade.

    POR QUE ISSO E' FISICA E NAO REGRA DE COMPORTAMENTO:
    uma ligacao e' um bastao (segmento entre duas particulas). Em 2D um bastao
    ocupa area e exclui outras particulas dela. E' o mesmo volume excluido que
    ja existe entre particulas (repulsao de core), aplicado ao segmento. Nao ha'
    nada aqui dizendo o que a particula deve fazer -- so' "nao ocupe este lugar".

    POR QUE E' O QUE FALTA (L27):
    ligacao no motor e' ATRATOR (mola) e nao PAREDE: nada impede uma particula
    de atravessar a cadeia. Medido: anel de 36 nos com TVD z=+1.35, ou seja,
    interior identico a uma forma vazia. Sem custo de cruzar, todo anel e'
    decorativo. r_wall cria esse custo.

    Forca: repulsao suave do ponto mais proximo do segmento, so' se a
    distancia perpendicular < r_wall. Sem custo quando longe (O(1) por par).
    """
    if k_wall == 0.0:
        return
    n = x.shape[0]
    half = 0.5 * L
    r2 = r_wall * r_wall
    # GRID ESPACIAL: sem isto o custo e' O(ligacoes * N) ~ 900k pares/passo.
    # Lista de celulas + contagem para bucketizar as particulas uma vez.
    ng = int(L / r_wall) + 2
    if ng < 3:
        ng = 3
    cell = np.floor(x[:, 0] / L * ng).astype(np.int64) % ng
    celly = np.floor(x[:, 1] / L * ng).astype(np.int64) % ng
    head = np.full(ng * ng, -1, dtype=np.int64)
    nxt = np.full(n, -1, dtype=np.int64)
    for m in range(n):
        c = celly[m] * ng + cell[m]
        nxt[m] = head[c]
        head[c] = m
    for k in range(n_bonds):
        if not act[k]:
            continue
        i = bi[k]
        j = bj[k]
        ax = x[i, 0]
        ay = x[i, 1]
        bx = x[j, 0] - ax
        by = x[j, 1] - ay
        if bx > half:
            bx -= L
        elif bx < -half:
            bx += L
        if by > half:
            by -= L
        elif by < -half:
            by += L
        bb = bx * bx + by * by
        if bb < 1e-12:
            continue
        # caixa envolvente do segmento, em celulas
        x0 = min(0.0, bx) - r_wall
        x1 = max(0.0, bx) + r_wall
        y0 = min(0.0, by) - r_wall
        y1 = max(0.0, by) + r_wall
        cx0 = int(math.floor((ax + x0) / L * ng))
        cx1 = int(math.floor((ax + x1) / L * ng))
        cy0 = int(math.floor((ay + y0) / L * ng))
        cy1 = int(math.floor((ay + y1) / L * ng))
        for cy in range(cy0, cy1 + 1):
            yc = cy % ng
            for cx in range(cx0, cx1 + 1):
                xc = cx % ng
                m = head[yc * ng + xc]
                while m >= 0:
                    if m != i and m != j:
                        px = x[m, 0] - ax
                        py = x[m, 1] - ay
                        if px > half:
                            px -= L
                        elif px < -half:
                            px += L
                        if py > half:
                            py -= L
                        elif py < -half:
                            py += L
                        t = (px * bx + py * by) / bb
                        if t < 0.0:
                            t = 0.0
                        elif t > 1.0:
                            t = 1.0
                        dx = px - t * bx
                        dy = py - t * by
                        d2 = dx * dx + dy * dy
                        if d2 < r2 and d2 > 1e-12:
                            d = math.sqrt(d2)
                            f = k_wall * (r_wall - d) / r_wall / d
                            F[m, 0] += f * dx
                            F[m, 1] += f * dy
                    m = nxt[m]


@njit(cache=True, fastmath=True)
def _persist_forces(x, L, bi, bj, act, n_bonds, F, k_pers, l_pers):
    """PERSISTENCIA DE CADEIA -- polimero semi-flexivel.

    POR QUE ISTO E' DIFERENTE DE k_bend (L37):
    - `k_bend` pune o angulo entre ligacoes SUCESSIVAS. Isso endireita
      segmentos locais mas nao cria DIRECAO: numa cadeia longa o angulo local
      pode ser 180 graus e a cadeia ainda fazer caminho aleatorio.
    - Aqui a forca alinha cada ligacao com a ORIENTACAO MEDIA da cadeia a
      distancia de `l_pers` -- e' o `persistence length` de polimero real.
      Uma direcao persiste por varios sitios, entao a cadeia vai reta ate'
      curvar devagar. Caminho reto fecha laco grande; caminho aleatorio so'
      fecha laco curto (L37, frente 1).

    Como funciona: para cada ligacao (i,j), procura as ligacoes vizinhas ate'
    distancia `l_pers` em passos de grafo e calcula a direcao media delas
    (propagada pelo grafo). Aplica torque em i e j para alinhar com essa media.

    E' conservativo em primeira ordem: as forcas em i e j sao opostas e
    transversais a ligacao.
    """
    if k_pers == 0.0:
        return
    n = x.shape[0]
    half = 0.5 * L
    # adjacencia compacta a partir das ligacoes ativas
    deg = np.zeros(n, dtype=np.int64)
    for k in range(n_bonds):
        if act[k]:
            deg[bi[k]] += 1
            deg[bj[k]] += 1
    nb0 = np.zeros(n, dtype=np.int64)
    nb1 = np.zeros(n, dtype=np.int64)
    for k in range(n_bonds):
        if not act[k]:
            continue
        i = bi[k]
        j = bj[k]
        if deg[i] == 1:
            nb0[i] = j
        elif deg[i] == 2:
            if nb0[i] == 0:
                nb0[i] = j
            else:
                nb1[i] = j
        else:
            nb0[i] = j
        if deg[j] == 1:
            nb0[j] = i
        elif deg[j] == 2:
            if nb0[j] == 0:
                nb0[j] = i
            else:
                nb1[j] = i
        else:
            nb0[j] = i
    # DIAGNOSTICO (medido): pegar so' os 2 vizinhos imediatos da a direcao
    # LOCAL, que numa cadeia e' o vetor de volta -- o torque empurrava a
    # cadeia para onde ela ja' estava dobrando (reticidao ficou em 0.006 em
    # todas as forcas). A direcao de persistencia tem de ser medida a
    # `reach` passos de grafo, atravessando a cadeia.
    reach = int(l_pers)
    if reach < 2:
        reach = 2
    # caminha `reach` passos a partir de i (sem voltar por j) e de j (sem i)
    for k in range(n_bonds):
        if not act[k]:
            continue
        i = bi[k]
        j = bj[k]
        dx = x[j, 0] - x[i, 0]
        dy = x[j, 1] - x[i, 1]
        if dx > half:
            dx -= L
        elif dx < -half:
            dx += L
        if dy > half:
            dy -= L
        elif dy < -half:
            dy += L
        r = math.sqrt(dx * dx + dy * dy)
        if r < 1e-12:
            continue
        ux = dx / r
        uy = dy / r
        # direcao futura a partir de j: seguir a cadeia `reach` passos
        cx = 0.0
        cy = 0.0
        ok = False
        cur = j
        prev = i
        for _ in range(reach):
            nxt = -1
            if nb0[cur] != prev and nb0[cur] >= 0:
                nxt = nb0[cur]
            elif nb1[cur] != prev and nb1[cur] >= 0:
                nxt = nb1[cur]
            if nxt < 0:
                break
            vx = x[nxt, 0] - x[cur, 0]
            vy = x[nxt, 1] - x[cur, 1]
            if vx > half:
                vx -= L
            elif vx < -half:
                vx += L
            if vy > half:
                vy -= L
            elif vy < -half:
                vy += L
            cx += vx
            cy += vy
            prev = cur
            cur = nxt
            ok = True
        if not ok:
            continue
        mr = math.sqrt(cx * cx + cy * cy)
        if mr < 1e-9:
            continue
        sx = cx / mr
        sy = cy / mr
        # alinha a ligacao atual com a direcao `reach` passos a frente:
        # componente transversal
        tx = sx - (sx * ux + sy * uy) * ux
        ty = sy - (sx * ux + sy * uy) * uy
        F[i, 0] += k_pers * tx
        F[i, 1] += k_pers * ty
        F[j, 0] -= k_pers * tx
        F[j, 1] -= k_pers * ty


@njit(cache=True, fastmath=True)
def _bend_forces(x, L, bi, bj, act, n_bonds, F, k_bend, bond_angle, cap_deg):
    """Rigidez de curvatura real: forca restaura o angulo entre ligacoes.

    POR QUE NAO USAR theta (a versao anterior foi refutada, L22/L26):
    `theta` era um eixo decorativo -- girá-lo nao exercia forca nenhuma sobre
    as posicoes, entao nao podia endireitar nada. E o filtro de cone, que sim
    agia, RECUSAVA ligacoes e matava a quimica (528 -> 57).

    Aqui a curvatura e' um termo de ENERGIA no angulo triplo (i-j-k), atuando
    diretamente em F. E' o `bending stiffness` de polimeros: a ligacao existe,
    mas dobrar custa. Um corpo que se enrola paga por toda a volta, entao o
    anel tende a ficar TENSO em vez de amassado (L26: eficiencia medida 0.004).

    Gradiente exato do angulo:
        a = x_i - x_j ,  b = x_k - x_j
        d(ang)/d(x_i) = (1/|a|) * (cos(ang)*a_hat - b_hat) / sin(ang)
    Forca = -k_bend * (ang - bond_angle) * d(ang)/d(x)
    (somos conservativos: isso vem de E = 0.5*k*(ang-bond_angle)^2)

    cap_deg limita o desvio maximo tratado, para nao explodir em angulos
    degenerados (sinais opostos -> sin ~ 0).
    """
    if k_bend == 0.0:
        return
    n = x.shape[0]
    half = 0.5 * L
    # guarda os dois primeiros vizinhos de cada particula
    ni = np.full(n, -1, dtype=np.int64)
    nk = np.full(n, -1, dtype=np.int64)
    for k in range(n_bonds):
        if not act[k]:
            continue
        i = bi[k]
        j = bj[k]
        if ni[i] < 0:
            ni[i] = j
        elif nk[i] < 0:
            nk[i] = j
        if ni[j] < 0:
            ni[j] = i
        elif nk[j] < 0:
            nk[j] = i
    for j in range(n):
        i = ni[j]
        k = nk[j]
        if i < 0 or k < 0:
            continue
        ax = x[i, 0] - x[j, 0]
        ay = x[i, 1] - x[j, 1]
        bx = x[k, 0] - x[j, 0]
        by = x[k, 1] - x[j, 1]
        if ax > half:
            ax -= L
        elif ax < -half:
            ax += L
        if ay > half:
            ay -= L
        elif ay < -half:
            ay += L
        if bx > half:
            bx -= L
        elif bx < -half:
            bx += L
        if by > half:
            by -= L
        elif by < -half:
            by += L
        la = math.sqrt(ax * ax + ay * ay)
        lb = math.sqrt(bx * bx + by * by)
        if la < 1e-9 or lb < 1e-9:
            continue
        uax = ax / la
        uay = ay / la
        ubx = bx / lb
        uby = by / lb
        ca = uax * ubx + uay * uby
        ca = max(-1.0, min(1.0, ca))
        ang = math.acos(ca)
        sa = math.sqrt(max(1e-12, 1.0 - ca * ca))
        dev = ang - bond_angle
        # limita o desvio (evita forcas explosivas em angulo degenerado)
        if dev > cap_deg:
            dev = cap_deg
        elif dev < -cap_deg:
            dev = -cap_deg
        # gradiente do angulo em relacao a x_i e x_k
        gix = (ca * uax - ubx) / (la * sa)
        giy = (ca * uay - uby) / (la * sa)
        gkx = (ca * ubx - uax) / (lb * sa)
        gky = (ca * uby - uay) / (lb * sa)
        fx = -k_bend * dev * gix
        fy = -k_bend * dev * giy
        gx = -k_bend * dev * gkx
        gy = -k_bend * dev * gky
        F[i, 0] += fx
        F[i, 1] += fy
        F[k, 0] += gx
        F[k, 1] += gy
        F[j, 0] -= fx + gx
        F[j, 1] -= fy + gy


@njit(cache=True, fastmath=True)
def _field_emit_only(G, W, H, C, x, sp, phi, e, L, dt, emit_rate, sensor_sp):
    """Deposita APENAS a emissao dos sensores, sem consumir nem virar fase.

    Necessaria porque `_bond_formation_aff` roda ANTES de `_field_sources` no
    passo, e precisa ler um G nao-vazio. Sem isso o campo esta' todo zero na
    hora da catalise e `exp(-((0-g_aff)/w)^2)` e' zero em ponto flutuante --
    o mecanismo fica inativo (L18).

    E' a metade de emissao de `_field_sources`, nada mais: mesma formula, mesmo
    deposito bilinear. Chamar as duas no mesmo passo dobraria a emissao, por
    isso esta separada.
    """
    dx = L / W
    dy = L / H
    inv_dx = 1.0 / dx
    inv_dy = 1.0 / dy
    for i in range(x.shape[0]):
        if sp[i] != sensor_sp:
            continue
        em = emit_rate * (0.5 + 0.5 * math.sin(phi[i])) * min(1.0, e[i]) * dt
        if em <= 0.0:
            continue
        fx = x[i, 0] * inv_dx
        fy = x[i, 1] * inv_dy
        ix = int(fx)
        iy = int(fy)
        wx = fx - ix
        wy = fy - iy
        ix0 = ix % W
        iy0 = iy % H
        ix1 = (ix + 1) % W
        iy1 = (iy + 1) % H
        G[(iy0 * W + ix0) * C] += em * (1.0 - wx) * (1.0 - wy)
        G[(iy0 * W + ix1) * C] += em * wx * (1.0 - wy)
        G[(iy1 * W + ix0) * C] += em * (1.0 - wx) * wy
        G[(iy1 * W + ix1) * C] += em * wx * wy


@njit(cache=True, fastmath=True)
def _field_emit_bonds(G, W, H, C, x, bi, bj, m, L, dt, emit_rate, sp, lipid_sp):
    """Emissao de sinal pela LIGACAO, nao pela particula injetada.

    Fecha o buraco que a L55 expos: quando o emissor e' uma especie que EU
    injeto, a metrica cresce com o que eu injeto -- mede injecao, nao fisica.

    Aqui o sitio catalitico e' o polimero: cada ligacao deposita no ponto medio
    do par. Logo o numero de fontes e' o numero de ligacoes, que e' PRODUZIDO
    pela quimica de formacao/quebra. Ninguem injeta fonte.

    Consequencia fisica: ha' retroalimentacao positiva -- mais ligacao, mais
    campo, mais quimiotaxia, mais ligacao. Se ela saturar ou explodir e' o que
    o experimento mede.

    Emite apenas se ao menos um dos dois for lipidio (a membrana e' a fonte).
    """
    dx = L / W
    dy = L / H
    inv_dx = 1.0 / dx
    inv_dy = 1.0 / dy
    for k in range(m):
        i = bi[k]
        j = bj[k]
        if sp[i] != lipid_sp and sp[j] != lipid_sp:
            continue
        em = emit_rate * dt
        if em <= 0.0:
            continue
        # ponto medio do par (a ligacao esta' entre os dois)
        fx = (x[i, 0] + x[j, 0]) * 0.5 * inv_dx
        fy = (x[i, 1] + x[j, 1]) * 0.5 * inv_dy
        ix = int(fx)
        iy = int(fy)
        wx = fx - ix
        wy = fy - iy
        ix0 = ix % W
        iy0 = iy % H
        ix1 = (ix + 1) % W
        iy1 = (iy + 1) % H
        G[(iy0 * W + ix0) * C] += em * (1.0 - wx) * (1.0 - wy)
        G[(iy0 * W + ix1) * C] += em * wx * (1.0 - wy)
        G[(iy1 * W + ix0) * C] += em * (1.0 - wx) * wy
        G[(iy1 * W + ix1) * C] += em * wx * wy


@njit(cache=True, fastmath=True)
def _bond_formation_aff(x, v, sp, e, pi, pj, ux, uy, dr, bi, bj, act, ages,
                        n_bonds, cap, bonded, val_used, V, Eact, rbind,
                        form_prob, energy_cost, cat_n, theta, chir,
                        bond_angle, cos_cone, dir_on, G, W, H, C,
                        k_aff, g_aff, aff_w):
    """Ligacao com CATALISE PELO CAMPO: a barreira cai onde G ~ g_aff.

    Identica a _bond_formation, com uma diferenca: a probabilidade de formacao
    e' multiplicada por (1 + k_aff*exp(-((G-g_aff)/aff_w)^2)) avaliada na
    posicao do PAR. O sitio onde o campo esta' na faixa certa catalisa a
    polimerizacao.

    Fisica: e' catalise heterogenea -- uma superficie (ou um campo) baixa a
    barreira de ativacao so' onde a condicao local e' satisfeita. Nao e'
    regra de comportamento: nenhuma particula "decide" ligar; a constante de
    velocidade da reacao e' que depende do ambiente.

    Resolve o impasse da L51 (material nao pode ser livre E preso): o lipidio
    e' livre enquanto viaja (chi o leva ao anel) e polimeriza quando chega,
    porque e' onde a barreira e' baixa. Livre para ir, preso ao chegar.
    """
    for k in range(pi.shape[0]):
        if n_bonds >= cap:
            break
        if dr[k] > rbind:
            continue
        i = pi[k]
        j = pj[k]
        if bonded[i, j]:
            continue
        a = sp[i]
        b = sp[j]
        if V[a] == 0 or V[b] == 0:
            continue
        if val_used[i] >= V[a] or val_used[j] >= V[b]:
            continue
        dvx = v[i, 0] - v[j, 0]
        dvy = v[i, 1] - v[j, 1]
        thresh = Eact[a, b]
        if cat_n[i] > 0 or cat_n[j] > 0:
            thresh *= 0.5
        if 0.5 * (dvx * dvx + dvy * dvy) < thresh:
            continue
        if e[i] < energy_cost or e[j] < energy_cost:
            continue
        # catalise pelo campo: G no ponto medio do par
        mx = 0.5 * (x[i, 0] + x[j, 0])
        my = 0.5 * (x[i, 1] + x[j, 1])
        ix = int(mx * W) % W
        iy = int(my * H) % H
        gloc = G[(iy * W + ix) * C]
        dz = (gloc - g_aff) / aff_w
        pf = form_prob * (1.0 + k_aff * math.exp(-dz * dz))
        if pf > 1.0:
            pf = 1.0
        if np.random.random() > pf:
            continue
        bi[n_bonds] = i
        bj[n_bonds] = j
        act[n_bonds] = True
        ages[n_bonds] = 0.0
        bonded[i, j] = True
        bonded[j, i] = True
        val_used[i] += 1
        val_used[j] += 1
        if dir_on:
            th_i = math.atan2(uy[k], ux[k])
            theta[i] = th_i
            theta[j] = th_i + math.pi
            if theta[j] > math.pi:
                theta[j] -= 2.0 * math.pi
        e[i] -= energy_cost
        e[j] -= energy_cost
        n_bonds += 1
    return n_bonds


@njit(cache=True, fastmath=True)
def _bond_formation(x, v, sp, e, pi, pj, ux, uy, dr, bi, bj, act, ages,
                    n_bonds, cap, bonded, val_used, V, Eact, rbind,
                    form_prob, energy_cost, cat_n, theta, chir, bond_angle,
                    cos_cone, dir_on):
    """Ligacao por colisao energetica. Respeita valencia, barreira de ativacao
    (reduzida por catalisador vizinho) e custo energetico interno.

    ANISOTROPIA (dir_on=True): a ligacao so' se forma se a direcao para o
    parceiro cair dentro do cone de um sitio livre.
      - valencia 0 usada  -> sitio livre aponta para theta
      - valencia >=1 usada -> theta ja' foi alinhado pela ligacao existente
        (ver _bond_torque), entao o sitio livre e' theta+pi.
    Isso NAO e' regra de comportamento: e' a anisotropia da barreira de
    ativacao, como em quimica real (orbital tem que estar alinhado).
    """
    for k in range(pi.shape[0]):
        if n_bonds >= cap:
            break
        if dr[k] > rbind:
            continue
        i = pi[k]
        j = pj[k]
        if bonded[i, j]:
            continue
        a = sp[i]
        b = sp[j]
        if V[a] == 0 or V[b] == 0:
            continue
        if val_used[i] >= V[a] or val_used[j] >= V[b]:
            continue
        dvx = v[i, 0] - v[j, 0]
        dvy = v[i, 1] - v[j, 1]
        thresh = Eact[a, b]
        if cat_n[i] > 0 or cat_n[j] > 0:
            thresh *= 0.5
        if 0.5 * (dvx * dvx + dvy * dvy) < thresh:
            continue
        if e[i] < energy_cost or e[j] < energy_cost:
            continue
        if np.random.random() > form_prob:
            continue
        bi[n_bonds] = i
        bj[n_bonds] = j
        act[n_bonds] = True
        ages[n_bonds] = 0.0
        bonded[i, j] = True
        bonded[j, i] = True
        val_used[i] += 1
        val_used[j] += 1
        if dir_on:
            # theta = direcao da ligacao RECEM-FORMADA. Gravar aqui (e nao
            # recomputar do grafo a cada passo) da' um eixo estavel: os indices
            # de ligacao mudam na compactacao, e re-ancorar fazia theta virar.
            th_i = math.atan2(uy[k], ux[k])
            theta[i] = th_i
            theta[j] = th_i + math.pi
            if theta[j] > math.pi:
                theta[j] -= 2.0 * math.pi
        e[i] -= energy_cost
        e[j] -= energy_cost
        n_bonds += 1
    return n_bonds


@njit(cache=True, fastmath=True)
def _integrate(x, v, F, e, sp, phi, T, gamma, dt, L, f_active, metab, sensor_sp,
               out_diss):
    """Semi-implicito + autoconsumo de energia pela propulsao + Langevin."""
    n = x.shape[0]
    damp = math.exp(-gamma * dt)
    noise = math.sqrt(2.0 * T * gamma * dt)
    diss = 0.0
    for i in range(n):
        if sp[i] == sensor_sp:
            a = f_active * e[i]
            F[i, 0] += a * math.cos(phi[i])
            F[i, 1] += a * math.sin(phi[i])
            e[i] = max(0.0, e[i] - metab * a * dt)
        else:
            e[i] = max(0.0, e[i] - 0.3 * metab * dt)
        v[i, 0] = (v[i, 0] + F[i, 0] * dt) * damp + noise * np.random.normal(0.0, 1.0)
        v[i, 1] = (v[i, 1] + F[i, 1] * dt) * damp + noise * np.random.normal(0.0, 1.0)
        diss += gamma * (v[i, 0] * v[i, 0] + v[i, 1] * v[i, 1]) * dt
        x[i, 0] += v[i, 0] * dt
        x[i, 1] += v[i, 1] * dt
        if x[i, 0] >= L:
            x[i, 0] -= L
        elif x[i, 0] < 0.0:
            x[i, 0] += L
        if x[i, 1] >= L:
            x[i, 1] -= L
        elif x[i, 1] < 0.0:
            x[i, 1] += L
    out_diss[0] = diss


@njit(cache=True, fastmath=True)
def _field_sources(G, W, H, C, x, sp, phi, e, L, dt, emit_rate, cons_rate,
                   rad_base, rad_pattern, energy_yield, sensor_sp, kappa,
                   cons_mult):
    """Radiacao -> nutriente; consumo e conversao em energia interna;
    emissores depositam sinal; sensores leem o gradiente e viram a fase."""
    dx = L / W
    dy = L / H
    inv_dx = 1.0 / dx
    inv_dy = 1.0 / dy

    for iy in range(H):
        py = (iy + 0.5) * dy / L
        fy = math.sin(2.0 * math.pi * py)
        for ix in range(W):
            px = (ix + 0.5) * dx / L
            fx = math.sin(2.0 * math.pi * px)
            G[(iy * W + ix) * C + 1] += rad_base * (1.0 + rad_pattern * fx * fy) * dt

    for i in range(x.shape[0]):
        if sp[i] != sensor_sp:
            continue
        em = emit_rate * (0.5 + 0.5 * math.sin(phi[i])) * min(1.0, e[i]) * dt
        if em <= 0.0:
            continue
        fx = x[i, 0] * inv_dx
        fy = x[i, 1] * inv_dy
        ix = int(fx)
        iy = int(fy)
        wx = fx - ix
        wy = fy - iy
        ix0 = ix % W
        iy0 = iy % H
        ix1 = (ix + 1) % W
        iy1 = (iy + 1) % H
        G[(iy0 * W + ix0) * C] += em * (1.0 - wx) * (1.0 - wy)
        G[(iy0 * W + ix1) * C] += em * wx * (1.0 - wy)
        G[(iy1 * W + ix0) * C] += em * (1.0 - wx) * wy
        G[(iy1 * W + ix1) * C] += em * wx * wy

    for i in range(x.shape[0]):
        cm = cons_mult[sp[i]]
        if cm <= 0.0:
            continue
        ix = int(x[i, 0] * inv_dx) % W
        iy = int(x[i, 1] * inv_dy) % H
        idx = (iy * W + ix) * C + 1
        avail = G[idx]
        if avail <= 1e-12:
            continue
        want = cons_rate * cm * dt
        take = avail if avail < want else want
        G[idx] = avail - take
        e[i] = min(1.0, e[i] + take * energy_yield)

    for i in range(x.shape[0]):
        if sp[i] != sensor_sp:
            continue
        ix = int(x[i, 0] * inv_dx) % W
        iy = int(x[i, 1] * inv_dy) % H
        gx = G[(iy * W + ((ix + 1) % W)) * C] - G[(iy * W + ((ix - 1) % W)) * C]
        gy = G[((((iy + 1) % H) * W) + ix) * C] - G[((((iy - 1) % H) * W) + ix) * C]
        phi[i] += dt * (kappa * (gx * math.cos(phi[i]) + gy * math.sin(phi[i]))
                        + 0.6 * np.random.normal(0.0, 1.0))
        if phi[i] > math.pi:
            phi[i] -= 2.0 * math.pi
        elif phi[i] < -math.pi:
            phi[i] += 2.0 * math.pi


@njit(cache=True, fastmath=True)
def _diffuse(G, Gn, W, H, C, D, decay, dt, nsub, wall, k_bar, L):
    """Difusao explicita CONSERVATIVA com condutividade por celula.

    `wall` = densidade de parede por celula (0 = livre, 1 = bloqueado).
    `k_bar` = quanto a parede bloqueia a difusao (0 = transparente).

    POR QUE A MEMBRANA TEM DE BARRAR O CAMPO E NAO SO' AS PARTICULAS:
    `_wall_forces` (L28) impede o corpo de atravessar a ligacao, mas o
    NUTRIENTE difunde pelo grid e nao sabe que existe ligacao. Medido na L28:
    anel com 55 particulas dentro e TVD z=+1.00 -- o interior nao se distingue
    de uma janela vazia porque o campo o reabastece em ~D*dt.
    Uma membrana de verdade e' uma barreira de PERMEABILIDADE: reduz o fluxo
    do solvente atraves da cadeia. Aqui isso e' `D_eff = D*(1-k_bar*wall)`.

    POR QUE A FORMA CONSERVATIVA (L59): a versao anterior aplicava
    `coef * lap` com o coeficiente da celula CENTRAL. Isso nao e' conservativo
    quando `coef` varia entre vizinhas: a parede recebe fluxo calculado com o
    coeficiente dela e emite com o das vizinhas, fabricando campo do nada.
    Aqui o FLUXO e' calculado uma vez por face, com a condutividade media das
    duas celulas, e aplicado com sinais opostos. Conserva massa exatamente.

    O `if val < 0` anterior tambem descartava massa nos picos de fonte
    pontual (G_max=33.5 com G_med=4.0). Medido: G_total chegava a 90x o
    equilibrio teorico e crescia sem limite. Aqui a massa e' redistribuida
    no `Gn` e so' o decay remove; nao ha' corte.

    O BUG DIMENSIONAL (L61): ate' a L61 a condutividade de face era `D*dts`,
    SEM dividir por `dx^2`. Com L=1 e W=96 isso da' D_eff = D*dx^2 = 3.8e-05
    em vez de D=0.35 -- a difusao real era 9216x menor que a pedida. O campo
    nunca difundiu: espalhava ~2 celulas em 10000 passos. O `nsub` sempre
    esteve certo (a formula `ceil(D*dt/(0.2*dx^2))` assume unidades fisicas,
    e com o coeficiente correto da' r=0.2 exato) -- era o `coef` que discordava
    dele. Corrigido: `k = D*dts/dx2`.
    """
    dx2 = (L / W) ** 2
    dts = dt / nsub
    for s in range(nsub):
        # 1) decay implicito local (nao muda a conservacao do fluxo)
        for iy in range(H):
            iy_c = iy * W
            for ix in range(W):
                for c in range(C):
                    idx = (iy_c + ix) * C + c
                    Gn[idx] = G[idx] / (1.0 + decay * dts)
        # 2) redistribuicao conservativa pelos eixos x e y
        for iy in range(H):
            iy_c = iy * W
            for ix in range(W):
                ix_r = (ix + 1) % W
                a = iy_c + ix
                b = iy_c + ix_r
                ka = D * dts * (1.0 - k_bar * wall[a]) / dx2
                kb = D * dts * (1.0 - k_bar * wall[b]) / dx2
                if ka < 0.0:
                    ka = 0.0
                if kb < 0.0:
                    kb = 0.0
                k = 0.5 * (ka + kb)          # condutividade da FACE
                for c in range(C):
                    ia = a * C + c
                    ib = b * C + c
                    f = k * (G[ia] - G[ib])  # fluxo a -> b
                    Gn[ia] -= f
                    Gn[ib] += f
        for iy in range(H):
            iy_up = ((iy + 1) % H) * W
            iy_c = iy * W
            for ix in range(W):
                a = iy_c + ix
                b = iy_up + ix
                ka = D * dts * (1.0 - k_bar * wall[a]) / dx2
                kb = D * dts * (1.0 - k_bar * wall[b]) / dx2
                if ka < 0.0:
                    ka = 0.0
                if kb < 0.0:
                    kb = 0.0
                k = 0.5 * (ka + kb)
                for c in range(C):
                    ia = a * C + c
                    ib = b * C + c
                    f = k * (G[ia] - G[ib])
                    Gn[ia] -= f
                    Gn[ib] += f
        # 3) escrita, sem corte: valor negativo aqui so' significa que o
        #    sub-passo foi grande demais (instabilidade), nao que falta massa
        for k in range(G.shape[0]):
            G[k] = Gn[k]


@njit(cache=True, fastmath=True)
def _wall_density(wall, W, H, C, bi, bj, act, x, n_bonds, L, r_cell):
    """Marca em `wall[]` as celulas do grid que um segmento de ligacao ocupa.

    E' a ponte entre a quimica (ligacoes como segmentos) e o campo de difusao.
    Sem isto o nutriente atravessa a membrana como se ela nao existisse
    (L28: anel com 55 particulas dentro, TVD z=+1.00).

    PRECISA DO MASK `act`: slots inativos mantem bi/bj antigos, entao sem o
    teste o kernel desenhava parede para ligacoes MORTAS e a cobertura subia
    sem quimica nenhuma (medido: 99.9% com 509 ligacoes, nonsense).
    """
    inv_dx = W / L
    inv_dy = H / L
    half = 0.5 * L
    for k in range(n_bonds):
        if not act[k]:
            continue
        if bi[k] < 0 or bj[k] < 0:
            continue
        ax = x[bi[k], 0]
        ay = x[bi[k], 1]
        bx = x[bj[k], 0] - ax
        by = x[bj[k], 1] - ay
        if bx > half:
            bx -= L
        elif bx < -half:
            bx += L
        if by > half:
            by -= L
        elif by < -half:
            by += L
        nstep = int(math.ceil(math.sqrt(bx * bx + by * by) * inv_dx * 2.0))
        if nstep < 1:
            nstep = 1
        for s in range(nstep + 1):
            t = s / nstep
            px = ax + t * bx
            py = ay + t * by
            ix = int(px * inv_dx) % W
            iy = int(py * inv_dy) % H
            # BUG CORRIGIDO: antes escrevia em wall[cell*C] enquanto _diffuse
            # le wall[cell] (stride 1 vs C). Eram conjuntos DISJUNTOS de
            # celulas: a difusao nunca via a parede que o probe media. O 98%
            # de cobertura era artefato dessa dessincronizacao.
            cell = iy * W + ix
            wall[cell] = 1.0


@njit(cache=True, fastmath=True)
def _sample_field(G, W, H, C, x, L, out):
    inv = 1.0 / (L / W)
    for i in range(x.shape[0]):
        ix = int(x[i, 0] * inv) % W
        iy = int(x[i, 1] * inv) % H
        out[i] = G[(iy * W + ix) * C]


@njit(cache=True, fastmath=True)
def _field_gradient(G, W, H, C, x, L, gx, gy):
    """Gradiente do canal de sinal avaliado na posicao de cada particula.

    Diferencas centrais na grade, interpolacao bilinear na posicao. E' o
    gradiente LOCAL do campo -- a mesma informacao que um quimico "sente" ao
    difundir. Habilita quimiotaxia sem nenhuma regra de decisao.
    """
    dx = L / W
    dy = L / H
    invx = 1.0 / dx
    invy = 1.0 / dy
    for i in range(x.shape[0]):
        fx = x[i, 0] * invx
        fy = x[i, 1] * invy
        ix = int(fx) % W
        iy = int(fy) % H
        tx = fx - int(fx)
        ty = fy - int(fy)
        # quatro vizinhos do canal 0 (sinal)
        x0 = ix
        x1 = (ix + 1) % W
        y0 = iy
        y1 = (iy + 1) % H
        gx00 = (G[(y0 * W + ((x0 + 1) % W)) * C] - G[(y0 * W + ((x0 - 1) % W)) * C]) * 0.5 * invx
        gx10 = (G[(y0 * W + ((x1 + 1) % W)) * C] - G[(y0 * W + ((x1 - 1) % W)) * C]) * 0.5 * invx
        gx01 = (G[(y1 * W + ((x0 + 1) % W)) * C] - G[(y1 * W + ((x0 - 1) % W)) * C]) * 0.5 * invx
        gx11 = (G[(y1 * W + ((x1 + 1) % W)) * C] - G[(y1 * W + ((x1 - 1) % W)) * C]) * 0.5 * invx
        gy00 = (G[(((y0 + 1) % H) * W + x0) * C] - G[(((y0 - 1) % H) * W + x0) * C]) * 0.5 * invy
        gy10 = (G[(((y0 + 1) % H) * W + x1) * C] - G[(((y0 - 1) % H) * W + x1) * C]) * 0.5 * invy
        gy01 = (G[(((y1 + 1) % H) * W + x0) * C] - G[(((y1 - 1) % H) * W + x0) * C]) * 0.5 * invy
        gy11 = (G[(((y1 + 1) % H) * W + x1) * C] - G[(((y1 - 1) % H) * W + x1) * C]) * 0.5 * invy
        gx[i] = (gx00 * (1 - tx) + gx10 * tx) * (1 - ty) + (gx01 * (1 - tx) + gx11 * tx) * ty
        gy[i] = (gy00 * (1 - tx) + gy10 * tx) * (1 - ty) + (gy01 * (1 - tx) + gy11 * tx) * ty


@njit(cache=True, fastmath=True)
def _compact(bi, bj, act, ages, n_bonds, obi, obj, oact, oages):
    m = 0
    for k in range(n_bonds):
        if act[k]:
            obi[m] = bi[k]
            obj[m] = bj[k]
            oact[m] = True
            oages[m] = ages[k]
            m += 1
    return m


@njit(cache=True, fastmath=True)
def _chemotaxis_adapt(x, sp, gx, gy, G, W, H, C, chi_species, chi, g_ref,
                      beta, F):
    """Quimiotaxia com ADAPTACAO/DESENSITIZACAO do receptor.

    Forca proporcional ao gradiente, com o SINAL trocado onde o campo local
    esta' acima de `g_ref`:

        w    = 0.5 * (1 - tanh(beta * (G_local - g_ref)))     em (0,1)
        sign = 2*w - 1                                        em (-1,+1)

        F += chi * grad * sign

    Em campo baixo o receptor esta' dessensibilizado (sign>0): a particula
    sobe o gradiente, em direcao ao sinal. Em campo alto o receptor saturou
    (sign<0): a particula desce o gradiente, afastando-se do maximo.

    Isso e' Keller-Segel com saturacao de receptor. Nao ha' decisao: a forca
    e' uma funcao continua da concentracao local. A consequencia (acumulo em
    ANEL em vez de caroco no maximo) e' previsao falsificavel da L48.
    """
    if chi == 0.0:
        return 0.0
    dx = 1.0 / (W / 1.0)
    dy = 1.0 / (H / 1.0)
    acc = 0.0
    for i in range(x.shape[0]):
        if not chi_species[sp[i]]:
            continue
        # campo local no canal 0 (vizinho mais proximo, mesma convencao
        # de _field_sources, que tambem le' o canal 0)
        ix = int(x[i, 0] * W) % W
        iy = int(x[i, 1] * H) % H
        gloc = G[(iy * W + ix) * C]
        w = 0.5 * (1.0 - math.tanh(beta * (gloc - g_ref)))
        sign = 2.0 * w - 1.0
        F[i, 0] += chi * gx[i] * sign
        F[i, 1] += chi * gy[i] * sign
        acc += chi * sign * (gx[i] * gx[i] + gy[i] * gy[i]) ** 0.5
    return acc


@njit(cache=True, fastmath=True)
def _chemotaxis(x, sp, gx, gy, chi_species, chi, F):
    """Forca proporcional ao gradiente do sinal, so nas especies sensiveis.

    v ~ chi * grad(G)  e' a mesma estrutura de uma deriva eletroforetica: uma
    forca constitutiva que responde a um campo local, sem nenhuma decisao.
    Sobe o gradiente (chi>0 = atrai para onde o sinal e' forte).
    """
    if chi == 0.0:
        return 0.0
    acc = 0.0
    for i in range(x.shape[0]):
        if not chi_species[sp[i]]:
            continue
        F[i, 0] += chi * gx[i]
        F[i, 1] += chi * gy[i]
        acc += chi * (gx[i] * gx[i] + gy[i] * gy[i]) ** 0.5
    return acc


# ----------------------------------------------------------------------------
# 2. UNIVERSO
# ----------------------------------------------------------------------------

class Universe:
    def __init__(self, cfg: CosmologyConfig) -> None:
        self.cfg = cfg
        self.reset(cfg.seed)

    def _alloc(self) -> None:
        c = self.cfg
        n = c.N
        self.x = np.zeros((n, 2))
        self.v = np.zeros((n, 2))
        self.F = np.zeros((n, 2))
        self.sp = np.zeros(n, dtype=np.int64)
        self.phi = np.zeros(n)
        self.e = np.zeros(n)
        self.val_used = np.zeros(n, dtype=np.int64)
        self.cap = int(n * 3) + 16
        self.bi = np.zeros(self.cap, dtype=np.int64)
        self.bj = np.zeros(self.cap, dtype=np.int64)
        self.act = np.zeros(self.cap, dtype=np.bool_)
        self.ages = np.zeros(self.cap)
        self.bonded = np.zeros((n, n), dtype=np.bool_)
        self.cat_n = np.zeros(n, dtype=np.int64)
        self.G = np.zeros(c.W * c.H * c.C)
        self.wall = np.zeros(c.W * c.H * c.C)
        self.Gn = np.zeros(c.W * c.H * c.C)
        self.diss = np.zeros(1)
        self.n_bonds = 0
        self.step_idx = 0
        self.power_window = 0.0
        self.diss_window = 0.0
        self.pi = np.zeros(0, dtype=np.int64)
        self.pj = np.zeros(0, dtype=np.int64)
        self.pux = np.zeros(0)
        self.puy = np.zeros(0)
        self.pdr = np.zeros(0)
        self.gx = np.zeros(n)
        self.gy = np.zeros(n)
        # orientacao direcional (valencia com angulo) -- opt-in via dir_valence
        self.theta = np.zeros(n)
        self.om = np.zeros(n)
        # quiralidade fixa (+-1) por particula: define para que lado a cadeia
        # encurva a cada ligacao; sem isso a curvatura se cancela ao longo do corpo
        self.chir = np.zeros(n)

    def reset(self, seed: int) -> None:
        self._alloc()
        _big_bang(self.x, self.v, self.sp, self.phi, self.e, self.cfg.pop,
                  self.cfg.L, self.cfg.T_bath, int(seed) & 0x7FFFFFFF)
        self.n_bonds = 0
        self.act[:] = False
        self.bonded[:] = False
        self.val_used[:] = 0
        self.theta[:] = self.phi
        self.om[:] = 0.0
        rs = np.random.default_rng(int(seed) & 0x7FFFFFFF)
        self.chir[:] = np.where(rs.random(self.cfg.N) < 0.5, -1.0, 1.0)
        self.G[:] = 0.0
        self.step_idx = 0
        self.power_window = 0.0
        self.diss_window = 0.0

    # -- vizinhanca -----------------------------------------------------------
    def _pairs(self) -> None:
        from scipy.spatial import cKDTree
        L = self.cfg.L
        r = max(self.cfg.rcut, self.cfg.rbind)
        pr = cKDTree(self.x, boxsize=L).query_pairs(r=r, output_type="ndarray")
        if pr.size == 0:
            self.pi = np.zeros(0, dtype=np.int64)
            self.pj = np.zeros(0, dtype=np.int64)
            self.pux = self.puy = self.pdr = np.zeros(0)
            return
        i = pr[:, 0].astype(np.int64)
        j = pr[:, 1].astype(np.int64)
        dx = self.x[j, 0] - self.x[i, 0]
        dy = self.x[j, 1] - self.x[i, 1]
        dx = np.where(dx > 0.5 * L, dx - L, np.where(dx < -0.5 * L, dx + L, dx))
        dy = np.where(dy > 0.5 * L, dy - L, np.where(dy < -0.5 * L, dy + L, dy))
        d = np.sqrt(dx * dx + dy * dy)
        m = d > 1e-9
        self.pi, self.pj, self.pdr = i[m], j[m], d[m]
        self.pux = dx[m] / self.pdr
        self.puy = dy[m] / self.pdr

    # -- passo ----------------------------------------------------------------
    def step(self) -> None:
        c = self.cfg
        self._pairs()
        power = _forces(self.x, self.v, self.sp, c.A, c.rcut, c.rcore, c.kcore,
                        self.pi, self.pj, self.pux, self.puy, self.pdr, self.F)
        _catalyst_count(self.sp, self.pi, self.pj, self.pdr, c.rcut,
                        CATALYST_SP, self.cat_n)
        _bond_dynamics(self.x, c.L, self.sp, self.bi, self.bj, self.act,
                       self.ages, self.n_bonds, c.l0, c.kbond, c.Ebond, self.F,
                       self.val_used, self.bonded, self.e, c.rbreak,
                       c.T_bath, DT)
        if c.k_aff != 0.0:
            # o campo precisa estar populado ANTES da catalise: deposita so' a
            # emissao aqui (a segunda metade de _field_sources roda depois e
            # faz consumo/fase/difusao). Sem isso G=0 e o mecanismo morre.
            _field_emit_only(self.G, c.W, c.H, c.C, self.x, self.sp,
                             self.phi, self.e, c.L, DT, c.emit_rate, SENSOR_SP)
            self.n_bonds = _bond_formation_aff(
                self.x, self.v, self.sp, self.e, self.pi, self.pj, self.pux,
                self.puy, self.pdr, self.bi, self.bj, self.act, self.ages,
                self.n_bonds, self.cap, self.bonded, self.val_used, c.V,
                c.Eact, c.rbind, c.form_prob, c.bond_energy_cost, self.cat_n,
                self.theta, self.chir, c.bond_angle, -1.0, False,
                self.G, c.W, c.H, c.C, c.k_aff, c.g_aff, c.aff_width)
        else:
            self.n_bonds = _bond_formation(
                self.x, self.v, self.sp, self.e, self.pi, self.pj, self.pux,
                self.puy, self.pdr, self.bi, self.bj, self.act, self.ages,
                self.n_bonds, self.cap, self.bonded, self.val_used, c.V, c.Eact,
                c.rbind, c.form_prob, c.bond_energy_cost, self.cat_n,
                self.theta, self.chir, c.bond_angle, -1.0, False)
        if c.emit_bonds != 0.0:
            # EMISSAO PELA LIGACAO (L55): o sitio catalitico e' o polimero.
            # O numero de fontes e' o numero de ligacoes, que a quimica acabou
            # de produzir. Nenhuma fonte e' injetada. Tem de vir ANTES do
            # gradiente (linha seguinte), senao a quimiotaxia le' campo velho.
            _field_emit_bonds(self.G, c.W, c.H, c.C, self.x, self.bi, self.bj,
                              self.n_bonds, c.L, DT, c.emit_bonds, self.sp, 1)
        if c.k_bend != 0.0:
            _bend_forces(self.x, c.L, self.bi, self.bj, self.act, self.n_bonds,
                         self.F, c.k_bend, c.bond_angle, c.bend_cap)
        if c.k_pers != 0.0:
            _persist_forces(self.x, c.L, self.bi, self.bj, self.act,
                            self.n_bonds, self.F, c.k_pers, c.l_pers)
        if c.k_wall != 0.0:
            _wall_forces(self.x, c.L, self.bi, self.bj, self.act, self.n_bonds,
                         self.F, c.k_wall, c.r_wall)
        if self.n_bonds > cap_threshold(self.cap):
            self._compact_bonds()
        # quimiotaxia: precisa do gradiente ANTES de integrar
        if c.chi != 0.0:
            _field_gradient(self.G, c.W, c.H, c.C, self.x, c.L, self.gx, self.gy)
            if c.chi_adapt != 0.0:
                _chemotaxis_adapt(self.x, self.sp, self.gx, self.gy, self.G,
                                  c.W, c.H, c.C, c.chi_species, c.chi,
                                  c.g_ref, c.adapt_beta, self.F)
            else:
                _chemotaxis(self.x, self.sp, self.gx, self.gy,
                            c.chi_species, c.chi, self.F)
        _integrate(self.x, self.v, self.F, self.e, self.sp, self.phi,
                   c.T_bath, c.gamma, DT, c.L, c.f_active, c.metab_rate,
                   SENSOR_SP, self.diss)
        _field_sources(self.G, c.W, c.H, c.C, self.x, self.sp, self.phi,
                       self.e, c.L, DT, c.emit_rate, c.cons_rate,
                       c.rad_base, c.rad_pattern, c.energy_yield,
                       SENSOR_SP, c.phi_kappa, c.cons_mult)
        dx2 = (c.L / c.W) ** 2
        nsub = max(1, int(math.ceil(c.D * DT / (0.2 * dx2))))
        if c.k_bar > 0.0 or c.wall_probe:
            self.wall[:] = 0.0
            _wall_density(self.wall, c.W, c.H, c.C, self.bi, self.bj,
                          self.act, self.x, self.n_bonds, c.L, c.r_wall)
        _diffuse(self.G, self.Gn, c.W, c.H, c.C, c.D, c.decay, DT, nsub,
                 self.wall, c.k_bar, c.L)
        # energia injetada pela componente nao-reciproca (unidades de energia)
        self.power_window += power * DT
        self.diss_window += self.diss[0]
        self.step_idx += 1

    def _compact_bonds(self) -> None:
        obi = np.zeros_like(self.bi)
        obj = np.zeros_like(self.bj)
        oact = np.zeros_like(self.act)
        oages = np.zeros_like(self.ages)
        m = _compact(self.bi, self.bj, self.act, self.ages, self.n_bonds,
                     obi, obj, oact, oages)
        self.bi[:m] = obi[:m]
        self.bj[:m] = obj[:m]
        self.act[:m] = oact[:m]
        self.ages[:m] = oages[:m]
        self.act[m:] = False
        self.n_bonds = m

    # -- dados ----------------------------------------------------------------
    def active_bonds(self):
        idx = np.nonzero(self.act[: self.n_bonds])[0]
        return self.bi[idx], self.bj[idx], self.ages[idx]

    def kinetic_energy(self) -> float:
        return float(0.5 * np.mean(np.sum(self.v * self.v, axis=1)))

    def mean_speed(self) -> float:
        return float(np.mean(np.sqrt(np.sum(self.v * self.v, axis=1))))

    def polar_order(self) -> float:
        s = np.linalg.norm(np.sum(self.v, axis=0))
        return float(s / (np.sum(np.sqrt(np.sum(self.v * self.v, axis=1))) + 1e-12))


def cap_threshold(cap: int) -> int:
    return int(cap * 0.85)


# ----------------------------------------------------------------------------
# 3. TELEMETRIA
# ----------------------------------------------------------------------------

class TelemetryEngine:
    def __init__(self, cfg: CosmologyConfig) -> None:
        self.cfg = cfg
        # historico (tamanho do componente por particula, velocidade) para o ICA
        self._hist: list[tuple[np.ndarray, np.ndarray]] = []
        t = np.linspace(0.0, 1.0, 256)
        self.lut = (np.stack([np.clip(3 * t - 0.6, 0, 1),
                              np.clip(3 * t - 1.4, 0, 1),
                              np.clip(3 * t, 0, 1)], axis=1) * 255.0)

    # -- metricas -------------------------------------------------------------
    @staticmethod
    def shannon_spatial(x: np.ndarray, L: float, bins: int = 8) -> float:
        h, _, _ = np.histogram2d(x[:, 0], x[:, 1], bins=bins, range=[[0, L], [0, L]])
        p = h.ravel() / max(1.0, h.sum())
        p = p[p > 0]
        return float(-np.sum(p * np.log2(p)))

    @staticmethod
    def ideal_gas_entropy(n: int, bins: int = 8, draws: int = 5) -> float:
        """Entropia de referencia: mesma N particulas jogadas uniformemente na
        mesma grade. log2(bins^2) e' um teto inalcancavel com N finito, entao a
        referencia honesta e' a do gas ideal com a mesma amostragem."""
        rng = np.random.default_rng(12345)
        vals = []
        for _ in range(draws):
            h, _, _ = np.histogram2d(rng.random(n), rng.random(n), bins=bins,
                                     range=[[0, 1], [0, 1]])
            p = h.ravel() / h.sum()
            p = p[p > 0]
            vals.append(-np.sum(p * np.log2(p)))
        return float(np.mean(vals))

    @staticmethod
    @njit(cache=True)
    def lz76(bits: np.ndarray) -> int:
        """Complexidade de Lempel-Ziv (LZ76) de uma sequencia binaria.

        Compilado com njit: a versao Python pura sobre a string de 4096 bits
        custava ~641 ms por chamada e dominava todo o orcamento de tempo real
        (a medicao inteira levava 601 ms). Em numba o custo e' irrelevante.
        Indices explicitos, sem fatiar string."""
        n = bits.size
        if n == 0:
            return 0
        c = 1
        l = 1
        i = 0
        k = 1
        k_max = 1
        while True:
            if l + k - 1 >= n:
                c += 1
                break
            if bits[i + k - 1] == bits[l + k - 1]:
                k += 1
                if l + k > n:
                    c += 1
                    break
            else:
                if k > k_max:
                    k_max = k
                i += 1
                if i == l:
                    c += 1
                    l += k_max
                    if l + 1 > n:
                        break
                    i = 0
                    k = 1
                    k_max = 1
                else:
                    k = 1
        return c

    @classmethod
    def lz_complexity(cls, x: np.ndarray, sp: np.ndarray, L: float, bins: int = 64,
                      rng: np.random.Generator | None = None) -> float:
        """Complexidade de Lempel-Ziv normalizada por um controle aleatorio com
        exatamente o mesmo numero de celulas ocupadas.

        A ocupacao binaria (nao a contagem) e' o que importa: um cristal forma
        manchas contiguas e comprime em poucos padroes, um gas ocupa celulas
        ao acaso e satura. Razao < 1 = estrutura; ~1 = aleatorio."""
        ix = np.clip((x[:, 0] / L * bins).astype(np.int64), 0, bins - 1)
        iy = np.clip((x[:, 1] / L * bins).astype(np.int64), 0, bins - 1)
        occ = np.zeros((bins, bins), dtype=bool)
        occ[iy, ix] = True
        flat = np.ravel(occ)
        n_occ = int(flat.sum())
        if n_occ < 2:
            return 0.0
        c_state = cls.lz76(flat)
        r = rng if rng is not None else np.random.default_rng(999)
        ctrl = np.zeros(flat.size, dtype=bool)
        ctrl[r.choice(flat.size, size=n_occ, replace=False)] = True
        c_ctrl = cls.lz76(ctrl)
        return float(c_state / max(1, c_ctrl))

    @staticmethod
    def clustering(x: np.ndarray, L: float, bins: int = 24) -> float:
        """Coeficiente de agrupamento: desvio/ media das contagens por celula.

        Para particulas independentes a contagem e' de Poisson (cv ~ 1.0).
        cv >> 1 = aglomeracao real; cv < 1 = anti-correlacao (reticulado).
        Detalhe importante: a entropia global de Shannon NAO detecta
        polimerizacao com N fixo (1500 particulas saturam poucas celulas),
        entao este e' o indicador honesto de estrutura local."""
        h, _, _ = np.histogram2d(x[:, 0], x[:, 1], bins=bins, range=[[0, L], [0, L]])
        m = h.mean()
        if m <= 0:
            return 0.0
        return float(h.std() / m)

    @staticmethod
    def components(bi: np.ndarray, bj: np.ndarray, n: int):
        if bi.size == 0:
            return 0, 0, 0.0, 0
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
        _, lab = connected_components(g, directed=False)
        sizes = np.bincount(lab)
        multi = sizes[sizes > 1]
        multi = np.sort(multi)[::-1]
        if multi.size == 0:
            return 0, 0, 0.0, 0
        # topologia: fraqueza de tamanhos distintos (diversidade de moleculas)
        kinds = int(np.unique(multi).size)
        return int(multi.size), int(multi[0]), float(multi.mean()), kinds

    @staticmethod
    def mutual_info(sig: np.ndarray, speed: np.ndarray, bins: int = 8,
                    shuffled: np.ndarray | None = None) -> float:
        """Informacao mutua observada (bits) entre campo local e velocidade."""
        if sig.max() - sig.min() < 1e-12:
            return 0.0
        hj, _, _ = np.histogram2d(sig, speed, bins=bins)
        pxy = hj / max(1.0, hj.sum())
        px = pxy.sum(axis=1, keepdims=True)
        py = pxy.sum(axis=0, keepdims=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where((pxy > 0) & (px * py > 0), pxy / (px * py), 1.0)
            mi = float(np.sum(pxy * np.log2(ratio)))
        return max(0.0, mi)

    @classmethod
    def mutual_info_corrected(cls, sig: np.ndarray, speed: np.ndarray,
                              bins: int = 8, shuffles: int = 5,
                              rng: np.random.Generator | None = None) -> tuple[float, float]:
        """MI observada menos o vies de amostragem finita, estimado embaralhando
        o sinal (mesmas marginais, acoplamento destruido). Sem isso, MI com 1500
        pontos e 64 caixas reporta ~0.02 bits de puro ruido e parece 'comunicacao'."""
        r = rng if rng is not None else np.random.default_rng(4242)
        obs = cls.mutual_info(sig, speed, bins)
        nulls = []
        s = sig.copy()
        for _ in range(shuffles):
            r.shuffle(s)
            nulls.append(cls.mutual_info(s, speed, bins))
        null = float(np.mean(nulls))
        return max(0.0, obs - null), null

    @classmethod
    def mutual_info_significance(cls, sig: np.ndarray, speed: np.ndarray,
                                 bins: int = 8, shuffles: int = 30,
                                 rng: np.random.Generator | None = None
                                 ) -> tuple[float, float, float]:
        """MI corrigida + z-score contra o nulo embaralhado.

        Subtracao da media e' insuficiente para decidir se ha acoplamento: o
        nulo tem desvio-padrao ~0.004 bits e o ruido flutua +-1 sigma. Medido
        em 8 blocos de 1000 passos (seed 3): z variou de -1.16 a +1.24, isto e',
        NENHUM acoplamento. Reportar `MI=0.0014` como sinal seria mentira.
        Devolve (mi_corrigida, nulo_medio, z). Acoplamento real exige z >= 3.
        """
        r = rng if rng is not None else np.random.default_rng(4242)
        obs = cls.mutual_info(sig, speed, bins)
        s = sig.copy()
        nulls = np.empty(shuffles)
        for i in range(shuffles):
            r.shuffle(s)
            nulls[i] = cls.mutual_info(s, speed, bins)
        mu = float(nulls.mean())
        sd = float(nulls.std())
        z = (obs - mu) / sd if sd > 1e-12 else 0.0
        return max(0.0, obs - mu), mu, float(z)

    @classmethod
    def mutual_info_conditional(cls, sig: np.ndarray, speed: np.ndarray,
                                cond: np.ndarray, bins_cond: int = 4,
                                bins: int = 6, shuffles: int = 8,
                                rng: np.random.Generator | None = None
                                ) -> tuple[float, float]:
        """I(sinal ; velocidade | densidade), COM NULO PROPRIO.

        Por que isto e' necessario: o sinal e' emitido pelos SENSORES, e
        sensores se aglomeram onde ha mais particulas. Logo densidade alta
        produz sinal alto E velocidade baixa ao mesmo tempo, sem que o sinal
        dirija nada. MI incondicional nesse caso mede geometria de mistura,
        nao comunicacao.

        Aqui a amostra e' estratificada por densidade local: dentro de cada
        estrato de densidade mede-se I(sinal; velocidade) e agrega-se
        ponderado pela massa do estrato. Confundidor de densidade varia
        pouco DENTRO de um estrato, entao nao pode inflar o resultado.

        Se I(G;v|densidade) ~ 0 enquanto I(G;v) > 0, o achado era confundidor.

        IMPORTANTE: o condicional tem vies PROPRIO, e maior que o da MI bruta
        com o mesmo numero de bins. Medido: com chi=0 (sem quimiotaxia) a MI
        condicional crua dava 0.01645 bits -- puro vies de amostragem, nao
        acoplamento. Por isso o nulo e' calculado DENTRO de cada estrato de
        densidade, com embaralhamento que preserva o estrato. Devolve
        (mi_cond_corrigida, nulo_cond) para que o reporte seja comparavel.
        """
        r = rng if rng is not None else np.random.default_rng(4242)
        if not (sig.size == speed.size == cond.size) or sig.size < 50:
            return 0.0, 0.0
        lo, hi = float(cond.min()), float(cond.max())
        if hi - lo < 1e-12:
            return cls.mutual_info(sig, speed, bins), 0.0
        edges = np.linspace(lo, hi * (1 + 1e-9) + 1e-12, bins_cond + 1)
        n = sig.size
        obs = 0.0
        null = 0.0
        for k in range(bins_cond):
            m = (cond >= edges[k]) & (cond < edges[k + 1])
            cnt = int(m.sum())
            if cnt < 60:            # estrato pequeno demais: MI vira ruido
                continue
            w = cnt / n
            sg = sig[m]
            sp = speed[m]
            obs += w * cls.mutual_info(sg, sp, bins)
            acc = 0.0
            s = sg.copy()
            for _ in range(shuffles):
                r.shuffle(s)
                acc += cls.mutual_info(s, sp, bins)
            null += w * (acc / shuffles)
        return max(0.0, float(obs - null)), float(null)

    @staticmethod
    def local_density(x: np.ndarray, L: float, W: int, H: int,
                      radius: int = 2) -> np.ndarray:
        """Contagem de particulas numa vizinhanca (2r+1)^2 da celula de cada uma.

        Nao existe canal de densidade no campo G (C=2: 0=sinal, 1=nutriente),
        entao a densidade e' derivada da propria posicao. Serve como variavel
        de condicionamento para desconfundir MI por aglomeracao.
        """
        inv = W / L
        ix = np.clip((x[:, 0] * inv).astype(np.int64), 0, W - 1)
        iy = np.clip((x[:, 1] * inv).astype(np.int64), 0, H - 1)
        g = np.bincount(iy * W + ix, minlength=W * H).reshape(H, W).astype(np.float64)
        # caixa (2r+1)^2 por soma cumulativa (sem dependencia de scipy)
        pad = np.pad(g, radius + 1, mode="wrap")
        cs = pad.cumsum(0).cumsum(1)
        k = 2 * radius + 1
        # integral image: soma da janela k x k
        out = np.empty((H, W))
        for yi in range(H):
            y0, y1 = yi, yi + k
            out[yi] = (cs[y1 + 1 - 1, k:k + W] - cs[y0, k:k + W]
                       - cs[y1 + 1 - 1, 0:W] + cs[y0, 0:W])
        return out[iy, ix]

    def record(self, u: Universe) -> None:
        """Guarda (tamanho do componente por particula, velocidade) para o ICA.

        Chamar uma vez por passo (custo: bincount + connected_components, ~1.5 ms).
        Guarda no maximo `self.cfg.ica_window` amostras (ring buffer).
        """
        bi, bj, _ = u.active_bonds()
        n = self.cfg.N
        if bi.size == 0:
            csz = np.ones(n, dtype=np.float32)
        else:
            from scipy.sparse import coo_matrix
            from scipy.sparse.csgraph import connected_components
            g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
            _, lab = connected_components(g, directed=False)
            sizes = np.bincount(lab)
            csz = sizes[lab].astype(np.float32)
        spd = np.sqrt(np.sum(u.v * u.v, axis=1)).astype(np.float32)
        self._hist.append((csz, spd))
        w = int(getattr(self.cfg, "ica_window", 64))
        if len(self._hist) > w:
            self._hist.pop(0)

    def ica(self, lag: int | None = None) -> float:
        """INDICE DE CAUSACAO ASCENDENTE -- heuristica inventada. REFUTADA.

        ICA(tau) = I(estrutura(t) ; |v(t+tau)|) - I(|v(t)| ; estrutura(t+tau))

        ATENCAO: esta funcao NAO retorna uma medida (ver LICOES L21).
        `probe_ica_stability.py` mostrou que o valor troca de sinal em ~50% das
        janelas consecutivas dentro do MESMO regime (20-22 de 39), que a
        amplitude temporal e' 13-19x o valor medio, e que nenhum par de regimes
        separa efeito de ruido. O erro de amostragem de cada MI (~0.001 bits
        com N=1500) e' maior que o sinal (~0.0005 bits).

        Mantida no codigo apenas como registro do experimento e para nao perder
        o instrumento caso um dia a estimativa melhore (ex.: MI com mais
        amostras por bin, ou condicionada em densidade). NAO usar como fitness
        e NAO reportar no HUD: `measure()` nao a inclui por esse motivo.

        Precisa de self.record() sendo chamado a cada passo.
        """
        H = self._hist
        if len(H) < 12:
            return 0.0
        lag = int(lag) if lag is not None else max(1, min(20, len(H) // 4))
        T = len(H)
        asc, desc = [], []
        for t in range(T - lag):
            c0, v0 = H[t]
            c1, v1 = H[t + lag]
            # quantizacao em tercis de cada instante (evita bins de histograma
            # decidirem o resultado)
            b0 = np.digitize(c0, [2, 5])
            b1 = np.digitize(v1, np.percentile(v1, [33, 66]))
            asc.append(TelemetryEngine._mi_cat(b0, b1))
            a0 = np.digitize(v0, np.percentile(v0, [33, 66]))
            a1 = np.digitize(c1, [2, 5])
            desc.append(TelemetryEngine._mi_cat(a0, a1))
        if not asc:
            return 0.0
        return float(np.mean(asc) - np.mean(desc))

    @staticmethod
    def _mi_cat(a: np.ndarray, b: np.ndarray) -> float:
        """MI entre duas variaveis categoricas, em bits, sem histograma 2D."""
        def h(x):
            if x.size == 0:
                return 0.0
            _, c = np.unique(x, return_counts=True)
            p = c / c.sum()
            p = p[p > 0]
            return float(-np.sum(p * np.log2(p)))
        ha, hb = h(a), h(b)
        key = a.astype(np.int64) * (int(b.max()) + 2) + b.astype(np.int64)
        return float(max(0.0, ha + hb - h(key)))

    # -- relatorio ------------------------------------------------------------
    def measure(self, u: Universe) -> dict:
        c = u.cfg
        bi, bj, ages = u.active_bonds()
        n_comp, largest, mean_comp, kinds = self.components(bi, bj, c.N)
        H_sp = self.shannon_spatial(u.x, c.L)
        H_ref = self.ideal_gas_entropy(c.N, 8)
        lz = self.lz_complexity(u.x, u.sp, c.L)
        sig = np.empty(c.N)
        _sample_field(u.G, c.W, c.H, c.C, u.x, c.L, sig)
        speed = np.sqrt(np.sum(u.v * u.v, axis=1))
        mi, mi_null, mi_z = self.mutual_info_significance(sig, speed, bins=8,
                                                          shuffles=30)
        # Densidade local: confundidor. Sensores emitem o sinal e se aglomeram
        # onde ha mais particulas, entao densidade alta produz sinal alto E
        # velocidade baixa SEM que o sinal dirija nada.
        dens = self.local_density(u.x, c.L, c.W, c.H, radius=2)
        mi_cond, mi_cond_null = self.mutual_info_conditional(
            sig, speed, dens, bins_cond=4, bins=6, shuffles=8)
        # EXCESSO ABSOLUTO: significancia estatistica nao basta. Com 1500
        # pontos, +0.004 bits passa z=15 e nao significa nada. Acoplamento
        # so conta se for grande E significativo.
        MIN_MI_BITS = 0.010
        mi_ok = (mi_z >= 3.0) and (mi >= MIN_MI_BITS)
        mi_reported = mi if mi_ok else 0.0
        ke = u.kinetic_energy()
        # fluxo de potencia nao-reciproca / dissipacao viscosa (adimensional)
        ne = u.power_window / (u.diss_window + 1e-12)
        bond_frac = float(bi.size) / max(1, c.N)
        mean_age = float(np.mean(ages)) if ages.size else 0.0
        # entropia normalizada: 1.0 = gas ideal, <1 = estrutura/condensacao
        h_norm = H_sp / max(1e-9, H_ref)
        cv = self.clustering(u.x, c.L)

        # --- fitness: cada termo e' uma distancia a um alvo medido -----------
        # cv alvo ~2.5 (aglomerado sem colapsar), LZ alvo ~0.8 (estrutura)
        s_struct = math.exp(-((cv - 2.5) / 2.0) ** 2)
        s_lz = math.exp(-((lz - 0.80) / 0.20) ** 2)
        s_poly = min(1.0, mean_comp / 8.0) * min(1.0, bond_frac / 0.08)
        # MI corrigida: acima de ~0.005 bits ja e' acoplamento real
        s_mi = min(1.0, mi_reported / 0.01)
        s_act = min(1.0, ne / 0.50)
        phi = 0.18 * s_struct + 0.18 * s_lz + 0.28 * s_poly + 0.24 * s_mi + 0.12 * s_act

        diag, note = self._diagnose(u, bond_frac, largest, lz, h_norm, mi_reported,
                                   mean_comp, cv)

        rep = {
            "step": u.step_idx, "time": round(u.step_idx * DT, 3), "N": c.N,
            "species_counts": [int(v) for v in np.bincount(u.sp, minlength=K)],
            "bonds": int(bi.size), "bond_fraction": round(bond_frac, 5),
            "components": n_comp, "largest_component": largest,
            "mean_component": round(mean_comp, 3), "size_kinds": kinds,
            "mean_bond_age": round(mean_age, 3),
            "shannon_bits": round(H_sp, 4), "shannon_ref_gas_bits": round(H_ref, 4),
            "shannon_norm": round(h_norm, 4), "clustering_cv": round(cv, 4),
            "lz_ratio": round(lz, 5),
            "kinetic_energy": round(ke, 6), "mean_speed": round(u.mean_speed(), 5),
            "polar_order": round(u.polar_order(), 5),
            "noneq_ratio": round(ne, 5), "mutual_info_bits": round(mi_reported, 6),
            "mutual_info_raw_bits": round(mi, 6),
            "mutual_info_conditional_bits": round(mi_cond, 6),
            "mutual_info_conditional_null_bits": round(mi_cond_null, 6),
            "mutual_info_null_bits": round(mi_null, 6),
            "mutual_info_z": round(mi_z, 3),
            "mutual_info_significant": bool(mi_ok),
            "mean_internal_energy": round(float(np.mean(u.e)), 5),
            "field_signal_mean": round(float(np.mean(u.G[0::c.C])), 6),
            "field_nutrient_mean": round(float(np.mean(u.G[1::c.C])), 6),
            "fitness_cosmos": round(float(phi), 5), "diagnosis": diag,
            "note": note,
            "terms": {"struct": round(s_struct, 4), "lz": round(s_lz, 4),
                      "poly": round(s_poly, 4), "mi": round(s_mi, 4),
                      "act": round(s_act, 4)},
            "laws_digest": {
                "T_bath": round(c.T_bath, 5), "gamma": round(c.gamma, 4),
                "rcut": round(c.rcut, 4), "Eact_mean": round(float(c.Eact.mean()), 5),
                "Ebond_mean": round(float(c.Ebond.mean()), 4),
                "kbond_mean": round(float(c.kbond.mean()), 2),
                "emit_rate": round(c.emit_rate, 3), "D": round(c.D, 4),
                "decay": round(c.decay, 4), "rad_base": round(c.rad_base, 4),
                "f_active": round(c.f_active, 3), "A_mean": round(float(c.A.mean()), 5),
                "A_asym": round(float(np.abs(c.A - c.A.T).mean()), 5),
            },
        }
        u.power_window = 0.0
        u.diss_window = 0.0
        return rep

    def _diagnose(self, u, bond_frac, largest, lz, h_norm, mi, mean_comp,
                  cv) -> tuple[str, str]:
        """Classificacao por faixas calibradas em regimes de referencia
        (probe_calibra.py): gas -> cv~1.0, LZ~1.0, ligacoes 0;
        cristal -> cv>>1 com LZ baixo; quimica -> ligacoes + componentes."""
        c = u.cfg
        speed = u.mean_speed()
        v_thermal = math.sqrt(max(c.T_bath, 1e-9))
        # referencia de Poisson: com N particulas em `bins^2` celulas, a
        # contagem aleatoria tem cv = 1/sqrt(media). Acima disso = aglomeracao.
        cv_poisson = 1.0 / math.sqrt(max(c.N / (24.0 * 24.0), 1e-9))

        # cristal: tudo empilhado, nenhuma quimica
        if cv > 2.2 * cv_poisson and bond_frac < 0.01 and largest < 5:
            return "MORTO (cristalizado)", (
                f"cv={cv:.2f} vs Poisson {cv_poisson:.2f}; lig={bond_frac:.3f}")
        # gas: distribuicao poissoniana e sem quimica
        if cv < 1.25 * cv_poisson and bond_frac < 0.01:
            return "CAOTICO (gas termico)", (
                f"cv={cv:.2f} ~ Poisson {cv_poisson:.2f}; lig={bond_frac:.3f}")
        # compartimento real: moleculas grandes E aglomeracao espacial
        # "maior" nao basta. Em N=1500, maior=22 e' 1.5% da populacao --
        # chamar isso de emergencia e' autopromocao. Exigimos tambem o que a
        # literatura poe como definicao de vida artificial: acoplamento
        # sensorial (MI corrigida > 0), ou uma molecula que domine a massa.
        # Ver docs/LICOES.md L9 e L11.
        mass_frac = largest / max(1, c.N)
        # MI ja chega zerada se nao passou no teste de significancia (z>=3)
        has_sensing = mi > 0.0
        if largest >= 12 and cv > 1.6 * cv_poisson and (has_sensing or mass_frac >= 0.20):
            return "BORDA DO CAOS (emergencia detectada)", (
                f"maior={largest} ({mass_frac:.1%} da massa) cv={cv:.2f} "
                f"lig={bond_frac:.3f} MI={mi:.4f}")
        # polimero grande mas sem acoplamento sensorial nem massa dominante:
        # houve sintese, nao houve integracao
        if largest >= 12:
            return "QUIMICA DIFUSA (polimeros sem compartimento)", (
                f"maior={largest} ({mass_frac:.1%}) cv={cv:.2f} "
                f"MI={mi:.4f}=sem acoplamento")
        # quimica sem compartimento: polimeros difusos (estado intermediario
        # honesto -- houve sintese, mas nao ha membrana/vesicula ainda)
        if largest >= 5 or mean_comp >= 3.0:
            return "QUIMICA DIFUSA (polimeros sem compartimento)", (
                f"maior={largest} media={mean_comp:.1f} lig={bond_frac:.3f} "
                f"cv={cv:.2f}")
        if speed < 0.2 * v_thermal:
            return "MORTO (cristalizado)", (
                f"velocidade {speed:.3f} << termica {v_thermal:.3f}")
        return "INDEFINIDO", (f"cv={cv:.2f} lig={bond_frac:.3f} "
                              f"maior={largest} MI={mi:.4f} LZ={lz:.3f}")


# ----------------------------------------------------------------------------
# 4. VISUALIZADOR
# ----------------------------------------------------------------------------

class Viewer:
    CANVAS = 760
    PANEL = 420
    H = 800

    def __init__(self, universe: Universe, tel: TelemetryEngine) -> None:
        import pygame
        self.pg = pygame
        pygame.init()
        self.u = universe
        self.tel = tel
        self.w = self.CANVAS + self.PANEL
        self.screen = pygame.display.set_mode((self.w, self.H))
        pygame.display.set_caption("PROJETO GENESE v1 - materia ativa nao-reciproca")
        self.font = pygame.font.SysFont("monospace", 13)
        self.big = pygame.font.SysFont("monospace", 16, bold=True)
        self.clock = pygame.time.Clock()
        self.paused = False
        self.report: dict = {}
        self.scale = self.CANVAS / universe.cfg.L
        self.last_save = ""

    def draw_field(self) -> None:
        u = self.u
        c = u.cfg
        ch = u.G[0::c.C].reshape(c.H, c.W)
        hi = float(np.percentile(ch, 98.0))
        if hi <= 1e-9:
            hi = 1.0
        img = np.clip(ch / hi, 0.0, 1.0)
        rgb = self.tel.lut[(img * 255).astype(np.intp)].astype(np.uint8)
        surf = self.pg.surfarray.make_surface(np.transpose(rgb, (1, 0, 2)))
        self.screen.blit(self.pg.transform.smoothscale(surf, (self.CANVAS, self.CANVAS)), (0, 0))

    def draw_bonds(self) -> None:
        u = self.u
        bi, bj, _ = u.active_bonds()
        if bi.size == 0:
            return
        pts = u.x * self.scale
        layer = self.pg.Surface((self.CANVAS, self.CANVAS), self.pg.SRCALPHA)
        for a, b in zip(bi.tolist(), bj.tolist()):
            self.pg.draw.line(layer, (140, 255, 200, 140),
                              (pts[a, 0], pts[a, 1]), (pts[b, 0], pts[b, 1]), 1)
        self.screen.blit(layer, (0, 0))

    def draw_particles(self) -> None:
        u = self.u
        s = self.scale
        pg = self.pg
        pts = u.x * s
        rad = np.where(u.sp == 5, 4, np.where(u.sp == 2, 3, 2))
        for i in range(u.sp.shape[0]):
            pg.draw.circle(self.screen, SPECIES_COLORS[int(u.sp[i])],
                           (int(pts[i, 0]), int(pts[i, 1])), int(rad[i]))

    def draw_hud(self) -> None:
        pg = self.pg
        r = self.report
        x0 = self.CANVAS + 14
        self.screen.blit(pg.Surface((self.PANEL, self.H)), (self.CANVAS, 0))
        y = 10
        lines = []
        lines.append(("PROJETO GENESE  v1", (255, 255, 255), self.big))
        lines.append((f"passo {r.get('step', 0)}   t={r.get('time', 0)}", (170, 180, 200), self.font))
        diag = r.get("diagnosis", "...")
        dcol = (255, 90, 90) if "MORTO" in diag else ((255, 190, 80) if "CAOTICO" in diag
                                                     else (110, 255, 160))
        lines.append((diag, dcol, self.big))
        lines.append((r.get("note", ""), (150, 160, 180), self.font))
        lines.append((f"Phi_cosmos {r.get('fitness_cosmos', 0):.4f}", (255, 240, 140), self.big))
        rows = [
            ("ligacoes", f"{r.get('bonds',0)} ({r.get('bond_fraction',0):.3f}/N)"),
            ("maior macromolecula", f"{r.get('largest_component',0)} atomos"),
            ("componentes / tamanhos", f"{r.get('components',0)} / {r.get('size_kinds',0)} tipos"),
            ("vida media da ligacao", f"{r.get('mean_bond_age',0):.2f}"),
            ("entropia espacial H", f"{r.get('shannon_bits',0):.2f} bits (max {r.get('shannon_max_bits',8):.0f})"),
            ("complexidade LZ", f"{r.get('lz_ratio',0):.4f}"),
            ("info mutua sinal-mov", f"{r.get('mutual_info_bits',0):.5f} bits"),
            ("fora do equilibrio", f"{r.get('noneq_ratio',0):.4f}"),
            ("energia cinetica", f"{r.get('kinetic_energy',0):.5f}"),
            ("energia interna", f"{r.get('mean_internal_energy',0):.3f}"),
            ("nutriente", f"{r.get('field_nutrient_mean',0):.4f}"),
        ]
        for k, v in rows:
            lines.append((f"{k:<22}{v}", (200, 210, 225), self.font))
        ld = r.get("laws_digest", {})
        lines.append(("LEIS (Theta)", (255, 255, 255), self.big))
        lines.append((f"T={ld.get('T_bath',0):.4f} g={ld.get('gamma',0):.2f} "
                      f"rc={ld.get('rcut',0):.3f}", (190, 200, 215), self.font))
        lines.append((f"Eact={ld.get('Eact_mean',0):.4f} Eb={ld.get('Ebond_mean',0):.2f} "
                      f"k={ld.get('kbond_mean',0):.0f}", (190, 200, 215), self.font))
        lines.append((f"D={ld.get('D',0):.3f} dec={ld.get('decay',0):.2f} "
                      f"emit={ld.get('emit_rate',0):.2f}", (190, 200, 215), self.font))
        lines.append((f"A_asym={ld.get('A_asym',0):.4f}", (190, 200, 215), self.font))
        lines.append(("TECLAS  espaco M R T G S H ESC", (230, 230, 120), self.font))
        if self.last_save:
            lines.append((f"salvo: {self.last_save}", (140, 220, 140), self.font))
        for text, col, fnt in lines:
            self.screen.blit(fnt.render(text, True, col), (x0, y))
            y += fnt.get_linesize() + 1
        y = self.H - 17 * K - 6
        for k in range(K):
            pg.draw.circle(self.screen, SPECIES_COLORS[k], (x0 + 6, y + 6), 5)
            self.screen.blit(self.font.render(SPECIES_NAMES[k], True, (200, 210, 225)), (x0 + 20, y))
            y += 17

    # -- loop -----------------------------------------------------------------
    def run(self, max_steps: int | None = None) -> None:
        pg = self.pg
        u = self.u
        print("[genesis] compilando kernels JIT (primeira vez ~2-5 s)...")
        self.report = self.tel.measure(u)
        running = True
        while running:
            for ev in pg.event.get():
                if ev.type == pg.QUIT:
                    running = False
                elif ev.type == pg.KEYDOWN:
                    running = self._key(ev.key)
            if not self.paused:
                u.step()
                if u.step_idx % 100 == 0:
                    self.report = self.tel.measure(u)
                    d = self.report
                    print(f"[{d['step']:6d}] phi={d['fitness_cosmos']:.4f} "
                          f"lig={d['bonds']:4d} maior={d['largest_component']:3d} "
                          f"H={d['shannon_norm']:.2f} LZ={d['lz_ratio']:.3f} "
                          f"MI={d['mutual_info_bits']:.4f} -> {d['diagnosis']}")
                if max_steps and u.step_idx >= max_steps:
                    running = False
            self.draw_field()
            self.draw_bonds()
            self.draw_particles()
            self.draw_hud()
            pg.display.flip()
            self.clock.tick(60)
        pg.quit()

    def _key(self, key: int) -> bool:
        pg = self.pg
        u = self.u
        c = u.cfg
        if key == pg.K_ESCAPE:
            return False
        if key == pg.K_SPACE:
            self.paused = not self.paused
            print(f"[pausa={self.paused}]")
        elif key == pg.K_m:
            log = c.mutate_laws(np.random.default_rng(), self.report)
            print("[MUTACAO] " + " | ".join(log))
            u.reset(c.seed)
            print(f"[novo universo, seed={c.seed}]")
        elif key == pg.K_r:
            c.seed = int(np.random.default_rng().integers(1, 2 ** 31 - 1))
            u.reset(c.seed)
            print(f"[big bang, seed={c.seed}]")
        elif key == pg.K_t:
            c.T_bath = min(0.5, c.T_bath * 1.25)
            print(f"[T_bath={c.T_bath:.4f}]")
        elif key == pg.K_g:
            c.T_bath = max(0.005, c.T_bath / 1.25)
            print(f"[T_bath={c.T_bath:.4f}]")
        elif key == pg.K_s:
            stamp = time.strftime("%Y%m%d-%H%M%S")
            gp = os.path.join("genomas", f"g_{stamp}.json")
            rp = os.path.join("relatorios", f"r_{stamp}.json")
            c.save(gp)
            with open(rp, "w", encoding="utf-8") as fh:
                json.dump(self.report, fh, indent=2)
            self.last_save = gp
            print(f"[salvo] {gp} + {rp}")
        elif key == pg.K_h:
            t0 = time.perf_counter()
            for _ in range(1000):
                u.step()
            self.report = self.tel.measure(u)
            print(f"[turbo] 1000 passos em {time.perf_counter()-t0:.2f}s "
                  f"-> phi={self.report['fitness_cosmos']:.4f} {self.report['diagnosis']}")
        return True


# ----------------------------------------------------------------------------
# 5. HEADLESS
# ----------------------------------------------------------------------------

def run_headless(cfg: CosmologyConfig, steps: int, every: int = 100,
                 quiet: bool = False, stop_when_edge: bool = False) -> dict:
    tel = TelemetryEngine(cfg)
    u = Universe(cfg)
    t0 = time.perf_counter()
    tel.measure(u)          # aquece JIT da telemetria
    u.step()
    jit = time.perf_counter() - t0
    if not quiet:
        print(f"[genesis] aquecimento JIT: {jit:.2f}s")
    history, best = [], None
    t_start = time.perf_counter()
    while u.step_idx < steps:
        u.step()
        if u.step_idx % every == 0:
            rep = tel.measure(u)
            history.append(rep)
            if not quiet:
                print(f"[{rep['step']:6d}] phi={rep['fitness_cosmos']:.4f} "
                      f"lig={rep['bonds']:4d} maior={rep['largest_component']:3d} "
                      f"H={rep['shannon_norm']:.2f} LZ={rep['lz_ratio']:.3f} "
                      f"MI={rep['mutual_info_bits']:.4f} NE={rep['noneq_ratio']:.3f} "
                      f"Eint={rep['mean_internal_energy']:.3f} -> {rep['diagnosis']}")
            if best is None or rep["fitness_cosmos"] > best["fitness_cosmos"]:
                best = rep
            if stop_when_edge and "BORDA" in rep["diagnosis"]:
                if not quiet:
                    print("[criterio de parada atingido]")
                break
    elapsed = time.perf_counter() - t_start
    final = history[-1] if history else tel.measure(u)
    return {
        "kind": "genesis_v1_report",
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "steps": u.step_idx, "dt": DT,
        "wall_seconds": round(elapsed, 3),
        "steps_per_second": round((u.step_idx - 1) / max(1e-9, elapsed), 1),
        "jit_seconds": round(jit, 3),
        "final": final, "best": best, "history": history,
        "config": cfg.to_dict(),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Projeto Genese - Fase 1")
    ap.add_argument("--headless", action="store_true")
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--every", type=int, default=100)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--load", type=str, default=None)
    ap.add_argument("--out", type=str, default=None)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--stop-when-edge", action="store_true")
    args = ap.parse_args()

    cfg = CosmologyConfig.load(args.load) if args.load else CosmologyConfig()
    if args.seed is not None:
        cfg.seed = int(args.seed)

    headless = args.headless or not os.environ.get("DISPLAY")
    if headless:
        rep = run_headless(cfg, args.steps, every=args.every, quiet=args.quiet,
                           stop_when_edge=args.stop_when_edge)
        f = rep["final"]
        print("\n=== RELATORIO FINAL ===")
        for k, v in f.items():
            if k in ("terms", "laws_digest"):
                continue
            print(f"  {k:26s} {v}")
        print(f"  {'steps_per_second':26s} {rep['steps_per_second']}")
        print(f"  {'wall_seconds':26s} {rep['wall_seconds']}")
        if args.out:
            os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
            with open(args.out, "w", encoding="utf-8") as fh:
                json.dump(rep, fh, indent=2)
            print(f"\nrelatorio salvo em {args.out}")
        return

    u = Universe(cfg)
    Viewer(u, TelemetryEngine(cfg)).run()


if __name__ == "__main__":
    main()
