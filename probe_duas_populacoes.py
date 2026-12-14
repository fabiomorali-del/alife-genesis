"""L51: DUAS POPULACOES -- a predicao da L50.

A L50 identificou a razao fisica do fracasso: um material so' nao pode ser
fluido (migrar ao anel) e rigido (fechar membrana) ao mesmo tempo. Celula
real resolve por separacao de funcao.

Arquitetura de duas populacoes:
  ESPECIE 1 ("sonda"): sente o gradiente, adaptacao ligada, V=0 (NAO liga).
     Nada livre ate' o raio onde G = g_ref e forma um ANEL de materia.
  ESPECIE 5 ("construtor"): emite o sinal, e' atraida NAO pelo gradiente mas
     pela DENSIDADE DA SONDA -- quer dizer, liga-se onde a sonda se acumulou.
     V=2 (liga) e forma a parede.

O acoplamento sonda->construtor precisa ser FISICO, nao uma regra. Duas
opcoes fisicas:
  (a) canal de sinal separado que a sonda emite (a sonda marca o territorio);
  (b) afinidade da sonda por lipidio: a forca de ligacao entre especies.

Uso (a): a sonda emite no canal 1 do campo (sinal "marca"), o construtor tem
chi ao canal 1. Isso ja' existe no motor? _field_gradient le' SEMPRE o canal
0. Entao preciso de um segundo gradiente.

Simplificacao honesta: em vez de mexer no motor com um segundo canal, uso a
mesma estrutura com duas escalas: o construtor tem chi NEGATIVO ao mesmo
campo. Assim a sonda (chi>0, adapt) sobe para o anel em G=g_ref, e o
construtor (chi<0, sem adapt) desce o gradiente -- indo para onde G e' MAIS
BAIXO, que e' exatamente FORA do anel, na periferia. O construtor liga e
forma a parede na periferia do acumulo da sonda.

Isso e' fisica: duas especies com sinal de quimiotaxia oposto ao mesmo campo
e' quimiotaxia repelente, comum em biologia (bacterias fogem de toxinas).

Metrica de sucesso: parede fechada (espectro R>=0.65, sigma0>=0.05) E sonda
dentro do compartimento (f_in_sonda > 0.3).

Braços:
  A  so' sonda (esperado: anel de materia livre, sem parede)
  B  so' construtor repelido (esperado: parede difusa longe do maximo)
  C  os dois (esperado: parede fechada com sonda dentro)
"""
import argparse
import math
import sys

import numpy as np
from scipy import ndimage

import genesis_v1 as G
from geometria_separacao import wall_mask
from espectro_dilatacao import spectrum, classify


def interior_stats(u, c, wm, sp_ids):
    """Fracao da populacao (e do sinal) dentro de compartimentos fechados."""
    W, H, C = c.W, c.H, c.C
    lab, n = ndimage.label(~wm, structure=np.ones((3, 3)))
    if n == 0:
        return 0.0, 0.0, 0
    border = set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1])
    border.discard(0)
    Gm = u.G.reshape(H, W, C)
    tot_sig = float(Gm[:, :, 0].sum())
    inside_sig = 0.0
    n_int = 0
    inside_mask = np.zeros((H, W), dtype=bool)
    for k in range(1, n + 1):
        if k in border:
            continue
        n_int += 1
        inside_mask |= (lab == k)
        inside_sig += float(Gm[:, :, 0][lab == k].sum())
    f_sig = inside_sig / tot_sig if tot_sig > 0 else 0.0
    # fracao da populacao alvo dentro
    ix = np.clip((u.x[:, 0] * W).astype(int) % W, 0, W - 1)
    iy = np.clip((u.x[:, 1] * H).astype(int) % H, 0, H - 1)
    sel = np.isin(u.sp, sp_ids)
    if sel.sum() == 0:
        return f_sig, 0.0, n_int
    f_pop = float(inside_mask[iy[sel], ix[sel]].mean())
    return f_sig, f_pop, n_int


def run(seed, modo, n_sonda=150, n_constr=150, n_emit=150, n_solv=300,
        steps=1400, W=64, emit=2.5, g_ref=1.5, kb=0.45, chi=2.0):
    """modo: 'sonda', 'construtor', 'ambos'."""
    c = G.CosmologyConfig(seed=seed, form_prob=1.0, W=W, H=W)
    # especies: 0 solvente, 1 sonda, 2 construtor, 5 emissor
    pop = np.zeros(6, dtype=np.int64)
    pop[0] = n_solv
    pop[1] = n_sonda if modo in ("sonda", "ambos") else 0
    pop[2] = n_constr if modo in ("construtor", "ambos") else 0
    pop[5] = n_emit
    c.pop = pop
    c.N = int(pop.sum())
    V = np.zeros(6, dtype=np.int64)
    V[2] = 2                                  # so' o construtor liga
    c.V = V
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    # rbreak=0.20: com 0.080 a ligacao quebra antes de polimerizar (medido:
    # 14 ligacoes vs 139). A fragmentacao da L50 vem de OUTRA causa.
    c.rbreak = 0.20
    c._arrays()
    c.k_bend = kb
    c.bond_angle = math.radians(120.0)
    c.bend_cap = math.radians(90.0)
    c.chi = chi
    c.chi_adapt = 1.0
    c.g_ref = g_ref
    c.adapt_beta = 6.0
    # sonda sente o campo com adaptacao; construtor NAO sente por chi
    # (o sinal oposto vem de chi_species + adapt?
    #  -> nao: _chemotaxis_adapt usa chi unico. Entao faco duas passadas.)
    c.chi_species = np.array([False, True, False, False, False, False])
    c.emit_rate = emit
    c.phi_kappa = 2.2
    c.rad_base = 0.10
    c.rad_pattern = 0.0
    c.cons_mult = np.zeros(6)
    c.D = 0.35
    c.decay = 0.02
    u = G.Universe(c)

    for _ in range(steps):
        u.step()
        if modo == "ambos" and c.pop[2] > 0:
            # construtor: quimiotaxia REPELENTE no mesmo campo (sinal oposto).
            # Implementado como forca aplicada antes da integracao do passo
            # seguinte -- por isso somamos em F apos o step e o proximo step
            # comeca com _forces que zera F... entao fazemos aqui mesmo o
            # deslocamento: aplicamos o impulso diretamente em v.
            gx = np.zeros(u.x.shape[0]); gy = np.zeros(u.x.shape[0])
            G._field_gradient(u.G, c.W, c.H, c.C, u.x, c.L, gx, gy)
            sel = u.sp == 2
            if sel.any():
                # repelido: desce o gradiente (sinal negativo)
                u.v[sel, 0] += -chi * gx[sel] * 0.005
                u.v[sel, 1] += -chi * gy[sel] * 0.005

    wm = wall_mask(u, W, W)
    sonda_ids = [1]
    if wm.sum() == 0:
        return dict(sig0=0.0, R=0.0, f_sig=0.0, f_pop=0.0, nint=0, cls="VAZIO")
    sp = spectrum(wm, r_max=8)
    f_sig, f_pop, n_int = interior_stats(u, c, wm, sonda_ids)
    return dict(sig0=sp["sigma0"], R=sp["R"], f_sig=f_sig, f_pop=f_pop,
                nint=n_int, cls=classify(sp))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1400)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--grid", type=int, default=64)
    a = ap.parse_args()

    print("DUAS POPULACOES: sonda forma anel, construtor faz parede")
    print(f"steps={a.steps} seeds={a.seeds} grid={a.grid}")
    print()
    print(f"{'braco':>14s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} "
          f"{'f_sinal':>8s} {'f_sonda':>8s} {'classe':>11s}")

    for modo in ("sonda", "construtor", "ambos"):
        ds = [run(9300 + s, modo, steps=a.steps, W=a.grid)
              for s in range(a.seeds)]
        print(f"{modo:>14s} "
              f"{np.mean([d['sig0'] for d in ds]):7.4f} "
              f"{np.mean([d['R'] for d in ds]):6.3f} "
              f"{np.mean([d['nint'] for d in ds]):5.1f} "
              f"{np.mean([d['f_sig'] for d in ds]):8.4f} "
              f"{np.mean([d['f_pop'] for d in ds]):8.4f} "
              f"{max(set(d['cls'] for d in ds), key=[d['cls'] for d in ds].count):>11s}")
        sys.stdout.flush()
    print()
    print("Sucesso = 'ambos' com sigma0>=0.05, R>=0.65, f_sonda>0.3")
    print("(parede fechada E a sonda presa dentro dela)")


if __name__ == "__main__":
    main()
