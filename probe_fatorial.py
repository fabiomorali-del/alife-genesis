"""FATORIAL 2x2: parede (k_wall) x reator (cons_mult do lipidio=0).

POR QUE FATORIAL, E NAO "HIBRIDO":
A L22 ensinou o custo de mudar duas coisas e atribuir a uma. Um fatorial mede
os 4 cantos e SEPARA:
  efeito principal A  = media(A+) - media(A-)
  efeito principal B  = media(B+) - media(B-)
  INTERACAO AB        = (A+B+ - A+B-) - (A-B+ - A-B-)
Interacao != 0 significa que o efeito de uma peca DEPENDE da outra. E' a
definicao operacional de "hibrido": nao soma, multiplica.

Metrica: contraste normalizado de nutriente (in-out)/(in+out), com p-valor
empirico contra nulo de posicao. Sucesso = parede E reator juntos produzem
um interior que nenhum dos dois produz sozinho.
"""
import argparse
import math
import sys

import numpy as np

import genesis_v1 as G
from probe_anel_dentro import cycles
from probe_parede import mask_of
from probe_reator2 import cells_of, contrast

L = 1.0
NUL = 120


def one(seed, k_wall, reator, l0=0.045, k_bend=0.15, r_wall=0.035,
        steps=1200, beta=120.0, nnul=NUL, cons_lip=0.0):
    cfg = G.CosmologyConfig(seed=seed, form_prob=0.85, Eact=np.zeros((6, 6)),
                            Ebond=np.full((6, 6), 3.0), rbreak=0.090,
                            rbind=0.045)
    cfg.V = np.array([0, 2, 3, 2, 2, 2], dtype=np.int64)
    cfg.l0 = np.full((6, 6), l0)
    cfg._arrays()
    cfg.k_bend = k_bend
    cfg.bond_angle = math.radians(beta)
    cfg.k_wall = k_wall
    cfg.r_wall = r_wall
    if reator:
        # lipidio (sp=1) nao consome; resto com afinidade plena.
        cm = np.ones(6)
        cm[1] = cons_lip
        cfg.cons_mult = cm
    u = G.Universe(cfg)
    for _ in range(steps):
        u.step()
    bi, bj, _ = u.active_bonds()
    out = dict(lig=int(bi.size), nos=0, area=0.0, dentro=0, obs=0.0,
               p=1.0, z=0.0)
    if bi.size < 10:
        return out
    cy = cycles(u, bi, bj, cfg.N, l0)
    if not cy:
        return out
    cy.sort(key=lambda t: -t[1])
    nn, A, ef, P = cy[0]
    m_in = mask_of(u, P, cfg.N)
    nut = u.G[1::cfg.C]
    out.update(nos=int(nn), area=float(A), dentro=int(m_in.sum()))
    r = cells_of(u, cfg, m_in)
    if r is None:
        return out
    obs = contrast(nut, r[0], r[1])[0]
    c = P.mean(axis=0)
    rel = P - c
    rng = np.random.default_rng(7)
    nul = []
    for _ in range(nnul):
        Q = (rel + rng.uniform(0, L, size=2)) % L
        m = mask_of(u, Q, cfg.N)
        if m.sum() < 5:
            continue
        rr = cells_of(u, cfg, m)
        if rr is None:
            continue
        nul.append(contrast(nut, rr[0], rr[1])[0])
    nul = np.array(nul)
    if nul.size < 20:
        return out
    p = 2.0 * min((nul <= obs).mean(), (nul >= obs).mean())
    p = min(1.0, max(p, 1.0 / nul.size))
    med = float(np.median(nul))
    mad = float(np.median(np.abs(nul - med)))
    z = (obs - med) / (1.4826 * mad) if mad > 1e-9 else 0.0
    out.update(obs=float(obs), p=float(p), z=float(z))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1200)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--nnul", type=int, default=NUL)
    a = ap.parse_args()

    print("FATORIAL 2x2: parede (k_wall=4) x reator (lipidio nao consome)")
    print(f"steps={a.steps}  seeds={a.seeds}  nulos={a.nnul}")
    print(f"{'parede':>6s} {'reator':>6s} {'seed':>4s} {'lig':>5s} "
          f"{'nos':>4s} {'dentro':>6s} {'contraste':>9s} "
          f"{'z_rob':>7s} {'p':>6s}")
    cells = {}
    for kw in (0.0, 4.0):
        for rt in (False, True):
            vals = []
            for s in range(a.seeds):
                d = one(11 + s, kw, rt, steps=a.steps, nnul=a.nnul)
                vals.append(d)
                print(f"{kw:6.1f} {str(rt):>6s} {11+s:4d} {d['lig']:5d} "
                      f"{d['nos']:4d} {d['dentro']:6d} {d['obs']:+9.4f} "
                      f"{d['z']:+7.2f} {d['p']:6.3f}")
                sys.stdout.flush()
            cells[(kw, rt)] = vals
    print()
    # efeitos principais e interacao sobre o contraste medio
    def mean_of(kw, rt):
        v = [d["obs"] for d in cells[(kw, rt)] if d["nos"] > 0]
        return float(np.mean(v)) if v else 0.0

    def sig_frac(kw, rt):
        v = [d for d in cells[(kw, rt)] if d["nos"] > 0]
        return (sum(1 for d in v if d["p"] < 0.05) / len(v)) if v else 0.0

    a00, a01 = mean_of(0.0, False), mean_of(0.0, True)
    a10, a11 = mean_of(4.0, False), mean_of(4.0, True)
    print("CONTRASTE MEDIO DE NUTRIENTE (mais negativo = interior mais vazio)")
    print(f"  parede=0 reator=0 : {a00:+.4f}   sig {sig_frac(0.0,False):.2f}")
    print(f"  parede=0 reator=1 : {a01:+.4f}   sig {sig_frac(0.0,True):.2f}")
    print(f"  parede=1 reator=0 : {a10:+.4f}   sig {sig_frac(4.0,False):.2f}")
    print(f"  parede=1 reator=1 : {a11:+.4f}   sig {sig_frac(4.0,True):.2f}")
    print()
    ef_a = 0.5 * ((a10 + a11) - (a00 + a01))
    ef_b = 0.5 * ((a01 + a11) - (a00 + a10))
    inter = (a11 - a10) - (a01 - a00)
    print(f"efeito principal PAREDE  = {ef_a:+.4f}")
    print(f"efeito principal REATOR  = {ef_b:+.4f}")
    print(f"INTERACAO P x R          = {inter:+.4f}")
    print()
    if abs(inter) < 0.05:
        print("VEREDITO: sem interacao. Os mecanismos somam linearmente --")
        print("nao ha' hibrido: cada peca age sozinha e o resultado e' a soma.")
    elif inter < 0:
        print(f"VEREDITO: INTERACAO SINERGICA ({inter:+.4f}).")
        print("O reator so' esvazia o interior QUANDO ha' parede, e vice-versa.")
        print("Isto e' um mecanismo hibrido de verdade, nao uma soma de partes.")
    else:
        print(f"VEREDITO: INTERACAO ANTAGONICA ({inter:+.4f}).")
        print("Uma peca cancela a outra -- testar as duas juntas e' pior do")
        print("que testar a melhor sozinha.")


if __name__ == "__main__":
    main()
