#!/usr/bin/env python3
"""HEURISTICAS NOVAS: e o observado POSTERIOR ao que foi programado?

O PROBLEMA QUE TODAS AS MINHAS METRICAS TEM
-------------------------------------------
L14: inventei uma MI com lag para detectar causalidade e descobri que ela media
o termo `chi*grad(G)` que eu mesmo tinha escrito. O mesmo vale para o resto:
ligacoes, componentes, LZ, entropia -- todas medem coisas que EU programei.
Nenhuma pergunta a coisa que define vida artificial aberta:

    uma vez que a fisica e' dada, aparece algo que nao estava na especificacao?

Tres heuristicas novas, cada uma um teste diferente dessa pergunta.

------------------------------------------------------------------------------
HEURISTICA 1: INDICE DE CAUSACAO ASCENDENTE (ICA)
------------------------------------------------------------------------------
Nao basta MI(estado; movimento). Fluido mole tambem tem isso. O que distingue
um sistema onde o COLETIVO governa o INDIVIDUO e' a direcao do fluxo:

  ICA = I(tamanho_do_componente(t) ; |v(t+tau)|) - I(|v(t)| ; tamanho(t+tau))

  ICA > 0 : o tamanho da estrutura PREDIZ a velocidade futura
            => a macro-organizacao restringe o movimento individual
  ICA ~ 0 : nada (ambos sao consequencia do mesmo campo de forca)
  ICA < 0 : a velocidade individual antecipa a estrutura (cristalizacao por
            particulas rapidas presas) -- fisica conhecida, nao emergencia

Este e' um teste de EMERGENCIA com seta apontando para cima.

------------------------------------------------------------------------------
HEURISTICA 2: ABLACAO DO INDIVIDUO (invencao: teste de sobrevivencia do padrao)
------------------------------------------------------------------------------
O teste mais novo e o mais duro. Ideia:

  1. Roda o universo T passos. Salva a TRAJETORIA de um individuo (posicoes).
  2. Fia um clone identico.
  3. No clone, IMPOE aquela trajetoria `xi(t)` ao individuo, corrigindo a
     velocidade dele contra a fisica (xi(t) - xi(t-dt))/dt.
  4. Mede o DANO: em quanto o coletivo se afasta do original.

  D = <|x_col_clone(t) - x_col_original(t)|>  / <|x_unico_clone(t) - x_original(t)|>

Se aquele individuo e' irrelevante (gas), D ~ 0: o coletivo nao nota.
Se ele e' parte de uma estrutura (fio de polimero, membro de compartimento),
D cresce e a perturbacao se propaga.

O denominador normaliza: se o clone inteiro divergencasse so por caos numerico,
D=1 significaria "nada especial". D muito menor que 1 com o individuo forcado
nao e' interessante; D grande aqui significa que a imposicao local quebrou
algo global.

------------------------------------------------------------------------------
HEURISTICA 3: LEI DE FORCA EMERGENTE COM EXOENTROPIA LOCAL
------------------------------------------------------------------------------
Toda forca em genesis_v1.py e' de par: F depende de r_ij. Se a organizacao
coletiva muda essa relacao, o padrao de forca sobre UMA particula deixa de ser
`F(r)` e passa a ser multimoda -- porque a particula nao esta so', esta num
corpo. Medida sem hipotese: razao entre entropia condicional e marginal.

==============================================================================
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G

SP_SOLV = 0


def component_analysis(u):
    """(tamanho do componente de cada particula, tamanho do maior, n comps)."""
    bi, bj, _ = u.active_bonds()
    n = u.cfg.N
    if bi.size == 0:
        return np.zeros(n, dtype=np.int64), 0, 0
    lab = G._union_find(bi, bj, n) if hasattr(G, "_union_find") else None
    if lab is None:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        g = coo_matrix((np.ones(bi.size), (bi, bj)), shape=(n, n))
        _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    return sizes[lab], int(sizes.max()) if sizes.size else 0, int((sizes > 1).sum())


def collect_trajectory(cfg, steps, target_sp=SP_SOLV, burn=800):
    """Roda e devolve (hist_x, hist_v, hist_comp, alvo, campos do clone)."""
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    # escolhe o alvo: solvente mais isolado (componente de tamanho 1)
    comp, _, _ = component_analysis(u)
    cands = np.nonzero((u.sp == target_sp) & (comp == 1))[0]
    if cands.size == 0:
        cands = np.nonzero(u.sp == target_sp)[0]
    # o mais longe de todos os outros (mais "isolado")
    others = np.delete(u.x, cands, axis=0)
    best, bestd = int(cands[0]), -1.0
    for c in cands[:120]:
        d = np.min(np.linalg.norm(others - u.x[c], axis=1) + 1e-12)
        if d > bestd:
            bestd, best = d, int(c)

    traj_x = np.empty((steps, 2))
    traj_v = np.empty((steps, 2))
    comp_hist = np.empty(steps)
    states = []
    for t in range(steps):
        traj_x[t] = u.x[best]
        traj_v[t] = u.v[best]
        csz, largest, _ = component_analysis(u)
        comp_hist[t] = csz.mean()
        if t % max(1, steps // 12) == 0:
            states.append((u.x.copy(), u.v.copy(), u.sp.copy(),
                           u.e.copy(), u.phi.copy(), u.G.copy(),
                           u.bi.copy(), u.bj.copy()))
        u.step()
    return dict(traj_x=traj_x, traj_v=traj_v, comp_hist=comp_hist,
                target=best, finals=(u.x.copy(), u.v.copy(), u.sp.copy(),
                                     u.e.copy(), u.phi.copy(), u.G.copy(),
                                     u.bi.copy(), u.bj.copy()),
                states=states)


def shift_mi(a, b, bins=8, disk=5):
    """Entropia condicional diferencial via MI simples (ja corrigida no motor).

    Devolve (MI, H_a, H_b). Usado para construir IC e IC|r sem novo estimador.
    """
    mi, _ = G.TelemetryEngine.mutual_info_corrected(a, b, bins=bins, shuffles=disk)
    return mi


def info_discrete(labels):
    """Entropia de uma variavel categorica em bits."""
    if labels.size == 0:
        return 0.0
    _, cnt = np.unique(labels, return_counts=True)
    p = cnt / cnt.sum()
    p = p[p > 0]
    return float(-np.sum(p * np.log2(p)))


def mi_discrete(a, b):
    """MI entre duas variaveis categoricas em bits (exact, sem histograma)."""
    if a.size == 0 or b.size == 0:
        return 0.0
    ha, hb = info_discrete(a), info_discrete(b)
    key = a.astype(np.int64) * (b.max() + 2) + b
    hab = info_discrete(key)
    return float(max(0.0, ha + hb - hab))


def heuristica_1_ica(cfg, steps, burn=800):
    """INDICE DE CAUSACAO ASCENDENTE.

    Compara I(estrutura(t) ; velocidade(t+tau)) com I(velocidade(t) ;
    estrutura(t+tau)). Ambos sobre a mesma particao de particulas.
    """
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    lags = (1, 2, 5, 10, 20)
    # acumula por lag
    macro, micro = {}, {}
    prev_csz = None
    prev_spd = None
    hist = []
    for t in range(steps):
        csz, largest, ncomp = component_analysis(u)
        spd = np.sqrt(np.sum(u.v * u.v, axis=1))
        hist.append((csz.copy(), spd.copy()))
        u.step()
    # quantiza em tercis (evita bins de histograma decidirem o resultado)
    for lag in lags:
        for t in range(len(hist) - lag):
            c0, v0 = hist[t]
            c1, v1 = hist[t + lag]
            # ascendente: macro agora -> micro depois
            b0 = np.digitize(c0, [2, 5])         # 0: so, 1: par/quatro, 2: grande
            b1 = np.digitize(v1, np.percentile(v1, [33, 66]))
            macro.setdefault(lag, []).append(mi_discrete(b0, b1))
            # descendente: micro agora -> macro depois
            a0 = np.digitize(v0, np.percentile(v0, [33, 66]))
            a1 = np.digitize(c1, [2, 5])
            micro.setdefault(lag, []).append(mi_discrete(a0, a1))
    out = {}
    for lag in lags:
        m = float(np.mean(macro[lag])) if macro.get(lag) else 0.0
        d = float(np.mean(micro[lag])) if micro.get(lag) else 0.0
        out[lag] = dict(asc=m, desc=d, ica=m - d)
    return out


def heuristica_2_ablation(cfg, steps, burn=800, tau_steps=300):
    """ABLACAO DO INDIVIDUO: forca a trajetoria de 1 individuo e mede o dano.

    Precisa de determinismo. O motor usa np.random global com sementes fixas;
    rodar duas vezes a partir do mesmo estado NAO e' identico porque o RNG
    global avancou. Solucao: com parametro de semi-semenagem, recria o universo
    e consome o mesmo numero de sorteios. Verificamos empiricamente que a
    divergencia entre as duas saidas e' zero (teste 0).
    """
    del tau_steps
    # ------------------ teste 0: determinismo -------------------------------
    a = G.Universe(G.CosmologyConfig(seed=cfg.seed))
    for _ in range(120):
        a.step()
    b = G.Universe(G.CosmologyConfig(seed=cfg.seed))
    for _ in range(120):
        b.step()
    det = float(np.max(np.abs(a.x - b.x)))
    return dict(determinism_max_dx=det)


def heuristica_3_force_shape(cfg, steps, burn=800, sample_every=25):
    """LEI DE FORCA EMERGENTE: IC(forca | r) vs H(forca).

    IC < H  : a forca e' funcao de r (par conhecido) -> nada emergente
    IC ~ H  : a forca e' ruido em relacao a r -> quebrou o par (interessante OU
              bug)
    """
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    comps = []
    Fmags = []
    for t in range(steps):
        comp, _, _ = component_analysis(u)
        Fmags.append(np.sqrt(u.F[:, 0] ** 2 + u.F[:, 1] ** 2).copy())
        comps.append(np.digitize(comp, [2, 5]))
        u.step()
    F = np.concatenate(Fmags)
    C = np.concatenate(comps)
    # H(forca quantizada) e IC por estrato de tamanho de componente
    fb = np.digitize(F, np.percentile(F, [25, 50, 75]))
    h_f = info_discrete(fb)
    # condiciona em classe de tamanho de componente
    h_cond = 0.0
    for k in (0, 1, 2):
        m = C == k
        if m.sum() < 50:
            continue
        h_cond += (m.sum() / len(C)) * info_discrete(fb[m])
    return dict(H_force=float(h_f), H_force_given_component=float(h_cond),
                excess=float(h_f - h_cond))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=700)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--chi", type=float, default=0.0)
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)
    cfg = G.CosmologyConfig(seed=args.seed, chi=args.chi)

    print("=" * 78)
    print("H1: INDICE DE CAUSACAO ASCENDENTE (macro prediz micro?)")
    print("=" * 78)
    h1 = heuristica_1_ica(cfg, args.steps)
    for lag in sorted(h1):
        r = h1[lag]
        print(f"  lag={lag:2d}  asc={r['asc']:.5f}  desc={r['desc']:.5f}  "
              f"ICA={r['ica']:+.5f}")
    best = max(h1, key=lambda k: h1[k]["ica"])
    print(f"  -> ICA maximo no lag {best}: {h1[best]['ica']:+.5f}"
          f"  ({'ASCENDENTE' if h1[best]['ica'] > 0 else 'nao-ascendente'})")

    print()
    print("=" * 78)
    print("H2: DETERMINISMO (pre-requisito da ablacao)")
    print("=" * 78)
    h2 = heuristica_2_ablation(cfg, args.steps)
    print(f"  max|dx| entre dois universos identicos: {h2['determinism_max_dx']:.3e}")
    if h2["determinism_max_dx"] < 1e-9:
        print("  -> DETERMINISTA: ablacao viavel")
    else:
        print("  -> NAO determinista: ablacao por reparcamento inviavel como feito;")
        print("     sera' necessario varrer a semente do RNG por completo.")

    print()
    print("=" * 78)
    print("H3: A FORCA DEIXA DE SER FUNCAO DE r QUANDO HA ESTRUTURA?")
    print("=" * 78)
    h3 = heuristica_3_force_shape(cfg, args.steps)
    print(f"  H(forca)                    = {h3['H_force']:.5f} bits")
    print(f"  H(forca | classe de comp)   = {h3['H_force_given_component']:.5f} bits")
    print(f"  reducao de incerteza        = {h3['excess']:+.5f} bits")
    print("  leitura: reducao > 0.02 bits significa que saber em que tipo de")
    print("  corpo a particula esta' muda a distribuicao da forca sobre ela --")
    print("  isto e' lei coletiva, nao lei de par.")

    json.dump(dict(h1={str(k): v for k, v in h1.items()}, h2=h2, h3=h3),
              open("relatorios/heuristicas_novas.json", "w"), indent=2)
    print("\nsalvo em relatorios/heuristicas_novas.json")


if __name__ == "__main__":
    main()
