#!/usr/bin/env python3
"""Fase 2b: fecha o laco sensorial? E ele e' CAUSAL ou apenas contemporaneo?

CONTEXTO
--------
Os dois conselheiros da comissao concordaram em colocar o termo de quimiotaxia
  v_i += chi * grad(G)(x_i)
como a acao de maior razao impacto/custo. Ele ja esta implementado em
genesis_v1.py (_field_gradient + _chemotaxis), desligado por chi=0.

O PROBLEMA QUE O Z-SCORE NAO RESOLVE
------------------------------------
MI contemporanea entre sinal e velocidade pode ser ESPURIA: densidade alta
produz sinal alto E velocidade baixa ao mesmo tempo, sem que o sinal cause o
movimento. Um z-score alto contra embaralhamento nao descarta isso -- o
embaralhamento destroi a distribuicao espacial inteira, nao apenas a causalidade.

HEURISTICA NOVA: INDICE DE ANTECIPACAO CAUSAL (IAC)
---------------------------------------------------
Se o sinal realmente dirige o movimento, entao G no passado deve prever a
velocidade no futuro melhor do que G simultaneo:

    MI(tau) = I( G(t - tau) ; |v(t)| )

  - Se argmax MI(tau) esta em tau = 0  -> acoplamento CONTEMPORANEO, consistente
    com artefato de densidade (ambos respondem ao mesmo campo de forca).
  - Se argmax MI(tau) esta em tau > 0  -> o sinal PRECEDE o movimento, que e'
    a assinatura de um laco sensorial real.

IAC := tau* / tau_ref, onde tau* = argmax_tau MI(tau).
IAC > 0 = causalidade direcional detectada. IAC ~ 0 = apenas simultaneidade.

Previsao falsificavel: sem quimiotaxia (chi=0) IAC deve ser ~0 ou negativo
(ruido). Se chi>0 nao produzir IAC>0, entao adicionar o termo NAO fechou o laco
-- so aumentou um pouco a MI contemporanea, que e' o resultado fraco.

Uso:
    python3 probe_quimiotaxia.py --steps 1500
"""
import argparse
import json
import os

import numpy as np

import genesis_v1 as G

# lags em unidades de amostra (cada amostra = SAMPLE_EVERY passos)
SAMPLE_EVERY = 5
LAGS = [0, 1, 2, 3, 4, 6, 8, 12]


def mi_bits(a, b, bins=8):
    hj, _, _ = np.histogram2d(a, b, bins=bins)
    pxy = hj / max(1.0, hj.sum())
    px = pxy.sum(axis=1, keepdims=True)
    py = pxy.sum(axis=0, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where((pxy > 0) & (px * py > 0), pxy / (px * py), 1.0)
        return float(np.sum(pxy * np.log2(ratio)))


def mi_z(obs_sig, obs_speed, shuffles=30, seed=1234, bins=8):
    """MI contemporanea com z-score contra nulo embaralhado."""
    rng = np.random.default_rng(seed)
    obs = mi_bits(obs_sig, obs_speed, bins)
    nulls = np.empty(shuffles)
    s = obs_sig.copy()
    for i in range(shuffles):
        rng.shuffle(s)
        nulls[i] = mi_bits(s, obs_speed, bins)
    sd = float(nulls.std())
    z = (obs - float(nulls.mean())) / sd if sd > 1e-12 else 0.0
    return obs, float(nulls.mean()), float(z)


def lagged_mi_profile(sigs, speeds, lags=LAGS, bins=8, shuffles=150, seed=77):
    """MI( G(t-tau) ; |v(t)| ) testada contra NULO DE DESLOCAMENTO CIRCULAR.

    Dois erros corrigidos, ambos medidos:

    Erro 1 (razao de ruido): comparar MI(tau) com MI(0) por razao. Com chi=0
    MI(0)=0.00063 e MI(12)=0.00129, ambos ruido; a razao dava IAC=+1.059 --
    falsa causalidade.

    Erro 2 (z-score superpotente): com 45 amostras x 1500 particulas = 67500
    pontos, o desvio do nulo embaralhado fica minusculo e diferencas de 6e-4
    bits passam z=8. Significancia estatistica != acoplamento relevante.

    Erro 3 (confundidor de autocorrelacao): velocidade relaxa com gamma=0.6
    (memoria ~1.7 passos) e o campo varia devagar. Entao |v(t)| correlaciona
    com G(t-tau) para TODO tau, sem causalidade nenhuma.

    Solucao: o nulo e' um DESLOCAMENTO CIRCULAR da serie temporal de G. Isso
    preserva o espectro (autocorrelacao de G) e a marginal, mas destroi o
    alinhamento temporal especifico. Acoplamento real = MI(tau) acima da
    distribuicao dos deslocamentos. Este e' o teste padrao de causalidade de
    Granger por surrogate.
    """
    T = len(sigs)
    rng = np.random.default_rng(seed)
    out = {}
    # empilha uma vez por lag
    for tau in lags:
        if tau >= T - 2:
            continue
        a = np.concatenate([sigs[t - tau] for t in range(tau, T)])
        b = np.concatenate([speeds[t] for t in range(tau, T)])
        obs = mi_bits(a, b, bins)
        # nulo: desloca a serie de G inteira em offsets circulares grandes,
        # preservando a ordem temporal interna (autocorrelacao intacta)
        nulls = np.empty(shuffles)
        min_shift = max(3, T // 6)
        for i in range(shuffles):
            shift = int(rng.integers(min_shift, T - min_shift))
            shifted = sigs[shift:] + sigs[:shift]
            a_s = np.concatenate([shifted[t - tau] for t in range(tau, T)])
            nulls[i] = mi_bits(a_s, b, bins)
        mu = float(nulls.mean())
        sd = float(nulls.std())
        z = (obs - mu) / sd if sd > 1e-12 else 0.0
        out[tau] = dict(mi=obs, z=float(z), null_mean=mu, null_sd=sd,
                        excess=float(obs - mu))
    return out


def run(cfg, steps, burn=600, nsamples=45, verbose=True):
    u = G.Universe(cfg)
    for _ in range(burn):
        u.step()
    sigs, speeds = [], []
    for s in range(nsamples * SAMPLE_EVERY):
        u.step()
        if s % SAMPLE_EVERY == 0:
            sig = np.empty(cfg.N)
            G._sample_field(u.G, cfg.W, cfg.H, cfg.C, u.x, cfg.L, sig)
            sigs.append(sig)
            speeds.append(np.sqrt(np.sum(u.v * u.v, axis=1)))
    prof = lagged_mi_profile(sigs, speeds)
    # so' lags significativos podem disputar o argmax: sem isso, ruido vence
    MIN_EXCESS = 0.002      # bits: abaixo disso nao e' acoplamento, e' ruido
    sig_lags = {t: v for t, v in prof.items()
                if v["z"] >= 3.0 and v["excess"] >= MIN_EXCESS}
    if sig_lags:
        tau_star = max(sig_lags, key=lambda t: sig_lags[t]["mi"])
        causal = tau_star > 0
    else:
        tau_star = 0
        causal = False
    mi0 = prof.get(0, {}).get("mi", 0.0)
    z0 = prof.get(0, {}).get("z", 0.0)
    best = prof.get(tau_star, {}).get("mi", 0.0)
    zb = prof.get(tau_star, {}).get("z", 0.0)
    # IAC: ganho relativo do melhor lag significativo sobre o lag 0, so' se o
    # lag 0 for ele mesmo significativo (senao e' ruido dividindo ruido)
    iac = (best - mi0) / max(1e-9, abs(mi0)) if (z0 >= 3.0 and causal) else 0.0
    allsig = np.concatenate(sigs)
    allspd = np.concatenate(speeds)
    obs, null, z = mi_z(allsig, allspd)
    rep = G.TelemetryEngine(cfg).measure(u)
    if verbose:
        print(f"    tau*={tau_star} (z={zb:+.1f})  MI(0)={mi0:.5f} "
              f"(z={z0:+.1f})  MI(tau*)={best:.5f}  IAC={iac:+.3f}")
        print("    perfil z: " + "  ".join(
            f"t{t}={v['z']:+.1f}" for t, v in sorted(prof.items())))
        print("    perfil excesso(bits): " + " ".join(
            f"t{t}={v['excess']:+.5f}" for t, v in sorted(prof.items())))
    return dict(tau_star=tau_star, mi0=mi0, mi_best=best, iac=iac, z=z,
                z0=z0, zb=zb, causal=bool(causal),
                n_sig_lags=len(sig_lags),
                profile={str(k): v["mi"] for k, v in prof.items()},
                profile_z={str(k): v["z"] for k, v in prof.items()},
                profile_excess={str(k): v["excess"] for k, v in prof.items()},
                bonds=rep["bonds"], largest=rep["largest_component"],
                cp=rep["clustering_cv"], diag=rep["diagnosis"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--chi-list", type=str,
                    default="0,0.3,1.0,3.0,10.0,30.0")
    args = ap.parse_args()
    os.makedirs("relatorios", exist_ok=True)
    chis = [float(x) for x in args.chi_list.split(",")]

    print("=" * 78)
    print("QUIMIOTAXIA: o laco sensorial fecha? E ele e' CAUSAL?")
    print("=" * 78)
    print("IAC>0 = sinal precede movimento (causal). IAC~0 = so' simultaneidade.")

    rows = []
    for chi in chis:
        cfg = G.CosmologyConfig()
        cfg.seed = args.seed
        cfg.chi = chi
        print(f"\n[chi={chi}]")
        r = run(cfg, args.steps)
        r["chi"] = chi
        rows.append(r)
        print(f"    estruturas: lig={r['bonds']} maior={r['largest']} "
              f"cv={r['cp']:.2f}  [{r['diag']}]")

    print("\n" + "=" * 78)
    print("RESUMO")
    print("=" * 78)
    print(f"{'chi':>6s} {'exc(0)':>9s} {'tau*':>5s} {'z(t*)':>7s} {'exc(t*)':>9s} "
          f"{'IAC':>7s} {'lig':>5s} {'maior':>6s}")
    for r in rows:
        e0 = r["profile_excess"].get("0", 0.0)
        et = r["profile_excess"].get(str(r["tau_star"]), 0.0)
        print(f"{r['chi']:6.1f} {e0:+9.5f} {r['tau_star']:5d} "
              f"{r['zb']:+7.1f} {et:+9.5f} {r['iac']:+7.3f} "
              f"{r['bonds']:5d} {r['largest']:6d}")

    base = rows[0]
    causal = [r for r in rows[1:] if r["causal"] and r["iac"] > 0.15]
    zs = [r for r in rows[1:] if r["z0"] >= 3.0]
    print(f"\nbaseline chi=0: z(0)={base['z0']:+.2f} tau*={base['tau_star']} "
          f"IAC={base['iac']:+.3f} lags_sig={base['n_sig_lags']}")
    if causal:
        best = max(causal, key=lambda r: r["iac"])
        print(f"LACO CAUSAL DETECTADO em chi={best['chi']}: IAC={best['iac']:+.3f} "
              f"(tau*={best['tau_star']} amostras = "
              f"{best['tau_star']*SAMPLE_EVERY} passos), z(t*)={best['zb']:+.1f}")
    elif zs:
        best = max(zs, key=lambda r: r["z0"])
        print(f"SEM causalidade direcional, mas acoplamento CONTEMPORANEO "
              f"significativo em chi={best['chi']} (z(0)={best['z0']:+.1f}). "
              f"tau*=0 => sinal e velocidade respondem juntos; nao prova que o "
              f"sinal DIRIGE o movimento.")
    else:
        print("QUIMIOTAXIA NAO FECHOU O LACO: nenhum chi deu z>=3 em lag algum")

    json.dump(rows, open("relatorios/quimiotaxia.json", "w"), indent=2)
    print("\nsalvo em relatorios/quimiotaxia.json")


if __name__ == "__main__":
    main()
