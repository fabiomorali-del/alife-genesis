"""L53b: o f_in=0.0325 e' significativo ou ruido?

Antes de otimizar parametro, testar se o efeito existe.
Controle pareado: MESMA configuracao da L53, so' que com emissores que NAO
emitem sinal (emit_rate=0) mas estao presentes. Se f_in continuar 0.03 sem
sinal, entao o numero nao mede sinal nenhum -- mede so' a fracao de espaco
que por acaso esta' fechado.

Este e' o controle que a L53 nao teve.
"""
import argparse
import sys

import numpy as np

from probe_L43_mais_campo import run


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("SIGNIFICANCIA: o sinal preso e' efeito ou geometria?")
    print(f"steps={a.steps} seeds={a.seeds}")
    print()
    print(f"{'braco':>34s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} {'f_in':>8s} "
          f"{'sd':>7s}")

    cases = [
        ("REF sem campo nem emissor     ", 0, 2.0, True, 1.0),
        ("mudo: emissor sem emitir      ", 150, 2.0, True, 0.0),
        ("ciclo: emissor + adapt        ", 150, 2.0, True, 2.5),
    ]
    res = {}
    for nome, ne, chi, ad, em in cases:
        fis = []
        s0s, Rs, nis = [], [], []
        for s in range(a.seeds):
            d = run(9500 + s, n_emit=ne, chi=chi, adapt=ad, steps=a.steps,
                    W=a.grid, emit=em)
            if d is None:
                continue
            fis.append(d["fin"])
            s0s.append(d["sig0"])
            Rs.append(d["R"])
            nis.append(d["nint"])
        if not fis:
            print(f"{nome:>34s}  (falhou)")
            continue
        res[nome[:3]] = np.array(fis)
        print(f"{nome:>34s} {np.mean(s0s):7.4f} {np.mean(Rs):6.3f} "
              f"{np.mean(nis):5.1f} {np.mean(fis):8.4f} "
              f"{np.std(fis, ddof=1):7.4f}")
        sys.stdout.flush()

    print()
    mudo = res.get("mud")
    ciclo = res.get("cic")
    if mudo is not None and ciclo is not None:
        d = ciclo.mean() - mudo.mean()
        se = float(np.hypot(ciclo.std(ddof=1), mudo.std(ddof=1))
                   / np.sqrt(a.seeds))
        t = d / se if se > 0 else 0.0
        print(f"f_in: ciclo {ciclo.mean():.4f} vs mudo {mudo.mean():.4f}")
        print(f"  diferenca {d:+.4f}  se {se:.4f}  t={t:+.1f}")
        print()
        if abs(t) > 3.0:
            print("SIGNIFICATIVO: o sinal preso e' efeito do ciclo, nao geometria.")
        else:
            print("NAO SIGNIFICATIVO: f_in mede geometria, nao sinal.")


if __name__ == "__main__":
    main()
