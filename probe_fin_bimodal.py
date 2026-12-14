"""L53c: f_in e' bimodal? Média engana.

L53b deu ciclo 0.0250 +- 0.0277 (n=6, t=+2.2). sd praticamente igual a media
e' a assinatura de distribuicao BIMODAL: algumas seeds dao f_in~0.08, outras
dao 0.0000. Se for isso, a media e' a estatistica errada -- o fenomeno e' de
BISTABILIDADE, e o que precisa ser explicado e' qual seed trava e qual nao.

Este script imprime f_in por seed e classifica cada uma em TRAVOU/NAO TRAVOU,
depois correlaciona com metricas estruturais (Nint, ncomp, sigma0) para achar
o que determina o travamento.
"""
import argparse
import sys

import numpy as np

from probe_L43_mais_campo import run


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--seeds", type=int, default=12)
    ap.add_argument("--grid", type=int, default=96)
    a = ap.parse_args()

    print("f_in SEED POR SEED -- bimodalidade ou ruido?")
    print(f"steps={a.steps} seeds={a.seeds} grid={a.grid}")
    print()
    print(f"{'seed':>5s} {'lig':>5s} {'sig0':>7s} {'R':>6s} {'Nint':>5s} "
          f"{'f_in':>8s}  {'estado':>9s}")

    fin, nint, s0 = [], [], []
    for s in range(a.seeds):
        d = run(9500 + s, n_emit=150, chi=2.0, adapt=True, steps=a.steps,
                W=a.grid, emit=2.5)
        if d is None:
            print(f"{9500+s:5d}  (falhou)")
            continue
        fin.append(d["fin"])
        nint.append(d["nint"])
        s0.append(d["sig0"])
        est = "TRAVOU" if d["fin"] > 0.01 else "vazou"
        print(f"{9500+s:5d} {d['lig']:5d} {d['sig0']:7.4f} {d['R']:6.3f} "
              f"{d['nint']:5.1f} {d['fin']:8.4f}  {est:>9s}")
        sys.stdout.flush()

    fin = np.array(fin)
    print()
    trav = fin > 0.01
    print(f"TRAVOU em {trav.sum()}/{len(fin)} seeds "
          f"({100.0*trav.mean():.0f}%)")
    if trav.sum() > 0 and (~trav).sum() > 0:
        print(f"  travadas:  f_in {fin[trav].mean():.4f} +- "
              f"{fin[trav].std(ddof=1):.4f}  Nint "
              f"{np.mean(np.array(nint)[trav]):.1f}")
        print(f"  vazadas:   f_in {fin[~trav].mean():.4f} +- "
              f"{fin[~trav].std(ddof=1):.4f}  Nint "
              f"{np.mean(np.array(nint)[~trav]):.1f}")
        # o que separa as duas?
        s0a, s0b = np.array(s0)[trav], np.array(s0)[~trav]
        print(f"  sig0 travadas {s0a.mean():.4f} vs vazadas {s0b.mean():.4f}"
              f"  (dif {s0a.mean()-s0b.mean():+.4f})")
        print()
        print("Se sig0 das travadas for MAIOR, entao travar exige membrana")
        print("intacta -- a bimodalidade seria fragilidade mecanica, nao")
        print("ausencia de mecanismo.")
    else:
        print(f"  f_in {fin.mean():.4f} +- {fin.std(ddof=1):.4f} "
              f"(unimodal)")


if __name__ == "__main__":
    main()
