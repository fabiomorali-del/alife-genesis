"""L46: chi move o lipidio? Campo SENOIDAL -- toda particula sente gradiente.

POR QUE TROQUEI O DEGRAU: um degrau so' tem gradiente NA FRONTEIRA. A maioria
dos lipidios esta' no interior, onde grad = 0. A media de F_quimio sobre eles
era ruido de fronteira (sinal invertia entre densidades). Isso e' bug de
instrumento: media um efeito que, por construcao, quase ninguem sente.

Campo senoidal  G(x) = A * (1 + cos(2*pi*x/L)):
  - periodico (nao quebra a caixa)
  - suave (gradiente bem definido em TODO ponto)
  - gx = -A*(2pi/L)*sin(2pi*x/L): toda particula sente forca
  - maximos do campo em x=0 e x=L (identicos na caixa periodica)

O que medir: o lipidio deve se ACUMULAR nos maximos do campo (chi>0 sobe o
gradiente). Metrica decisiva = amplitude do PRIMEIRO harmonico da distribuicao
de posicoes em x. Sem chi: ~0 (uniforme). Com chi: um pico em x=0.
"""
import argparse
import sys

import numpy as np

import genesis_v1 as G


def harmonic_amp(xs, L=1.0):
    """Amplitude do 1o harmonico: quanto a distribuicao se parece com cos(2pix)."""
    th = 2.0 * np.pi * xs / L
    return float(np.hypot(np.cos(th).mean(), np.sin(th).mean()))


def run(seed, chi, amp=3.0, steps=1500, W=96, H=96, n_lip=300, n_solv=300):
    c = G.CosmologyConfig(seed=seed, form_prob=0.0, W=W, H=H)
    c.pop = np.array([n_solv, n_lip, 0, 0, 0, 0], dtype=np.int64)
    c.N = int(c.pop.sum())
    c.V = np.zeros(6, dtype=np.int64)      # lipidio livre: isola o efeito
    c.l0 = np.full((6, 6), 0.040)
    c.Eact = np.zeros((6, 6))
    c.Ebond = np.full((6, 6), 4.0)
    c.rbind = 0.048
    c.rbreak = 1.0
    c._arrays()
    c.chi = chi
    c.chi_species = np.array([False, True, False, False, False, False])
    u = G.Universe(c)

    Wc, Hc, C = c.W, c.H, c.C
    ch = 0
    xs = (np.arange(Wc) + 0.5) / Wc
    profile = amp * (1.0 + np.cos(2.0 * np.pi * xs))   # 0..2A, maximo em x=0

    lip = u.sp == 1

    def set_field():
        Gm = u.G.reshape(Hc, Wc, C)
        Gm[:, :, ch] = profile[None, :]

    set_field()
    u.step()
    a0 = harmonic_amp(u.x[lip, 0])

    for _ in range(steps):
        set_field()          # reimpoe antes do step (step le o gradiente)
        u.step()

    lip = u.sp == 1
    a1 = harmonic_amp(u.x[lip, 0])
    return dict(chi=chi, a0=a0, a1=a1, amp=a1 - a0, n=int(lip.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--amp", type=float, default=3.0)
    a = ap.parse_args()

    print("chi MOVE O LIPIDIO? campo senoidal, 1o harmonico")
    print(f"A={a.amp} steps={a.steps} seeds={a.seeds} grid={a.grid}")
    print(f"{'chi':>7s} {'h0':>7s} {'h1':>7s} {'amp':>8s} {'sd':>7s} "
          f"{'t vs chi=0':>11s}")

    res = {}
    for chi in (0.0, 2.0, 10.0, 40.0):
        ds = [run(8800 + s, chi, a.amp, a.steps, a.grid) for s in range(a.seeds)]
        amps = np.array([d["amp"] for d in ds])
        res[chi] = amps
        t = 0.0
        if chi != 0.0:
            b = res[0.0]
            se = float(np.hypot(amps.std(ddof=1), b.std(ddof=1)) / np.sqrt(a.seeds))
            t = float((amps.mean() - b.mean()) / se) if se > 0 else 0.0
        print(f"{chi:7.2f} {np.mean([d['a0'] for d in ds]):7.4f} "
              f"{np.mean([d['a1'] for d in ds]):7.4f} {amps.mean():+8.4f} "
              f"{amps.std(ddof=1):7.4f} {t:+11.1f}")
        sys.stdout.flush()

    print()
    base = res[0.0]
    ok = []
    for chi in (2.0, 10.0, 40.0):
        v = res[chi]
        se = float(np.hypot(v.std(ddof=1), base.std(ddof=1)) / np.sqrt(a.seeds))
        t = float((v.mean() - base.mean()) / se) if se > 0 else 0.0
        ok.append(abs(t) > 3.0)
        print(f"chi={chi:5.1f}: amp {v.mean():+.4f} vs {base.mean():+.4f}  t={t:+.1f}  "
              f"{'MOVE' if abs(t) > 3.0 else 'NAO MOVE'}")
    print()
    print(f"conclusao: chi {'MOVE o lipidio' if any(ok) else 'NAO move'}")
    print("(acumulo nos maximos do campo = mecanismo de quimiotaxia ativo)")
    return any(ok)


if __name__ == "__main__":
    main()
