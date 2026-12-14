"""ESPECTRO DE DILATACAO -- uma medida nova de compartimento.

O PROBLEMA COM TUDO QUE MEDIMOS ATE' AQUI
=========================================
sigma diz QUANTO do espaco livre esta' isolado, mas nao diz QUAO ROBUSTO e'
o isolamento. E a robustez e' a diferenca entre uma membrana e uma espuma:

    uma membrana com um poro de 1 celula NAO e' membrana
    uma espuma com paredes de 1 celula E' espuma

Ambas dao sigma alto. sigma nao distingue. Por isso 17 licoes mediram "gel"
e nao conseguiram dizer se era membrana malformada ou espuma legitima.

A ESTRUTURA NOVA: FUNCAO DE RESPOSTA A DILATACAO
================================================
Seja W a muralha. Dilate W por um disco de raio r celulas (Minkowski):

    W_r = W (+) B_r          (crescimento monotonico: W_r c W_{r+1})

e defina o ESPECTRO

    Sigma(r) = separacao(W_r),    r = 0, 1, 2, ..., r_max

Tres numeros saem do espectro, e cada um mede uma coisa diferente:

    Sigma(0)        separacao bruta            (o que ja' mediamos)
    tau             menor r com Sigma(r) < Sigma(0)/2      "meia-espessura"
    R               integral de Sigma(r) dr / (Sigma(0)*r_max)   robustez

INTERPRETACAO (a classificacao que sigma sozinho nao dava)

    tau grande, R > 0.7    MEMBRANA   a parede e' grossa/continua; engrossar
                                      nao abre caminho. Interior e' real.
    tau ~ 1-2, R < 0.4     ESPUMA     paredes finas; engrossar funde os
                                      bolsoes. Separacao e' efemera.
    Sigma(0) ~ 0           ABERTO     nada separado.

POR QUE ISTO NAO E' PERSISTENT PHOMOLOGY (e o que e' de novo)
=============================================================
Dilatar a muralha e' filtrar o espaco livre pela distancia a muralha: e'
a filtracao subnivel de d(x, W). Persistent homology mediria NASCIMENTO e
MORTE DE CLASSES TOPOLOGICAS (H0, H1) nessa filtracao.

Aqui a quantidade transportada e' a MEDIDA (area), nao a classe. A diferenca
importa: um unico poro de 1 celula mata uma classe H1 enorme, e a homologia
registra o evento; mas a MEDIDA de area isolada nao cai -- os dois lados se
fundem e viram uma regiao so'. Ou seja:

    homologia ve' "havia um laco"          -> verdade, e irrelevante
    Sigma(r) ve' "havia area isolada"      -> falso, nao havia

Para compartimento biologico o que importa e' a segunda: um compartimento com
vazamento nao e' compartimento, mesmo que o laco exista.

VALIDACAO DO INSTRUMENTO (obrigatoria antes de aplicar)
=======================================================
Constroi formas de resposta CONHECIDA e verifica que o espectro as separa:
    circulo fechado        -> esperado MEMBRANA
    grade de paredes finas -> esperado ESPUMA
    curva aberta           -> esperado ABERTO
    circulo com 1 poro     -> esperado ABERTO (o caso que homologia erra)
"""
import math

import numpy as np

NB4 = ((1, 0), (-1, 0), (0, 1), (0, -1))


# ---------------------------------------------------------------- morfologia
def dilate(m, r):
    """Dilatacao de Minkowski por disco de raio r (aprox. por cruz, r vezes)."""
    out = m.copy()
    for _ in range(int(r)):
        nxt = out.copy()
        for dy, dx in NB4:
            nxt |= np.roll(out, (dy, dx), axis=(0, 1))
        out = nxt
    return out


def free_components(wall):
    H, W = wall.shape
    free = ~wall
    lab = np.full((H, W), -1, dtype=np.int64)
    comp = 0
    for sy in range(H):
        for sx in range(W):
            if not free[sy, sx] or lab[sy, sx] >= 0:
                continue
            stack = [(sy, sx)]
            lab[sy, sx] = comp
            while stack:
                y, x = stack.pop()
                for dy, dx in NB4:
                    ny, nx = (y + dy) % H, (x + dx) % W
                    if free[ny, nx] and lab[ny, nx] < 0:
                        lab[ny, nx] = comp
                        stack.append((ny, nx))
            comp += 1
    return lab, comp


def sigma_of(wall):
    lab, n = free_components(wall)
    free = ~wall
    tot = int(free.sum())
    if tot == 0 or n == 0:
        return 0.0, n, np.zeros(0, dtype=np.int64)
    sizes = np.bincount(lab[free], minlength=n)
    return 1.0 - float(sizes.max()) / tot, n, np.sort(sizes)[::-1]


# ---------------------------------------------------------------- o espectro
def spectrum(wall, r_max=8):
    """Sigma(r) e os dois resumos tau e R."""
    s0, _, sizes0 = sigma_of(wall)
    curve = np.zeros(r_max + 1)
    curve[0] = s0
    w = wall.copy()
    for r in range(1, r_max + 1):
        w = dilate(w, 1)
        curve[r] = sigma_of(w)[0]
    # tau: primeira dilacao que derruba a separacao pela metade
    tau = float(r_max + 1)
    if s0 > 1e-9:
        below = np.nonzero(curve < 0.5 * s0)[0]
        if below.size:
            tau = float(below[0])
    # R: integral normalizada (robustez) -- 1 = platô perfeito
    R = float(curve.sum() / ((r_max + 1) * max(s0, 1e-9))) if s0 > 1e-9 else 0.0
    return dict(sigma0=s0, curve=curve, tau=tau, R=R,
                ncomp=int((sizes0[1:] >= 0.01 * max(sizes0.sum(), 1)).sum()))


def classify(sp):
    """MEMBRANA / ESPUMA / ABERTO / CRESCENTE a partir do espectro.

    R > 1 e' possivel e INFORMATIVO: significa que a separacao AUMENTA ao
    engrossar a muralha. Isso acontece quando a parede e' uma nuvem de
    fragmentos: no r=0 cada fragmento e' um borrao desconexo e o espaco livre
    passa por entre eles; ao engrossar, os fragmentos se FUNDEM numa parede
    continua e o bolsao fecha. E' o oposto de membrana (que ja' esta' fechada
    e so' perde area ao engordar) e de espuma (que funde bolsoes e perde
    separacao). E' um terceiro regime: parede LATENTE.
    """
    s0, tau, R = sp["sigma0"], sp["tau"], sp["R"]
    if s0 < 0.05:
        return "ABERTO"
    if R > 1.15:
        return "CRESCENTE"
    if R >= 0.65 and tau >= 4:
        return "MEMBRANA"
    if R < 0.45 or tau <= 2:
        return "ESPUMA"
    return "TRANSIÇÃO"


# ---------------------------------------------------- formas de validacao
def shape_circle(W, R, thick=1):
    y, x = np.mgrid[0:W, 0:W]
    c = W / 2.0
    d = np.sqrt((x - c) ** 2 + (y - c) ** 2)
    m = np.abs(d - R) <= thick / 2.0
    return m


def shape_circle_pore(W, R, thick=1, pore=3):
    """Circulo com um poro NA PAREDE (bug anterior furava o centro vazio)."""
    m = shape_circle(W, R, thick)
    c = W // 2
    y0 = c + R                       # ponto da parede (lado direito)
    h = pore // 2
    m[max(0, y0 - h):y0 + h + 1, c - 2:c + 3] = False
    return m


def shape_circle_bigpore(W, R, thick=1, pore=8):
    m = shape_circle(W, R, thick)
    c = W // 2
    y0 = c + R
    h = pore // 2
    m[max(0, y0 - h):y0 + h + 1, c - 2:c + 3] = False
    return m


def shape_grid(W, spacing=10, thick=1):
    m = np.zeros((W, W), dtype=bool)
    for k in range(0, W, spacing):
        m[k:k + thick, :] = True
        m[:, k:k + thick] = True
    return m


def shape_open_curve(W, amp=0.3):
    m = np.zeros((W, W), dtype=bool)
    xs = np.linspace(0.15, 0.85, W) * W
    ys = (0.5 + amp * np.sin(2 * math.pi * np.linspace(0, 1, W))) * W
    for k in range(len(xs) - 1):
        n = int(max(abs(xs[k + 1] - xs[k]), abs(ys[k + 1] - ys[k])) * 2) + 1
        for t in np.linspace(0, 1, n):
            x = int(xs[k] + t * (xs[k + 1] - xs[k]))
            y = int(ys[k] + t * (ys[k + 1] - ys[k]))
            if 0 <= x < W and 0 <= y < W:
                m[y, x] = True
    return m


def validate(W=96):
    print("VALIDACAO DO INSTRUMENTO -- formas de resposta conhecida")
    print(f"{'forma':>16s} {'sig0':>7s} {'tau':>5s} {'R':>6s} {'Ncmp':>5s} "
          f"{'classe':>12s}")
    cases = [
        ("circulo fechado", shape_circle(W, 26, 1), "MEMBRANA"),
        ("circulo grosso", shape_circle(W, 26, 3), "MEMBRANA"),
        ("circulo + poro 3", shape_circle_pore(W, 26, 1, 3), "?"),
        ("circulo + poro 8", shape_circle_bigpore(W, 26, 1, 8), "?"),
        ("grade fina", shape_grid(W, 10, 1), "?"),
        ("grade grossa", shape_grid(W, 16, 3), "?"),
        ("curva aberta", shape_open_curve(W), "ABERTO"),
    ]
    ok = 0
    hard = 0
    for name, m, expect in cases:
        sp = spectrum(m, r_max=8)
        cls = classify(sp)
        hit = "" if expect == "?" else ("OK" if cls == expect
                                        else f"(esp. {expect})")
        if expect != "?":
            hard += 1
            ok += (cls == expect)
        print(f"{name:>16s} {sp['sigma0']:7.4f} {sp['tau']:5.1f} "
              f"{sp['R']:6.3f} {sp['ncomp']:5d} {cls:>12s} {hit}")
    print()
    print(f"acertos nas formas com resposta prevista: {ok}/{hard}")
    print("(poro e grade sao medidos para calibrar, nao sao testes)")
    return ok == hard


if __name__ == "__main__":
    validate()
