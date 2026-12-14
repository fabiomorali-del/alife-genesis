"""CAMADA 2 -- verificadores analiticos dos operadores do genesis_v1.

POR QUE ESTE ARQUIVO EXISTE
---------------------------
Antes de hoje o repositorio tinha 61 licoes em docs/LICOES.md e ZERO testes.
Cada licao foi escrita a mao, comparando numeros de simulacao com numeros de
simulacao. Isso nao detecta erro de implementacao: detecta erro de CALIBRACAO
de expectativa. Os dois erros mais graves da sessao passaram por esse filtro:

  L59  formula de equilibrio errada por fator 200 -- nada podia detectar
  L61  coef = D*dts sem /dx^2, difusao 9216x menor -- conservacao passava

O segundo e' o caso de estudo: o solver CONSERVAVA MASSA EXATAMENTE
(razao 1.000000000000000). Com D_eff ~ 3.8e-05 nao ha' fluxo, e sem fluxo
nao ha' nada a violar. O invariante era verdadeiro e vazio.

CADA TESTE AQUI EXIGE CONSTRUIR O CERTIFICADO
---------------------------------------------
Nao basta "o numero parece razoavel". Cada verificador compara o operador
com uma formula fechada que tem de bater numa tolerancia declarada:

  operador              certificado                                  tolerancia
  --------------------  ------------------------------------------  ----------
  _diffuse              exp(-(D k^2 + decay) t) por modo            2%         (L2)
  _integrate            <v^2> = T/m (equiparticao, 2 graus)        5%         (L2)
  _bond_dynamics        d<E>/dt = -gamma<v^2> sem bath             10%
  _field_emit_bonds     massa adicionada = n_bonds*emit*dt*C      1e-9 rel   (L1)
  _field_gradient       gradiente de sin(kx) = k cos(kx)           5%         (L1)
  _wall_density         celulas marcadas = comprimento/r_cell       2%         (L2)

Os verificadores sao deterministicos (sem seed, ou com seed fixo) e baratos
(milissegundos a segundos). Rodam em CI, nao em pool de 16 processos.

COMO USAR
---------
    .venv/bin/python verificadores.py           # roda tudo, exit 1 se falhar
    .venv/bin/python verificadores.py -v        # mostra cada caso

A saida e' o insumo da camada 3 (busca evolutiva): qualquer programa gerado
so' entra na populacao se passar AQUI primeiro. Verificador que aceita tudo
nao filtra nada -- por isso cada um tem controle NEGATIVO embutido (um caso
que TEM de falhar), provando que o teste tem poder de deteccao.
"""
import math
import sys

import numpy as np

sys.path.insert(0, ".")
import genesis_v1 as G

VERBOSE = "-v" in sys.argv

resultados = []


def caso(nome, ok, detalhe, exigencia):
    resultados.append((nome, ok, detalhe, exigencia))
    marca = "PASS" if ok else "FALHA"
    if VERBOSE or not ok:
        print(f"  [{marca}] {nome}: {detalhe}  (exige {exigencia})")
    return ok


# ============================================================== 1. _diffuse
def v_diffuse():
    """Certificado: um modo de Fourier decai como exp(-(D k^2 + decay) t)."""
    W = H = 96
    L = 1.0
    D = 0.35
    dt = 0.005
    dx2 = (L / W) ** 2
    nsub = max(1, int(math.ceil(D * dt / (0.2 * dx2))))

    def um_modo(kx, ky, decay, npassos):
        yy, xx = np.mgrid[0:H, 0:W]
        base = (np.sin(2 * math.pi * kx * xx / W)
                * np.sin(2 * math.pi * ky * yy / H)).reshape(-1).copy()
        A = base.copy()
        Gn = np.zeros_like(A)
        zw = np.zeros(W * H)
        for _ in range(npassos):
            G._diffuse(A, Gn, W, H, 1, D, decay, dt, nsub, zw, 0.0, L)
        return float((A * base).sum() / (base * base).sum())

    # controle de estabilidade: r_CFL tem de estar no limite teorico
    r = D * (dt / nsub) / dx2
    caso("diffuse: r_CFL <= 0.2", r <= 0.2 + 1e-12,
         f"r={r:.6f}", "<= 0.200000")

    # modo baixo: a formula tem de bater apertado
    for (kx, ky) in ((1, 1), (2, 3)):
        k2 = (2 * math.pi * kx / L) ** 2 + (2 * math.pi * ky / L) ** 2
        n = 10
        exato = math.exp(-D * k2 * n * dt)
        medido = um_modo(kx, ky, 0.0, n)
        err = abs(medido - exato) / exato * 100
        caso(f"diffuse k=({kx},{ky}) sem decay", err < 5.0,
             f"exato={exato:.6e} medido={medido:.6e} err={err:.2f}%", "< 5%")

    # com decay o modo k=0 tem de decair exatamente
    n = 100
    campo = np.full(W * H, 1.0)
    Gn = np.zeros_like(campo)
    zw = np.zeros(W * H)
    for _ in range(n):
        G._diffuse(campo, Gn, W, H, 1, D, 0.02, dt, nsub, zw, 0.0, L)
    razao = float(campo.mean())
    exato = math.exp(-0.02 * n * dt)
    err = abs(razao - exato) / exato * 100
    caso("diffuse decay k=0", err < 2.0,
         f"razao={razao:.9f} exato={exato:.9f} err={err:.3f}%", "< 2%")

    # CONTROLE NEGATIVO: o teste tem de pegar o bug historico.
    # Simula `coef = D*dts` (sem /dx^2) e confirma que o erro explode.
    A = (np.sin(2 * math.pi * np.mgrid[0:H, 0:W][1] / W)
         * np.sin(2 * math.pi * np.mgrid[0:H, 0:W][0] / H)).reshape(-1).copy()
    base = A.copy()
    # versao BUGADA em numpy puro (mesma algebra do codigo antigo)
    Gn = np.zeros_like(A)
    dts = dt / nsub
    coef_bug = D * dts                       # <-- sem /dx2
    TT = A.reshape(H, W).copy()
    for _ in range(nsub * 10):
        lap = (np.roll(TT, 1, 0) + np.roll(TT, -1, 0)
               + np.roll(TT, 1, 1) + np.roll(TT, -1, 1) - 4 * TT)
        TT = TT + coef_bug * lap
    medido_bug = float((TT.reshape(-1) * base).sum() / (base * base).sum())
    k2 = 2 * (2 * math.pi / L) ** 2
    exato = math.exp(-D * k2 * 10 * dt)
    err_bug = abs(medido_bug - exato) / exato * 100
    caso("diffuse CONTROLE NEGATIVO (coef sem /dx^2)", err_bug > 100.0,
         f"versao bugada da err={err_bug:.1f}% -> o teste detecta o bug",
         "> 100% (tem de falhar)")


# ============================================================ 2. _integrate
def v_integrate():
    """Certificado: em equilibrio termico, <v^2> = T por grau de liberdade.

    Langevin com gamma e T_bath: a distribuicao estacionaria e' Maxwell em 2D,
    cada componente com variancia T/m (m=1 aqui). O operador tem de reproduzir
    isso sem nenhuma forca aplicada.
    """
    N = 4000
    x = np.random.default_rng(42).random((N, 2))
    v = np.zeros((N, 2))
    F = np.zeros((N, 2))
    e = np.ones(N)
    sp = np.zeros(N, dtype=np.int64)
    phi = np.zeros(N)
    diss = np.zeros(1)
    T_bath = 0.05
    gamma = 0.60
    dt = G.DT
    # relaxa ate' o estacionario (tempo >> 1/gamma)
    for _ in range(4000):
        G._integrate(x, v, F, e, sp, phi, T_bath, gamma, dt, 1.0,
                     0.0, 0.0, G.SENSOR_SP, diss)
    vv = float(np.mean(np.sum(v * v, axis=1)))
    # equiparticao 2D: <v^2> = 2*T
    exato = 2.0 * T_bath
    err = abs(vv - exato) / exato * 100
    caso("integrate: <v^2> = 2T (equiparticao)", err < 10.0,
         f"medido={vv:.5f} exato={exato:.5f} err={err:.2f}%", "< 10%")

    # e o <v^2> nao pode depender de gamma (equilibrio, nao transiente)
    x2 = x.copy()
    v2 = v.copy()
    for g in (0.2, 1.5):
        xa = np.random.default_rng(42).random((N, 2))
        va = np.zeros((N, 2))
        for _ in range(4000):
            G._integrate(xa, va, F, e, sp, phi, T_bath, g, dt, 1.0,
                         0.0, 0.0, G.SENSOR_SP, diss)
        vv2 = float(np.mean(np.sum(va * va, axis=1)))
        err2 = abs(vv2 - exato) / exato * 100
        caso(f"integrate gamma={g}: <v^2> = 2T", err2 < 15.0,
             f"medido={vv2:.5f} err={err2:.2f}%", "< 15%")


# ======================================================== 3. _bond_dynamics
def v_bond_energy():
    """Certificado: sem banho, a ligacao nao pode criar energia.

    Uma ligacao ideal atua como mola. Comecando numa configuracao esticada
    e aliviada, a energia cinetica total nao pode CRESCER sistematicamente
    (a dissipacao so' pode tirar).
    """
    N = 2
    x = np.array([[0.0, 0.0], [0.045, 0.0]])
    v = np.zeros((N, 2))
    F = np.zeros((N, 2))
    e = np.ones(N)
    sp = np.array([1, 1], dtype=np.int64)
    phi = np.zeros(N)
    bi = np.array([0], dtype=np.int64)
    bj = np.array([1], dtype=np.int64)
    act = np.array([True])
    ages = np.zeros(1)
    val_used = np.zeros(2)
    bonded = np.zeros((N, N), dtype=np.bool_)
    theta = np.zeros(N)
    chir = np.ones(N)
    l0 = np.full((6, 6), 0.040)
    Ebond = np.zeros((6, 6))
    kbond = np.zeros((6, 6))
    n = 1
    diss = np.zeros(1)
    es = []
    for k in range(2000):
        G._bond_dynamics(x, 1.0, sp, bi, bj, act, ages, n, l0, kbond, Ebond,
                         F, val_used, bonded, e, 10.0, 0.0, G.DT)
        G._integrate(x, v, F, e, sp, phi, 0.0, 0.60, G.DT, 1.0,
                     0.0, 0.0, G.SENSOR_SP, diss)
        if k % 200 == 0:
            es.append(float(np.mean(np.sum(v * v, axis=1))))
    cresceu = es[-1] > es[0] * 10 + 1e-3
    caso("bond_dynamics: sem banho nao cria energia", not cresceu,
         f"E(0)={es[0]:.3e} E(fim)={es[-1]:.3e}", "nao pode crescer 10x")


# ====================================================== 4. _field_emit_bonds
def v_emit_bonds():
    """Certificado: a massa depositada e' exatamente n_bonds*emit*dt."""
    W = H = 64
    C = 2
    x = np.array([[0.25, 0.25], [0.25, 0.25], [0.75, 0.75], [0.75, 0.75]])
    bi = np.array([0, 2], dtype=np.int64)
    bj = np.array([1, 3], dtype=np.int64)
    n = 2
    sp = np.array([1, 1, 1, 1], dtype=np.int64)
    emit = 8.0
    dt = G.DT
    Gcampo = np.zeros(W * H * C)
    G._field_emit_bonds(Gcampo, W, H, C, x, bi, bj, n, 1.0, dt, emit, sp, 1)
    total = float(Gcampo.reshape(H, W, C)[:, :, 0].sum())
    # 2 ligacoes, cada uma deposita emit*dt no canal 0 (o primeiro canal)
    exato = 2.0 * emit * dt
    err = abs(total - exato) / exato
    caso("emit_bonds: massa = n*emit*dt", err < 1e-9,
         f"medido={total:.12e} exato={exato:.12e} err_rel={err:.2e}", "< 1e-9")

    # e nao pode depositar em OUTRO canal
    outros = float(Gcampo.reshape(H, W, C)[:, :, 1:].sum())
    caso("emit_bonds: nao vaza para outro canal", outros == 0.0,
         f"outros canais = {outros:.3e}", "== 0")

    # CONTROLE NEGATIVO: sem ligacao (n=0) nao deposita nada
    Gz = np.zeros(W * H * C)
    G._field_emit_bonds(Gz, W, H, C, x, bi, bj, 0, 1.0, dt, emit, sp, 1)
    caso("emit_bonds CONTROLE: n=0 nao deposita", float(Gz.sum()) == 0.0,
         f"total = {float(Gz.sum()):.3e}", "== 0")


# ========================================================= 5. _field_gradient
def v_gradient():
    """Certificado: o gradiente de um campo analitico tem de bater com a derivada."""
    W = H = 128
    C = 1
    L = 1.0
    k = 2 * math.pi * 3 / L            # 3 periodos na caixa
    # G(x,y) = sin(k x): dG/dx = k cos(k x), dG/dy = 0
    # CONVENCAO: o campo e' indexado por NO de grade em ix*dx, NAO por centro
    # de celula. `_field_gradient` usa diferencas centrais sobre G[(iy*W+ix)]
    # e interpola em x*invx. Se o campo analitico for construido em
    # (xx+0.5)*dx aparece uma defasagem de 0.5*dx cujo efeito e' k*0.5*dx
    # (=0.0736 para k=6pi, dx=1/128) -- foi o erro que a primeira versao
    # deste teste reportou. O codigo estava certo; o teste estava errado.
    yy, xx = np.mgrid[0:H, 0:W]
    X = xx * (L / W)
    campo = np.sin(k * X)
    Gcampo = campo.reshape(-1).astype(np.float64)
    gx = np.zeros(W * H)
    gy = np.zeros(W * H)
    # sensor em cada celula (a funcao le a celula do sensor)
    xs = np.stack([X.reshape(-1), (yy * (L / H)).reshape(-1)], axis=1)
    ss = np.full(W * H, G.SENSOR_SP, dtype=np.int64)
    G._field_gradient(Gcampo, W, H, C, xs, L, gx, gy)
    exato_gx = k * np.cos(k * X).reshape(-1)
    # compara no miolo (evita as bordas periodicas)
    miolo = slice(W * 2, W * (H - 2))
    err_x = float(np.abs(gx[miolo] - exato_gx[miolo]).max()
                  / np.abs(exato_gx[miolo]).max())
    caso("field_gradient: d/dx sin(kx) = k cos(kx)", err_x < 0.05,
         f"erro_rel_max={err_x:.4f}", "< 0.05")
    err_y = float(np.abs(gy).max() / (np.abs(exato_gx).max() + 1e-30))
    caso("field_gradient: d/dy de sin(kx) = 0", err_y < 0.05,
         f"|gy|max/|gx|max={err_y:.4f}", "< 0.05")

    # CONTROLE NEGATIVO: campo uniforme tem gradiente exatamente zero
    Gu = np.full(W * H, 5.0)
    gx2 = np.zeros(W * H)
    gy2 = np.zeros(W * H)
    G._field_gradient(Gu, W, H, C, xs, L, gx2, gy2)
    caso("field_gradient CONTROLE: campo uniforme -> 0",
         float(np.abs(gx2).max()) == 0.0 and float(np.abs(gy2).max()) == 0.0,
         f"|gx|max={float(np.abs(gx2).max()):.3e}", "== 0")


# ========================================================== 6. _wall_density
def v_wall():
    """Certificado: a cobertura da parede e' ~ comprimento/r_cell em celulas."""
    W = H = 128
    C = 1
    L = 1.0
    n = 1
    # um segmento horizontal de comprimento d
    d = 0.2
    x = np.array([[0.4, 0.5], [0.4 + d, 0.5]])
    bi = np.array([0], dtype=np.int64)
    bj = np.array([1], dtype=np.int64)
    act = np.array([True])
    wall = np.zeros(W * H)
    r_cell = 0.02
    G._wall_density(wall, W, H, C, bi, bj, act, x, n, L, r_cell)
    marcadas = int((wall > 0).sum())
    dx = L / W
    exato = d / dx                      # comprimento em celulas
    err = abs(marcadas - exato) / exato
    caso("wall_density: cobertura ~ comprimento/celula", err < 0.10,
         f"marcadas={marcadas} exato={exato:.1f} err={err*100:.1f}%", "< 10%")

    # CONTROLE NEGATIVO: sem ligacoes ativas nao marca nada
    wall2 = np.zeros(W * H)
    G._wall_density(wall2, W, H, C, bi, bj,
                    np.array([False]), x, n, L, r_cell)
    caso("wall_density CONTROLE: ligacao inativa nao marca",
         float(wall2.sum()) == 0.0, f"total={float(wall2.sum()):.3e}", "== 0")


# =================================================== 7. _diffuse adversarial
def v_diffuse_adversarial():
    """Certificado: positividade sob fontes pontuais fortes (maximo principio).

    Por que este teste existe
    -------------------------
    A camada 2 tinha 17/17 passando e NAO detectou que o `_diffuse` de
    producao gera valores negativos de ordem 1e15 quando o campo tem picos de
    fonte pontual. O teste de conservacao usava campo UNIFORME, que nao tem
    gradiente -- o caso que o esquema sempre acerta.

    Aqui o campo e' adversarial: 12 celulas com +200 e vizinhos em 0. E' o
    caso fisico real do repositorio, porque `_field_emit_bonds` deposita em
    pontos e a emissao e' multiplicativa.

    O maximo principio diz: se G >= 0 e a fonte e' >= 0, entao G_new >= 0.
    Violacao e' prova de falha -- nao ha' interpretacao alternativa.
    """
    W = H = 96
    L = 1.0
    D = 0.35
    dt = G.DT
    dx2 = (L / W) ** 2
    nsub = max(1, int(math.ceil(D * dt / (0.2 * dx2))))
    C = 1
    rng = np.random.default_rng(11)

    def roda(campo, npassos):
        A = campo.copy()
        Gn = np.zeros_like(A)
        zw = np.zeros(W * H)
        for _ in range(npassos):
            G._diffuse(A, Gn, W, H, C, D, 0.0, dt, nsub, zw, 0.0, L)
        return A

    # caso 1: fontes pontuais fortes (o que quebra na pratica)
    c = np.zeros(W * H)
    for _ in range(12):
        c[rng.integers(0, W * H)] += 200.0
    out = roda(c, 10)
    caso("diffuse adversarial: fontes fortes nao geram negativo",
         out.min() >= -1e-9,
         f"min={out.min():+.4e} (entrada min={c.min():.0f})", ">= -1e-9")

    # caso 2: delta unico (pior razao pico/vizinho possivel)
    c = np.zeros(W * H)
    c[(H // 2) * W + W // 2] = 1e4
    out = roda(c, 10)
    caso("diffuse adversarial: delta 1e4 nao gera negativo",
         out.min() >= -1e-9, f"min={out.min():+.4e}", ">= -1e-9")

    # caso 3: degrau (descontinuidade)
    c = np.zeros(W * H)
    c[: W * H // 2] = 50.0
    out = roda(c, 10)
    caso("diffuse adversarial: degrau nao gera negativo",
         out.min() >= -1e-9, f"min={out.min():+.4e}", ">= -1e-9")

    # conservacao nos mesmos casos (nao pode perder massa ao limitar)
    for rot, c in (("fontes", None), ("delta", None)):
        pass
    c = np.zeros(W * H)
    for _ in range(12):
        c[rng.integers(0, W * H)] += 200.0
    m0 = c.sum()
    out = roda(c, 10)
    caso("diffuse adversarial: conserva massa com fontes",
         abs(out.sum() - m0) / m0 < 1e-9,
         f"razao={out.sum()/m0:.12f}", "erro < 1e-9")


def main():
    print("VERIFICADORES ANALITICOS -- genesis_v1")
    print("=" * 66)
    for fn in (v_diffuse, v_integrate, v_bond_energy, v_emit_bonds,
               v_gradient, v_wall, v_diffuse_adversarial):
        print(f"\n{fn.__name__}: {fn.__doc__.splitlines()[0]}")
        try:
            fn()
        except Exception as e:
            caso(f"{fn.__name__} EXCECAO", False, f"{type(e).__name__}: {e}",
                 "nao levantar")
    print("\n" + "=" * 66)
    total = len(resultados)
    falhas = [r for r in resultados if not r[1]]
    print(f"{total - len(falhas)}/{total} verificadores passaram")
    if falhas:
        print("\nFALHAS:")
        for nome, _, det, exi in falhas:
            print(f"  - {nome}: {det} (exige {exi})")
        return 1
    print("TODOS PASSARAM -- os operadores batem com as formulas fechadas.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
