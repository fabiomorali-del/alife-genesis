"""GEOMETRIA DE SEPARACAO -- uma linguagem para compartimentos.

O ERRO CENTRAL DAS 17 HIPOTESES ANTERIORES (L22-L40)
=====================================================
Eu contava CICLOS DE LIGACAO (b1 do grafo de ligacoes) e perguntava se
"cercavam area". Isso e' o objeto PRIMAL e e' o objeto ERRADO.

Pela dualidade planar (teorema de Jordan, versao discreta):

    um ciclo de LIGACAO  = um laco de MATERIAL   -> nao separa nada
    um ciclo de MURALHA  = uma CERCA fechada     -> separa o plano em 2+

Um anel de 47 atomos de carbono cercando uma regiao e' um laco de material.
Se a parede tem uma fresta de 1 celula, a regiao NAO esta' separada -- e
nenhuma metrica de "area cercada pelo poligono de ligacoes" percebe isso,
porque ela mede o poligono, nao o vazamento.

A DEFINICAO CORRETA DE COMPARTIMENTO E' TOPOLOGICA E DUAL:

    W  = conjunto de celulas ocupadas pela muralha (a cadeia)
    F  = grid \ W            (espaco livre)
    Se F se desconecta, a muralha separa. Se F e' conexo, nao separa.

Nao ha' limiar, nao ha' area minima, nao ha' celula de distancia. E' um
invariante topologico: o numero de componentes de F.

FUNCIONAL DE SEPARACAO
======================
    sigma(W) = 1 - |maior componente de F| / |F|

    sigma = 0      corpo aberto: todo espaco livre e' alcancavel
    sigma > 0      a muralha aprisiona sigma do espaco livre

sigma e' adimensional, invariante de escala (componentes nao dependem do
tamanho da celula) e sem parametro livre. E' o que eu deveria ter medido
desde a L24.

DUALIDADE ALEM DO PLANO: POR QUE ISSO RESOLVE O TETO
====================================================
O teto do "anel pequeno" da L37 nao importa para a separacao. Uma muralha de
18 celulas pode separar uma regiao grande se estiver BEM FECHADA; uma de 200
celulas espalhadas nao separa nada. O que importa e' a CONTINUIDADE da
muralha, nao o numero de nos. Por isso 17 varreduras de parametro falharam:
elas otimizavam o objeto errado.

PERMEABILIDADE EFETIVA (corrige a dependencia de grid da L35)
=============================================================
    kappa = (fluxo atraves da muralha) / (perimetro * delta_c)

medido em DISTANCIA FISICA (nao em celulas). Se kappa ~ 0 a muralha e'
semipermeavel; se kappa ~ D a muralha nao existe. Invariante de grid por
construcao: perimetro em unidades, nao em celulas.

PERSISTENCIA (o que distingue membrana de fosforo)
==================================================
    sigma(tau) = separacao com muralha filtrada por idade de ligacao >= tau

    d sigma / d tau > 0 sustentado  ->  a cerca se FECHA ao longo do tempo
    sigma alto e instantaneo        ->  fosforo (fluorescencia efemera)

Uma membrana e' uma separatriz PERSISTENTE, nao um ciclo que passa.
"""
import numpy as np

NB4 = ((1, 0), (-1, 0), (0, 1), (0, -1))


def wall_mask(u, W, H, age_min=0.0, by_species=None):
    """Celulas cobertas por ligacoes ativas (a MURALHA).

    age_min > 0 filtra por idade da ligacao (para a persistencia).
    by_species: mascara de especies cujas ligacoes contam (default: todas).
    """
    bi, bj, ages = u.active_bonds()
    m = np.zeros((H, W), dtype=bool)
    if bi.size == 0:
        return m
    keep = ages >= age_min
    if by_species is not None:
        keep &= by_species[u.sp[bi]] | by_species[u.sp[bj]]
    bi = bi[keep]
    bj = bj[keep]
    if bi.size == 0:
        return m
    # amostra o segmento em passos de MEIA CELULA (muralha continua)
    #
    # BUG CORRIGIDO (L41): usava 3 pontos fixos por ligacao. Com l0=0.040 e
    # grid 96 a celula mede 1/96 = 0.0104, mas um segmento esticado (rbreak
    # grande) mede 0.07-0.2 -- atravessa 7-20 celulas. Marcar 3 pontos deixava
    # buracos, entao a muralha parecia desconexa e sigma dava 0 mesmo com
    # poligono de area 0.22 (22% da caixa). O teto era do amostrador.
    a = u.x[bi]
    b = u.x[bj]
    d = b - a
    L = 1.0
    d -= L * np.round(d / L)          # menor caminho no toro
    seg = np.sqrt((d ** 2).sum(axis=1))
    cell = 1.0 / min(W, H)
    # numero de amostras por segmento: cobre o comprimento em passos <= meia celula
    nmax = int(np.ceil(seg.max() / (0.5 * cell))) + 1 if seg.size else 2
    nmax = max(2, min(nmax, 4096))
    for k in range(nmax):
        t = k / (nmax - 1)
        p = (a + t * d) % L
        ix = np.clip((p[:, 0] * W).astype(np.int64), 0, W - 1)
        iy = np.clip((p[:, 1] * H).astype(np.int64), 0, H - 1)
        m[iy, ix] = True
    return m


def residence_field(u, W, H, steps=None):
    """Campo de residencia: quantas vezes cada celula foi visitada.

    Lingua nova para medir ocupacao sem depender de instantaneo. Duas
    populacoes que ocupam regioes disjuntas tem sobreposicao ~0.
    """
    if steps is None:
        steps = getattr(u, "_res_steps", 1)
    return u._res / max(steps, 1)


def free_components(wall):
    """Componentes 4-conexos do espaco livre (muralha 8-conexa).

    Conectividade 4 para o livre e' o par correto da 8 para a muralha: uma
    muralha diagonal de 8-conexa NAO deixa o livre vazar na diagonal.
    """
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
                    ny, nx = y + dy, x + dx
                    if 0 <= ny < H and 0 <= nx < W:
                        if free[ny, nx] and lab[ny, nx] < 0:
                            lab[ny, nx] = comp
                            stack.append((ny, nx))
            comp += 1
    return lab, comp


def separation(wall):
    """sigma = 1 - maior_componente_livre / total_livre (no toro).

    No toro nao ha' "fora": uma muralha que separa produz >=2 componentes e
    sigma mede a fracao de espaco livre que nao e' alcancavel a partir da
    maior regiao. sigma=0 -> corpo aberto.
    """
    H, W = wall.shape
    lab, ncomp = free_components(wall)
    free = ~wall
    tot = int(free.sum())
    if tot == 0:
        return 0.0, 0, np.zeros(0, dtype=np.int64)
    sizes = np.bincount(lab[free], minlength=ncomp)
    # no toro a "maior regiao" e' o lado nao-aprisionado
    big = sizes.max()
    return 1.0 - big / tot, int((sizes > 0).sum()), np.sort(sizes)[::-1]


def separation_at(u, W, H, age_min=0.0):
    return separation(wall_mask(u, W, H, age_min=age_min))


def null_separation(n_wall_cells, W, H, n_rand=200, seed=0):
    """Controle nulo: muralhas ALEATORIAS do mesmo tamanho.

    Se a separacao observada nao bate a de uma muralha aleatoria do mesmo
    numero de celulas, a estrutura nao esta' fazendo nada que a densidade
    sozinha nao faca.
    """
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_rand):
        m = np.zeros(W * H, dtype=bool)
        m[rng.choice(W * H, size=int(n_wall_cells), replace=False)] = True
        s, _, _ = separation(m.reshape(H, W))
        out.append(s)
    return np.array(out)


def persistence_curve(u, W, H, ages_grid):
    """sigma(tau) para muralhas filtradas por idade minima."""
    return np.array([separation_at(u, W, H, age_min=t)[0] for t in ages_grid])


if __name__ == "__main__":
    import argparse
    import math
    import sys

    import genesis_v1 as G

    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=900)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--beta", type=float, default=165.0)
    ap.add_argument("--k_bend", type=float, default=0.30)
    ap.add_argument("--l0", type=float, default=0.040)
    ap.add_argument("--n_lip", type=int, default=400)
    ap.add_argument("--grid", type=int, default=96)
    ap.add_argument("--nul", type=int, default=200)
    a = ap.parse_args()

    print("GEOMETRIA DE SEPARACAO: sigma = fracao de espaco livre aprisionado")
    print(f"beta={a.beta} k_bend={a.k_bend} l0={a.l0} n_lip={a.n_lip} "
          f"grid={a.grid}")
    print(f"{'seed':>4s} {'lig':>5s} {'cel_mur':>7s} {'comp':>5s} "
          f"{'sigma':>7s} {'nulo_med':>9s} {'nulo_p95':>9s} {'z':>7s}")
    obs = []
    nuls = []
    for s in range(a.seeds):
        n_sol = 1500 - a.n_lip
        cfg = G.CosmologyConfig(seed=4000 + s, form_prob=0.95,
                                W=a.grid, H=a.grid)
        cfg.pop = np.array([n_sol, a.n_lip, 0, 0, 0, 0], dtype=np.int64)
        cfg.V = np.array([0, 2, 0, 0, 0, 0], dtype=np.int64)
        cfg.l0 = np.full((6, 6), a.l0)
        cfg.Eact = np.zeros((6, 6))
        cfg.Ebond = np.full((6, 6), 4.0)
        cfg.rbind = a.l0 * 1.15
        cfg.rbreak = a.l0 * 3.0
        cfg._arrays()
        cfg.k_bend = a.k_bend
        cfg.bond_angle = math.radians(a.beta)
        u = G.Universe(cfg)
        bad = False
        for _ in range(a.steps):
            try:
                u.step()
            except Exception:
                bad = True
                break
            if not np.isfinite(u.x).all() or np.abs(u.x).max() > 3.0:
                bad = True
                break
        if bad:
            print(f"{4000+s:4d}  (colapsou)")
            continue
        wm = wall_mask(u, a.grid, a.grid)
        ncells = int(wm.sum())
        sig, ncomp, sizes = separation(wm)
        nul = null_separation(ncells, a.grid, a.grid, n_rand=a.nul,
                             seed=s)
        z = (sig - nul.mean()) / max(nul.std(ddof=1), 1e-9)
        obs.append(sig)
        nuls.append((nul.mean(), np.percentile(nul, 95)))
        bi, _, _ = u.active_bonds()
        print(f"{4000+s:4d} {bi.size:5d} {ncells:7d} {ncomp:5d} "
              f"{sig:7.4f} {nul.mean():9.4f} {np.percentile(nul,95):9.4f} "
              f"{z:+7.2f}")
        sys.stdout.flush()
    print()
    if obs:
        o = np.array(obs)
        nm = np.array([x[0] for x in nuls])
        p95 = np.array([x[1] for x in nuls])
        print(f"sigma medido  {o.mean():.4f} +- {o.std(ddof=1) if o.size>1 else 0:.4f}")
        print(f"nulo media    {nm.mean():.4f}")
        print(f"fracao acima do p95 do nulo: {(o > p95).mean():.2f}")
        if (o > p95).mean() >= 0.75:
            print("SEPARA: a muralha aprisiona espaco acima do acaso.")
        else:
            print("NAO SEPARA: igual a muralha aleatoria do mesmo tamanho.")
