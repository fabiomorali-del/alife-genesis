#!/usr/bin/env python3
"""Camada 2+3 para o problema de Heilbronn no quadrado.

Verificador = o checker oficial do Leaps in Bounds (aritmetica racional exata).
Gerador/semente = certificados publicados (coordenadas dos recordes).
Busca = polimento do sistema de ties + perturbacao, aceitando so o que passa.

Uso:
  python heilbronn_lab.py --n 20 --check-seed
  python heilbronn_lab.py --n 20 --search --iters 20000
"""
import argparse
import glob
import itertools
import os
import re
import sys
from fractions import Fraction

LIB = "/home/fabio/.hermes/cache/scratch/lib/leaps-in-bounds"
sys.path.insert(0, os.path.join(LIB, "scripts"))

CERT_DIR = os.path.join(LIB, "certificates")


# ---------------------------------------------------------------- leitura
def load_seed_points(n, region="square"):
    """Le as coordenadas exatas de um certificado lower-bound publicado."""
    d = os.path.join(CERT_DIR, f"heilbronn-{region}")
    cands = sorted(glob.glob(os.path.join(d, f"heilbronn-{region}-{n}-lower-*.yml")))
    if not cands:
        return None, None, None
    import yaml
    for path in cands:
        doc = yaml.safe_load(open(path))
        raw = doc["witness"]["data"]
        pts = []
        ok = True
        for line in raw.strip().splitlines():
            line = line.strip()
            if not line:
                continue
            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 2:
                ok = False
                break
            try:
                pts.append((_to_fraction(parts[0]), _to_fraction(parts[1])))
            except Exception:
                ok = False
                break
        if ok and len(pts) == n:
            return pts, str(doc["value"]), os.path.basename(path)
    return None, None, None


def _to_fraction(s):
    s = s.strip()
    m = re.fullmatch(r"\\frac\{([^{}]+)\}\{([^{}]+)\}", s)
    if m:
        return Fraction(int(m.group(1)), int(m.group(2)))
    if "/" in s:
        a, b = s.split("/")
        return Fraction(int(a), int(b))
    return Fraction(s)


# ---------------------------------------------------------------- metrica
def least_area2(pts):
    """Menor area dobrada (determinante) entre todos os trios, em aritmetica exata."""
    best = None
    for (x1, y1), (x2, y2), (x3, y3) in itertools.combinations(pts, 3):
        det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        if det < 0:
            det = -det
        if best is None or det < best:
            best = det
    return best


def min_area(pts):
    """Area = metade da area dobrada (o quadrado tem area 1)."""
    a2 = least_area2(pts)
    return Fraction(a2, 2) if a2 is not None else None


# ---------------------------------------------------------------- verificador oficial
def check_with_official(pts, n, region="square", value=None):
    """Roda o checker do proprio Leaps in Bounds. Devolve (ok, mensagem)."""
    from certificates.families.heilbronn import heilbronn_check_witness
    chk = heilbronn_check_witness("Square" if region == "square" else "Triangle")
    data = "\n".join(f"{_frac_to_str(x)}, {_frac_to_str(y)}" for x, y in pts)
    cert = {"witness": {"format": "points", "data": data}}
    val = value if value is not None else _frac_to_str(min_area(pts))
    try:
        chk({"n": n}, "lower", val, cert)
        return True, "ok"
    except Exception as e:
        return False, str(e)


def _frac_to_str(f):
    """Formato aceito pelo parser do Leaps in Bounds: inteiro ou \\frac{p}{q}."""
    return str(f.numerator) if f.denominator == 1 else f"\\frac{{{f.numerator}}}{{{f.denominator}}}"


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--region", default="square", choices=["square", "triangle"])
    ap.add_argument("--check-seed", action="store_true")
    args = ap.parse_args()

    seed, value, fname = load_seed_points(args.n, args.region)
    if seed is None:
        print(f"nenhum certificado lower para n={args.n} em {args.region}")
        return 1
    print(f"semente: {fname}")
    print(f"valor publicado: {value}")
    print(f"pontos: {len(seed)}")

    a = min_area(seed)
    print(f"menor area calculada por mim: {a}  = {float(a):.10g}")
    ok, msg = check_with_official(seed, args.n, args.region, value)
    print(f"verificador oficial: {'PASSA' if ok else 'FALHA -- ' + msg}")

    if args.check_seed:
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
