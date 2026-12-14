#!/usr/bin/env bash
# Portao de verificacao. Roda antes de qualquer commit que toque genesis_v1.py.
# Custo medido: ~25 s. Deterministico: sem seed aleatorio nos verificadores.
set -uo pipefail
cd "$(dirname "$0")/.."
PY=".venv/bin/python"
falhou=0

echo "== 1. sintaxe =="
$PY -m py_compile genesis_v1.py difusao_espectral.py verificadores.py \
    && echo "   ok" || { echo "   FALHOU"; exit 1; }

echo "== 2. verificadores analiticos =="
$PY verificadores.py || falhou=1

echo "== 3. patch espectral realmente aplicado ==          "
$PY teste_patch_espectral.py | tail -3 || falhou=1

echo "== 4. calibracao 5/5 =="
saida=$($PY probe_calibra.py 2>&1 | tail -6)
echo "$saida"
esperado=("gas" "cristal" "intermediario" "quimica_forte" "membrana")
for e in "${esperado[@]}"; do
  grep -q "$e" <<< "$saida" || { echo "   FALTA regime $e"; falhou=1; }
done

exit $falhou
