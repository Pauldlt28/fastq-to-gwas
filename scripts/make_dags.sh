#!/usr/bin/env bash
# Genera los DAGs acumulados de cada día (grafo de reglas y grafo completo de jobs).
#   bash scripts/make_dags.sh
# Requiere Graphviz (dot) y config/samples.tsv.
set -euo pipefail
mkdir -p docs
for day in 1 2 3; do
    snakemake day${day} --rulegraph --forceall 2>/dev/null | dot -Tsvg > docs/dag_day${day}.svg
    snakemake day${day} --rulegraph --forceall 2>/dev/null | dot -Tpng -Gdpi=110 > docs/dag_day${day}.png
done
# DAG completo de jobs (una caja por muestra / cromosoma / rama)
snakemake all --dag --forceall 2>/dev/null | dot -Tsvg > docs/dag_full_jobs.svg
echo "DAGs escritos en docs/"

# Copiar figuras y resumen a docs/ (results/ no se sube a GitHub)
if [ -d results/figures ]; then
    mkdir -p docs/figures
    cp -r results/figures/* docs/figures/
    [ -f results/report/summary.md ] && cp results/report/summary.md docs/summary.md
    echo "Figuras copiadas a docs/figures/"
fi
