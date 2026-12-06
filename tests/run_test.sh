#!/usr/bin/env bash
# Prueba completa del pipeline con datos SINTÉTICOS en .test/ (~1-2 min, 4 núcleos).
#   bash tests/run_test.sh [--use-conda]
set -euo pipefail
cd "$(dirname "$0")/.."
rm -rf .test && mkdir -p .test/config && cd .test
ln -s ../Snakefile ../modules ../scripts ../environments ../tests .
cp ../config/config.yaml config/
sed -i.bak 's/^  column: null/  column: TEST_heat_stress/' config/config.yaml
python tests/make_test_data.py --outdir .
snakemake --cores 4 prepare_samples "$@"
cp results/metadata/samples.auto.tsv config/samples.tsv
cp results/metadata/sample_id_mapping.auto.tsv config/sample_id_mapping.tsv
snakemake --cores 4 all "$@"
echo; echo "OK — resultados de prueba en .test/results (SNP causal esperado: IV:5969:C:T)"
head -6 results/gwas/published/top_variants_annotated.tsv | cut -f3,12,14-16
