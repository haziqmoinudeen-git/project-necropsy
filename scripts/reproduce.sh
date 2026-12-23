#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "${1:-fast}" in
  fast) python scripts/verification/verify.py --checksums ;;
  figures) python scripts/figures/render.py ;;
  full)
    inputs="$(realpath "${2:?Supply an input directory}")"
    results="$(realpath -m "${3:?Supply an output directory}")"
    mkdir -p "$inputs" "$results"
    python scripts/acquisition/supplements.py "$inputs"
    archive_cache=()
    if test -f "$inputs/archive-directory.bin"; then
        archive_cache=(--directory-cache "$inputs/archive-directory.bin")
    fi
    python scripts/acquisition/retrieve.py "$inputs" "${archive_cache[@]}"
    python -c 'import hashlib,pathlib,sys; root=pathlib.Path(sys.argv[1]); expected=pathlib.Path("data/manifests/upstream.sha256"); assert all(hashlib.sha256((root/p).read_bytes()).hexdigest()==h for h,p in (line.split("  ",1) for line in expected.read_text().splitlines()))' "$inputs"
    python scripts/analysis/atp.py "$inputs" "$results/atp-membership.tsv"
    python scripts/analysis/ecology.py "$results"
    python scripts/analysis/genome_quantiles.py "$inputs/merged_data_genomes_kos_bp.csv" "$results/genome-quantile-calibration.tsv"
    python scripts/verification/verify.py --raw "$inputs" --record "$results/verification-results.tsv"
    test -s "$inputs/definitions.tsv" || { echo "Supply matching KEGG definitions.tsv. See REPRODUCE.md."; exit 2; }
    python scripts/analysis/architecture_inputs.py "$inputs/definitions.tsv" "$inputs/MOESM6.tsv" "$results/architectures.json"
    python scripts/analysis/pathwise.py "$inputs" "$inputs/definitions.tsv" "$results"
    python scripts/analysis/membership_screen.py evidence/harmonised-function-mappings.tsv "$results/reciprocal-fasta-fingerprints.tsv" "${archive_cache[@]}"
    python scripts/analysis/consensus.py "$inputs" "$results/architectures.json" evidence/physiological-claim-inventory.tsv "$results" --fingerprints "$results/reciprocal-fasta-fingerprints.tsv"
    python scripts/analysis/acetate.py "$inputs/MOESM4.tsv" "$results/joint-probability-bounds.tsv" "$results/acetogenesis-alternatives.tsv"
    Rscript scripts/analysis/genome.R "$inputs/merged_data_genomes_kos_bp.csv" "$inputs/merged_data_genomes_cogs_bp.csv" "$inputs/ArcBacEuk_names.csv" "$results" "$results/gene-count-distributions.tsv"
    python scripts/verification/compare.py "$results"
    ;;
  *) exit 2 ;;
esac
