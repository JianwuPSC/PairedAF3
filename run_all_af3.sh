#!/bin/bash
# Parallel AlphaFold3 inference over a directory of pair JSONs.
# - splits JSONs into M groups, one process per group (model loaded M times)
# - skips pairs whose *_model.cif already exists (resume-able)
# - shares JAX compilation cache across processes
set -u

M=16                                   # number of concurrent processes
JSON_DIR="pair_json"                   # directory of input JSONs
OUT_DIR="Arath_chlo_ppi"               # parent output directory
AF3="/home/wuj/data/tools/alphafold3/run_alphafold.py"
JAX_CACHE="/tmp/jax_af3_cache"

mkdir -p "$OUT_DIR" "$JAX_CACHE"
SPLIT=$(mktemp -d)

# 1) filter out already-finished pairs (non-empty *_model.cif present)
pending=()
skipped=0
for j in "$JSON_DIR"/*.json; do
    id=$(basename "$j" .json)
    if [ -s "$OUT_DIR/$id/${id}_model.cif" ]; then
        skipped=$((skipped+1))
        continue
    fi
    pending+=("$j")
done
echo "already done (skipped): $skipped | to run: ${#pending[@]}"

if [ ${#pending[@]} -eq 0 ]; then
    echo "nothing to do."
    exit 0
fi

# 2) distribute pending JSONs into M groups via symlinks
for ((g=0; g<M; g++)); do mkdir -p "$SPLIT/g$g"; done
idx=0
for j in "${pending[@]}"; do
    g=$((idx % M))
    ln -sf "$(realpath "$j")" "$SPLIT/g$g/$(basename "$j")"
    idx=$((idx+1))
done

# 3) run one process per non-empty group
for ((g=0; g<M; g++)); do
    [ -z "$(ls -A "$SPLIT/g$g" 2>/dev/null)" ] && continue
    CUDA_VISIBLE_DEVICES=1 python "$AF3" \
        --input_dir "$SPLIT/g$g" \
        --output_dir "$OUT_DIR" \
        --run_data_pipeline false \
        --num_recycles 3 --num_diffusion_samples 1 \
        --jax_compilation_cache_dir "$JAX_CACHE" \
        > "$OUT_DIR/g$g.log" 2>&1 &
done
wait
echo "ALL DONE"
