#!/usr/bin/env bash
# Run the published-wheel comparison lanes (descriptors, search, SMARTS sets,
# 3D, MCS) for chematic 1.2.13, 1.3.12, 1.3.14 and RDKit 2026.9.3.
#
#   run_published_comparison.sh WORKDIR OUTPUT_DIR LANE...
#
# LANE is speed, search, smarts-set, 3d or mcs. WORKDIR receives the PyPI
# wheels and one --target install per package. The running `python` must also
# have RDKit 2026.9.3, which grades the outputs. Set LIMIT_SCALE=small for a
# quick check of the harness, never for a recorded result.
set -euo pipefail

mkdir -p "$1"
work=$(cd "$1" && pwd) out=$2
shift 2
older=1.2.13 baseline=1.3.12 candidate=1.3.14 rdkit=2026.9.3
bench=scripts/benchmarks
corpus10k=validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi
envs=$work/envs wheels=$work/wheels
mkdir -p "$envs" "$wheels" "$out"

rows=1000 search_rows=3000 blocks=5 sample=300
if [ "${LIMIT_SCALE:-full}" = small ]; then rows=20 search_rows=60 blocks=1 sample=5; fi

export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

for spec in "chematic-$older" "chematic-$baseline" "chematic-$candidate" "rdkit-$rdkit"; do
  if [ ! -d "$envs/$spec" ]; then
    package=${spec%%-*} version=${spec#*-}
    python -m pip download -q --no-deps --only-binary :all: -d "$wheels" "$package==$version"
    # Stage one wheel: Scorecard counts only a literal *.whl as pinned.
    stage=$work/stage/$spec
    rm -rf "$stage" && mkdir -p "$stage"
    cp "$wheels/$package-$version-"*.whl "$stage/"
    (cd "$stage" && python -m pip install -q --no-deps --target "$envs/$spec" ./*.whl)
  fi
done
(cd "$wheels" && sha256sum ./*.whl) > "$out/wheels.sha256"

arm_paths=(--rdkit-path "$envs/rdkit-$rdkit")
for v in "$older" "$baseline" "$candidate"; do arm_paths+=("--chematic-$v-path" "$envs/chematic-$v"); done
arms=chematic-$older,chematic-$baseline,chematic-$candidate

for lane in "$@"; do
  echo "== $lane"
  case $lane in
    speed)
      python $bench/bench_python_speed_frontier.py --corpus $corpus10k --limit $rows --blocks 20 \
        --base-revision "v$baseline" --no-cosmolkit --rdkit-path "$envs/rdkit-$rdkit" \
        --older-wheel "$wheels/chematic-$older-"*.whl --older-path "$envs/chematic-$older" \
        --baseline-wheel "$wheels/chematic-$baseline-"*.whl --baseline-path "$envs/chematic-$baseline" \
        --candidate-wheel "$wheels/chematic-$candidate-"*.whl --candidate-path "$envs/chematic-$candidate" \
        --output "$out/speed.json" ;;
    search)
      for corpus in chembl_accuracy_corpus_4999 nci_first_5k_smiles_only; do
        python $bench/bench_published_search_lane.py --corpus "scripts/fixtures/$corpus.smi" \
          --limit $search_rows --blocks $blocks --arms "$arms,rdkit" "${arm_paths[@]}" \
          --output "$out/search-${corpus%%_*}.json"
      done ;;
    smarts-set)
      python $bench/bench_published_smarts_set.py --rdkit-data "$envs/rdkit-$rdkit/rdkit/Data" \
        --corpus $corpus10k --limit $search_rows --blocks $blocks \
        --arm "chematic-$candidate-set=$envs/chematic-$candidate" \
        --arm "chematic-$candidate-pair=$envs/chematic-$candidate" \
        --arm "chematic-$baseline-set=$envs/chematic-$baseline" \
        --arm "chematic-$older-set=$envs/chematic-$older" \
        --arm "rdkit=$envs/rdkit-$rdkit" --output "$out/smarts-set.json" ;;
    3d)
      PYTHONPATH=$envs/chematic-$candidate python $bench/bench_published_3d_lane.py \
        --corpus $corpus10k --sample $sample --arms "$arms,chematic-$candidate-fallback,rdkit" \
        "${arm_paths[@]}" --output "$out/3d.json" ;;
    mcs)
      python $bench/bench_published_mcs.py --release-set v1314 --uniform-smarts --blocks 40 \
        --wheel-dir "$wheels" --v1213-path "$envs/chematic-$older" \
        --v1312-path "$envs/chematic-$baseline" --v1314-path "$envs/chematic-$candidate" \
        --output "$out/mcs.json" ;;
    *) echo "unknown lane: $lane" >&2; exit 2 ;;
  esac
done
