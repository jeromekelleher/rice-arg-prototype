#!/bin/bash
set -eu
mkdir -p work/threading
export OPENBLAS_NUM_THREADS=1
for panel in 0 1 2 3; do
    echo "$panel rice --rice"
    for extra in "" "--related" "--complementary" "--related --complementary"; do
        for model in "" "--inferred"; do
            tag=$(echo "$extra$model" | tr -d ' -')
            echo "$panel sim$tag $extra $model"
        done
    done
done | xargs -P 3 -n 1 -d '\n' bash -ec '
    set -- $1
    panel=$1
    tag=$2
    shift 2
    uv run --no-project --python "${THREAD_PYTHON}" python experiments/thread_bench.py --panel "$panel" --particles 16 "$@" > "work/threading/$tag-$panel.jsonl"
' _
for panel in 0 1 2 3; do
    uv run --no-project --python "$THREAD_PYTHON" python experiments/thread_bench.py \
        --panel "$panel" --rice --people 50 --screen --particles 16 --repeats 1 \
        > "work/threading/cohort-$panel.jsonl"
done
