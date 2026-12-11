#!/usr/bin/env bash
# From the project checkout, using the sibling rice-data inputs.
set -euo pipefail
cd "$(dirname "$0")/.."
data_python=${DATA_PYTHON:-../rice-data/.venv/bin/python}
model_python=${TSLS_PYTHON:-../tskit-dev/tsls/.venv/bin/python}
mkdir -p work results
"$data_python" experiments/prepare.py
"$data_python" experiments/cohort.py
scripts/beagle.sh
"$data_python" experiments/input_audit.py
"$model_python" experiments/calibrate.py
for scenario in observed observed-borrow thin thin-borrow; do
    "$model_python" experiments/impute.py "$scenario"
done
"$model_python" experiments/beagle_inputs.py
for scenario in thin cohort cohort-thin; do scripts/beagle.sh full 10000 "$scenario"; done
"$model_python" experiments/beagle_calibrate.py
"$model_python" experiments/kinship_control.py
scripts/beagle.sh distant
"$model_python" experiments/wgs_control.py
"$model_python" experiments/coupling.py
"$data_python" experiments/array_emissions.py extract
"$model_python" experiments/array_emissions.py fit
"$model_python" experiments/donor_models.py
"$model_python" experiments/panel_sizes.py
"$data_python" experiments/second_locus.py prepare
"$model_python" experiments/second_locus.py benchmark
"$model_python" experiments/thread.py frozen
"$model_python" experiments/thread.py viterbi
"$model_python" experiments/thread.py viterbi --order reverse
"$model_python" experiments/thread.py viterbi --order shuffle --batch 1
"$model_python" experiments/thread.py viterbi --tie-seed 73
"$model_python" experiments/thread.py viterbi --order reverse --tie-seed 73
"$model_python" experiments/thread.py guided --scenario observed-borrow
"$model_python" experiments/thread.py guided --scenario observed-borrow --strength 0.15
"$model_python" experiments/thread.py patch --scenario observed-borrow
"$model_python" experiments/age_check.py
"$model_python" experiments/full_thread.py
"$model_python" experiments/retrospective.py
"$model_python" experiments/soft_messages.py
"$model_python" experiments/frozen_refit.py
"$model_python" experiments/restore_backbone.py
"$model_python" experiments/batch_effects.py
"$model_python" experiments/guided_cohort.py
"$model_python" experiments/restore_backbone.py --paths-only
TSLS_PYTHON="$model_python" scripts/path-ensemble.sh
"$model_python" experiments/path_convergence.py --draws 32
"$model_python" experiments/evaluate.py
"$model_python" experiments/diagnostics.py
"$model_python" experiments/comparability.py
