#!/usr/bin/env bash
# =============================================================================
# run_m6_qstep.sh - Check of the dose-equivalent method (review point M6), GATE 10.1.1 (.venv-gate101).
#   The production runs compute H from the dose-averaged LET of particle and energy classes (35 LET actors).
#   Here the same runs also score Q step by step with the REActor (sum of Edep * Q(L(Z, E)) per step,
#   table from analysis/make_q_table.py), so both methods see the same events.
#   0. Smoke test (~1 min): REActor output exists and every accepted step is scored (coverage = 1).
#   1. K21 August 1972, Al and PE, 20 g/cm2 (the reviewer's configuration).
#   2. King 1972, PE, LiH and water, 20 g/cm2 (largest GATE/HZETRN gap in H; LiH excess over water).
#   3. K21 August 1972, PE 20 g/cm2 with 1 mm production cuts instead of 0.1 mm (cut sensitivity of D and H).
#   Same settings as the production runs (wide geometry, NSCALE 0.5, seed 1234), no phase space.
#   Estimated time with JOBS=4: about 45 minutes. If interrupted, run again; finished groups are skipped.
# Usage:  bash run_m6_qstep.sh 2>&1 | tee spe_runs/m6_qstep.log
# =============================================================================
set -u
cd "$(dirname "$0")"
if command -v caffeinate >/dev/null 2>&1; then caffeinate -i -w $$ & fi
source .venv-gate101/bin/activate
python -c "from importlib.metadata import version; print('GATE', version('opengate'))"
T0=$(date +%s); echo "Start M6 check: $(date)"
QARGS="--no-phsp --q-table tools/q_icrp60_water.txt --q-ones tools/q_ones.txt"

echo "===== 0. Smoke test (1000 protons, 150-170 MeV, PE 20 g/cm2) ====="
out=spe_runs/m6_test/POLYETHYLENE_20/g150-170
if [ -d spe_runs/m6_test ]; then mkdir -p _to_delete; mv spe_runs/m6_test "_to_delete/m6_test_$(date +%s)"; fi   # never delete
mkdir -p spe_runs/m6_test
python run_spectrum.py G4_POLYETHYLENE --areal 20 --spectrum kold1972 --emin 150 --emax 170 --n 1000 --seed 1234 \
    --split --dose-eq --source-xy 80 --slab-xy 120 --water-xy 120 ${QARGS} --out ${out} > spe_runs/m6_test/test.log 2>&1
if [ ! -f ${out}/setup.json ]; then echo "[FAIL] smoke test -> spe_runs/m6_test/test.log"; tail -30 spe_runs/m6_test/test.log; exit 1; fi
ls ${out} | grep -i qstep
python analyze_qstep.py spe_runs/m6_test | tee spe_runs/m6_test/qstep.txt
python - <<'EOF' || exit 1
import csv, sys
r = list(csv.DictReader(open("spe_runs/m6_test/qstep_summary.csv")))
c = float(r[0]["coverage"])
print(f"coverage of accepted steps: {c:.5f}")
if abs(c - 1) > 0.01:
    sys.exit("[FAIL] the REActor does not score every accepted step; stopping before the long runs")
EOF
echo "[ok] smoke test"

t=$(date +%s); echo "===== 1. K21 1972, Al + PE, 20 g/cm2 · $(date '+%H:%M') ====="
SPECTRUM=kold1972 MATERIALS="G4_Al G4_POLYETHYLENE" AREALS="20" NO_FLUENCE=1 EXTRA_ARGS="${QARGS}" \
    BASE_OVERRIDE=spe_runs/m6_qstep_kold1972 bash run_materials_spe.sh
echo "      time: $(( ($(date +%s) - t) / 60 )) min"

t=$(date +%s); echo "===== 2. King 1972, PE + LiH + water, 20 g/cm2 · $(date '+%H:%M') ====="
SPECTRUM=king1972 MATERIALS="G4_POLYETHYLENE G4_LITHIUM_HYDRIDE G4_WATER" AREALS="20" NO_FLUENCE=1 EXTRA_ARGS="${QARGS}" \
    BASE_OVERRIDE=spe_runs/m6_qstep_king1972 bash run_materials_spe.sh
echo "      time: $(( ($(date +%s) - t) / 60 )) min"

t=$(date +%s); echo "===== 3. K21 1972, PE 20 g/cm2, production cut 1 mm · $(date '+%H:%M') ====="
SPECTRUM=kold1972 MATERIALS="G4_POLYETHYLENE" AREALS="20" NO_FLUENCE=1 EXTRA_ARGS="${QARGS} --cut 1.0" \
    BASE_OVERRIDE=spe_runs/m6_qstep_kold1972_cut1 bash run_materials_spe.sh
echo "      time: $(( ($(date +%s) - t) / 60 )) min"

echo "===== Analysis ====="
python analyze_qstep.py spe_runs/m6_qstep_kold1972 spe_runs/m6_qstep_king1972 spe_runs/m6_qstep_kold1972_cut1 \
    | tee spe_runs/m6_qstep_result.txt
echo "===== End M6: $(date) · total $(( ($(date +%s) - T0) / 60 )) min ====="
deactivate
