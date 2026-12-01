#!/usr/bin/env bash
# =============================================================================
# run_benchmark_ftfp.sh - NASA benchmark (Webber 1956, 20 g/cm2 Al + 30 g/cm2 water, wide geometry; NASA/TP-2009-215560)
#   with FTFP_BERT_EMZ instead of QGSP_BIC_EMZ, same groups, events and seed as run_dose_eq.sh.
#   Then D and H of both lists against HZETRN, HETC-HEDS and FLUKA: python analysis/benchmark_physics.py
#   GATE 10.0.0 environment. About 15-20 minutes with JOBS=4. If interrupted, run again (finished groups are skipped).
# Usage:  bash run_benchmark_ftfp.sh 2>&1 | tee spe_runs/benchmark_ftfp.log
# =============================================================================
set -u
cd "$(dirname "$0")"
if command -v caffeinate >/dev/null 2>&1; then caffeinate -i -w $$ & fi
V=$(python -c "from importlib.metadata import version; print(version('opengate'))")
echo "GATE ${V}"
if [ "${V}" != "10.0.0" ]; then echo "[!] the production runs used opengate 10.0.0; activate that environment first"; exit 1; fi
JOBS="${JOBS:-4}"
PHYSICS="${PHYSICS:-FTFP_BERT_EMZ}"
BASE="spe_runs/webber1956_Al20_wide_H_${PHYSICS}"
WIDE="--source-xy 80 --slab-xy 120 --water-xy 120"
GROUPS_N="400:2000:1000000 250:400:1000000 170:250:1000000 120:170:1000000 60:120:800000 10:60:800000"
mkdir -p "${BASE}/logs"
export BASE WIDE PHYSICS
T0=$(date +%s); echo "Start: $(date)"

run_group() {
    IFS=: read -r emin emax n <<< "$1"
    out="${BASE}/g${emin}-${emax}"; log="${BASE}/logs/g${emin}-${emax}.log"
    if [ -f "${out}/setup.json" ]; then echo "[skip] ${emin}-${emax} MeV"; return 0; fi
    t0=$(date +%s)
    python run_spectrum.py G4_Al --areal 20 --emin "${emin}" --emax "${emax}" --n "${n}" --seed 1234 --physics "${PHYSICS}" \
        --split --dose-eq --no-phsp ${WIDE} --out "${out}" > "${log}" 2>&1
    if [ -f "${out}/setup.json" ]; then echo "[ok]    ${emin}-${emax} MeV ($(( $(date +%s) - t0 )) s)  $(date '+%H:%M')"
    else echo "[FAIL]  ${emin}-${emax} -> ${log}"; echo "${emin}-${emax}" >> "${BASE}/failed.txt"; fi
}
export -f run_group
rm -f "${BASE}/failed.txt"
for g in ${GROUPS_N}; do echo "$g"; done | xargs -P "${JOBS}" -L 1 bash -c 'run_group "$@"' _
if [ -f "${BASE}/failed.txt" ]; then echo "Failed:"; cat "${BASE}/failed.txt"; exit 1; fi
python analyze_dose_eq.py "${BASE}" > "${BASE}/dose_eq_result.txt" 2>&1
python analysis/benchmark_physics.py "${BASE}" | tee spe_runs/physics_check/benchmark_physics.txt
echo "===== End: $(date) · total $(( ($(date +%s) - T0) / 60 )) min ====="
