#!/usr/bin/env bash
# =============================================================================
# run_blind_materials.sh - Blind test of the threshold method (analysis/threshold_method.py) with three materials that
#   are not among the nine of the article and were not used to fit k(E): graphite (no hydrogen), silicon dioxide
#   (oxide, a proxy for regolith) and Kapton (polyimide film of spacecraft blankets).
#   Response matrix as for lithium hydride and water (run_set8_lih_water_rm.sh): 25 windows 30-5000 MeV, 80000 events
#   per window, logflat, wide geometry, QGSP_BIC_EMZ, GATE 10.0.0, no phase space.
#   0. Check (~10 s): Geant4 density and I-value of the three materials (the slab thickness uses the density in
#      run_spectrum.py; a mismatch would change the areal density, so the script stops).
#   1. 10 and 20 g/cm2 -> spe_runs/response_matrix_blind            (the main test; about 1.5 h)
#   2. 30 and 40 g/cm2 -> spe_runs/response_matrix_blind_thick      (about 1.5 h)
#   3. 5 g/cm2         -> spe_runs/response_matrix_blind            (about 40 min)
#   4. python analysis/threshold_method.py blind
#   About 3.5-4 h with JOBS=4. If interrupted, run again; finished windows are skipped. Steps 2-3 can be skipped with
#   STEPS="1" (then step 4 uses what exists).
# Usage:  bash run_blind_materials.sh 2>&1 | tee spe_runs/blind_materials.log
# =============================================================================
set -u
cd "$(dirname "$0")"
if command -v caffeinate >/dev/null 2>&1; then caffeinate -i -w $$ & fi
V=$(python -c "from importlib.metadata import version; print(version('opengate'))")
echo "GATE ${V}"
if [ "${V}" != "10.0.0" ]; then echo "[!] the production runs used opengate 10.0.0; activate that environment first"; exit 1; fi
STEPS="${STEPS:-1 2 3}"
MATS="G4_GRAPHITE G4_SILICON_DIOXIDE G4_KAPTON"
W="30:36.8:80000 36.8:45.2:80000 45.2:55.4:80000 55.4:68:80000 68:83.5:80000 83.5:102.4:80000 102.4:125.7:80000 125.7:154.2:80000 154.2:189.2:80000 189.2:232.2:80000 232.2:284.9:80000 284.9:349.6:80000 349.6:429:80000 429:526.4:80000 526.4:646:80000 646:792.7:80000 792.7:972.7:80000 972.7:1193.6:80000 1193.6:1464.6:80000 1464.6:1797.2:80000 1797.2:2205.3:80000 2205.3:2706.1:80000 2706.1:3320.6:80000 3320.6:4074.7:80000 4074.7:5000:80000"
T0=$(date +%s); echo "Start: $(date)"

echo "===== 0. Geant4 density and I-value ====="
python - <<'EOF' || exit 1
import sys
src = open("run_spectrum.py").read()
DENSITY = {}
exec(src[src.index("DENSITY = {"):src.index("}", src.index("DENSITY = {")) + 1])   # the DENSITY dict only
try:
    import opengate_core as g4
    nist = g4.G4NistManager.Instance()
except Exception as e:
    print(f"[i] could not open the Geant4 material database ({e}); continuing"); sys.exit(0)
G_CM3, EV = 6.241509074460763e+18, 1e-6          # CLHEP units of g/cm3 and eV
bad = False
for n in ("G4_GRAPHITE", "G4_SILICON_DIOXIDE", "G4_KAPTON", "G4_Al", "G4_POLYETHYLENE"):
    m = nist.FindOrBuildMaterial(n)
    try: rho = m.GetDensity() / G_CM3
    except Exception: rho = float("nan")
    try: I = m.GetIonisation().GetMeanExcitationEnergy() / EV
    except Exception: I = float("nan")
    flag = ""
    if rho == rho and abs(rho / DENSITY[n] - 1) > 1e-3: flag, bad = "  <-- density differs from run_spectrum.py", True
    print(f"  {n:<20} density {rho:.4f} g/cm3 (run_spectrum.py {DENSITY[n]}), I = {I:.1f} eV{flag}")
if bad: sys.exit("[FAIL] fix DENSITY in run_spectrum.py before running")
EOF

if [[ " ${STEPS} " == *" 1 "* ]]; then
t=$(date +%s); echo "===== 1. 10 and 20 g/cm2 · $(date '+%H:%M') ====="
SPECTRUM=logflat NSCALE=1 AREALS="10 20" NO_FLUENCE=1 EXTRA_ARGS="--no-phsp" BASE_OVERRIDE=spe_runs/response_matrix_blind \
GROUPS_N_OVERRIDE="$W" MATERIALS="${MATS}" bash run_materials_spe.sh 2>&1 | tee spe_runs/blind_step1.log | grep --line-buffered -E "\[ok\]|FAIL"
echo "      time: $(( ($(date +%s) - t) / 60 )) min"
fi
if [[ " ${STEPS} " == *" 2 "* ]]; then
t=$(date +%s); echo "===== 2. 30 and 40 g/cm2 · $(date '+%H:%M') ====="
SPECTRUM=logflat NSCALE=1 AREALS="30 40" NO_FLUENCE=1 EXTRA_ARGS="--no-phsp" BASE_OVERRIDE=spe_runs/response_matrix_blind_thick \
GROUPS_N_OVERRIDE="$W" MATERIALS="${MATS}" bash run_materials_spe.sh 2>&1 | tee spe_runs/blind_step2.log | grep --line-buffered -E "\[ok\]|FAIL"
echo "      time: $(( ($(date +%s) - t) / 60 )) min"
fi
if [[ " ${STEPS} " == *" 3 "* ]]; then
t=$(date +%s); echo "===== 3. 5 g/cm2 · $(date '+%H:%M') ====="
SPECTRUM=logflat NSCALE=1 AREALS="5" NO_FLUENCE=1 EXTRA_ARGS="--no-phsp" BASE_OVERRIDE=spe_runs/response_matrix_blind \
GROUPS_N_OVERRIDE="$W" MATERIALS="${MATS}" bash run_materials_spe.sh 2>&1 | tee spe_runs/blind_step3.log | grep --line-buffered -E "\[ok\]|FAIL"
echo "      time: $(( ($(date +%s) - t) / 60 )) min"
fi

echo "===== 4. Blind test ====="
python analysis/threshold_method.py blind | tee spe_runs/blind_materials_result.txt
echo "===== End: $(date) · total $(( ($(date +%s) - T0) / 60 )) min ====="
