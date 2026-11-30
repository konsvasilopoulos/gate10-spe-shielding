#!/usr/bin/env bash
# =============================================================================
# run_physics_ftfp.sh - Physics-list check requested by a co-author: FTFP_BERT_EMZ (Bertini cascade below a few GeV,
#   FTF above; electromagnetic option 4) against the production list QGSP_BIC_EMZ (binary cascade; option 4).
#   Production release GATE 10.0.0 (Geant4 11.2.p01): run it in the same environment as the production runs.
#   0. Physics dump (~2 min): 200 protons of 150-170 MeV through 20 g/cm2 PE with each list; the log gets the EM
#      parameters, the EM model table and the hadronic model table, so both the EM option and the cascade models
#      can be read from Geant4 itself -> spe_runs/physics_check/physics_dump_summary.txt
#   1. K21 August 1972, PE, Al and Pb at 20 g/cm2 with FTFP_BERT_EMZ (same set-up, seed and statistics as the
#      production run spe_runs/materials_kold1972 and the QBBC test spe_runs/materials_QBBC_kold1972), no phase space.
#   2. Comparison of D and H (BFO and 0-30 g/cm2) and of the ratios to Al: python analysis/physics_list_check.py
#   Estimated time with JOBS=4: about 20-30 minutes. If interrupted, run again; finished groups are skipped.
# Usage:  bash run_physics_ftfp.sh 2>&1 | tee spe_runs/physics_ftfp.log
# =============================================================================
set -u
cd "$(dirname "$0")"
if command -v caffeinate >/dev/null 2>&1; then caffeinate -i -w $$ & fi
V=$(python -c "from importlib.metadata import version; print(version('opengate'))")
echo "GATE ${V}"
if [ "${V}" != "10.0.0" ]; then echo "[!] the production runs used opengate 10.0.0; activate that environment first"; exit 1; fi
T0=$(date +%s); echo "Start physics-list check: $(date)"
D=spe_runs/physics_check
mkdir -p ${D}

echo "===== 0. Physics dump ====="
for PL in QGSP_BIC_EMZ FTFP_BERT_EMZ; do
    out=${D}/dump_${PL}
    if [ -d ${out} ]; then mkdir -p _to_delete; mv ${out} "_to_delete/dump_${PL}_$(date +%s)"; fi   # never delete
    python run_spectrum.py G4_POLYETHYLENE --areal 20 --spectrum kold1972 --emin 150 --emax 170 --n 200 --seed 1234 \
        --physics ${PL} --dump-physics --no-phsp --source-xy 80 --slab-xy 120 --water-xy 120 --out ${out} > ${D}/dump_${PL}.log 2>&1
    if [ ! -f ${out}/setup.json ]; then echo "[FAIL] ${PL} -> ${D}/dump_${PL}.log"; tail -30 ${D}/dump_${PL}.log; exit 1; fi
    echo "[ok] ${PL}"
done
{
  for PL in QGSP_BIC_EMZ FTFP_BERT_EMZ; do
    L=${D}/dump_${PL}.log
    echo "=================== ${PL} ==================="
    echo "-- EM signatures (option 4: GoudsmitSaunderson msc for e- below 100 MeV, ICRU90 data on; option 0: UrbanMsc)"
    for k in G4EmStandardPhysics_option4 GoudsmitSaunderson WentzelVIUni UrbanMsc "ICRU90" "Use ICRU90"; do
        printf "   %-28s %s lines\n" "${k}" "$(grep -c "${k}" ${L})"
    done
    grep -i "ICRU90" ${L} | head -3 | sed 's/^/   /'
    echo "-- Hadronic inelastic models of protons and neutrons (energy ranges)"
    grep -n -i -E "hadronic processes for|protonInelastic|neutronInelastic|Binary ?Cascade|Bertini|BertiniCascade|FTF|QGS|INCL|PreCompound" ${L} \
        | head -60 | sed 's/^/   /'
  done
} > ${D}/physics_dump_summary.txt
cat ${D}/physics_dump_summary.txt

t=$(date +%s); echo "===== 1. FTFP_BERT_EMZ, K21 1972, PE + Al + Pb, 20 g/cm2 · $(date '+%H:%M') ====="
PHYSICS=FTFP_BERT_EMZ SPECTRUM=kold1972 AREALS="20" MATERIALS="G4_POLYETHYLENE G4_Al G4_Pb" NO_FLUENCE=1 \
    EXTRA_ARGS="--no-phsp" BASE_OVERRIDE=spe_runs/materials_FTFP_BERT_EMZ_kold1972 bash run_materials_spe.sh
echo "      time: $(( ($(date +%s) - t) / 60 )) min"

echo "===== 2. Comparison ====="
python analysis/physics_list_check.py | tee ${D}/physics_list_check.txt
echo "===== End: $(date) · total $(( ($(date +%s) - T0) / 60 )) min ====="
