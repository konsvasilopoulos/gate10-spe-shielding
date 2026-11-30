"""physics_list_check.py - Hadronic physics list against the production list QGSP_BIC_EMZ, K21 August 1972 spectrum,
PE, Al and Pb at 20 g/cm2 (same geometry, seed and statistics):
  QBBC           (binary cascade for nucleons below ~1.5 GeV, Bertini for pions, standard EM option 0)
  FTFP_BERT_EMZ  (Bertini cascade below a few GeV, FTF above, EM option 4)
For each list: D and H in the BFO window (4-6 g/cm2) and over 0-30 g/cm2, their ratio to QGSP_BIC_EMZ, and the change
of the ratios to Al (the quantity the article reports).
Needs spe_runs/materials_kold1972, spe_runs/materials_QBBC_kold1972, spe_runs/materials_FTFP_BERT_EMZ_kold1972
(dose_eq_depth.csv per configuration, written by compare_materials_spe.py / analyze_dose_eq.py).
Writes analysis/physics_list_check.csv.  Usage (from the repository root):  python analysis/physics_list_check.py"""
import os, csv
import numpy as np

REF = ("QGSP_BIC_EMZ", "spe_runs/materials_kold1972")
TESTS = [("QBBC", "spe_runs/materials_QBBC_kold1972"), ("FTFP_BERT_EMZ", "spe_runs/materials_FTFP_BERT_EMZ_kold1972")]
MATS = ["POLYETHYLENE", "Al", "Pb"]
WINDOWS = {"BFO": (4.0, 6.0), "mean": (0.0, 30.0)}
OUT = "analysis/physics_list_check.csv"


def load(base, mat):
    f = f"{base}/{mat}_20/dose_eq_depth.csv"
    if not os.path.exists(f):
        return None
    a = np.genfromtxt(f, delimiter=",", names=True)
    out = {}
    for w, (lo, hi) in WINDOWS.items():
        m = (a["depth_g_cm2"] >= lo) & (a["depth_g_cm2"] <= hi)
        out[f"D_{w}"], out[f"H_{w}"] = float(a["D_cGy"][m].mean()), float(a["H_cSv"][m].mean())
    return out


def main():
    ref = {m: load(REF[1], m) for m in MATS}
    if any(v is None for v in ref.values()):
        raise SystemExit(f"missing reference runs in {REF[1]}")
    rows = []
    q = [f"{k}_{w}" for w in WINDOWS for k in ("D", "H")]
    print(f"{'list':<15}{'material':<14}" + "".join(f"{x + ' /ref':>12}" for x in q) + "".join(f"{x + ' r/Al':>12}" for x in q))
    for name, base in TESTS:
        t = {m: load(base, m) for m in MATS}
        if any(v is None for v in t.values()):
            print(f"[!] {name}: incomplete ({base})"); continue
        for m in MATS:
            row = {"physics": name, "material": m}
            for k in q:
                row[f"{k}_ratio_to_ref"] = t[m][k] / ref[m][k]
                # change of the ratio to Al: (m/Al)_test / (m/Al)_ref
                row[f"{k}_ratio_to_Al_change"] = (t[m][k] / t["Al"][k]) / (ref[m][k] / ref["Al"][k])
                row[f"{k}_test"], row[f"{k}_ref"] = t[m][k], ref[m][k]
            rows.append(row)
            print(f"{name:<15}{m:<14}" + "".join(f"{row[k + '_ratio_to_ref']:>12.3f}" for k in q)
                  + "".join(f"{row[k + '_ratio_to_Al_change']:>12.3f}" for k in q))
    if rows:
        with open(OUT, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        print("wrote", OUT)


if __name__ == "__main__":
    main()
