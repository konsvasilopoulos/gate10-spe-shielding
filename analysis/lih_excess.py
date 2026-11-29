"""lih_excess.py - Where does the higher dose equivalent behind LiH than behind water (same thresholds, same dose)
come from?  For each spectrum, behind 20 g/cm2 of LiH, water and PE:
  - forward neutron fluence at the shield/water plane (total, > 1, > 10, > 20 MeV), from spe_fluence_plane.csv;
  - D, H and the contribution of each particle class to H - D at the BFO depth (4-6 g/cm2) and over 0-30 g/cm2,
    from dose_eq_depth.csv (analyze_dose_eq.py).
Needs the run directories spe_runs/<base>/<material>_20/ (Zenodo dataset).
Writes analysis/lih_excess.csv.  Usage (from the repository root):  python analysis/lih_excess.py"""
import os, csv
import numpy as np

BASES = {"king1972": "materials_king1972", "kold1972": "materials_kold1972", "kold1956": "materials_kold1956",
         "kold1989": "materials_kold1989", "webber1956": "materials"}
MATS = ["LITHIUM_HYDRIDE", "WATER", "POLYETHYLENE"]
OUT = "analysis/lih_excess.csv"


def fluence(path):
    r = list(csv.DictReader(open(path)))
    lo = np.array([float(x["E_low_MeV"]) for x in r]); w = np.array([float(x["E_high_MeV"]) for x in r]) - lo
    n = np.array([float(x["neutron_fwd_per_cm2_MeV"]) for x in r]) * w
    return {f"n_gt{e}": float(n[lo >= e].sum()) for e in (0, 1, 10, 20)}


def dose_eq(path):
    r = list(csv.DictReader(open(path)))
    z = np.array([float(x["depth_g_cm2"]) for x in r])
    out = {}
    for win, sel in (("BFO", (z >= 4) & (z <= 6)), ("mean", z <= 30)):
        D = np.mean([float(x["D_cGy"]) for x, s in zip(r, sel) if s])
        H = np.mean([float(x["H_cSv"]) for x, s in zip(r, sel) if s])
        out[f"D_{win}"], out[f"H_{win}"] = D, H
        for k in r[0]:
            if k.startswith("dH_"):
                out[f"{k[3:-4]}_{win}"] = np.mean([float(x[k]) for x, s in zip(r, sel) if s])
    return out


def main():
    rows = []
    for sp, base in BASES.items():
        for m in MATS:
            d = f"spe_runs/{base}/{m}_20"
            if not os.path.exists(f"{d}/dose_eq_depth.csv"):
                continue
            row = {"spectrum": sp, "material": m}
            if os.path.exists(f"{d}/spe_fluence_plane.csv"):
                row.update(fluence(f"{d}/spe_fluence_plane.csv"))
            row.update(dose_eq(f"{d}/dose_eq_depth.csv"))
            rows.append(row)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("spectrum", "material"), k))
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(f"{'spectrum':<11}{'n>10 LiH/water':>16}{'H LiH/water BFO':>17}{'(H-D) excess BFO':>18}  share of excess: alpha, Z>=3, p, d")
    for sp in BASES:
        L = next((r for r in rows if r["spectrum"] == sp and r["material"] == "LITHIUM_HYDRIDE"), None)
        W = next((r for r in rows if r["spectrum"] == sp and r["material"] == "WATER"), None)
        if not (L and W):
            continue
        ex = (L["H_BFO"] - L["D_BFO"]) - (W["H_BFO"] - W["D_BFO"])
        sh = [(L[f"{k}_BFO"] - W[f"{k}_BFO"]) / ex for k in ("alpha", "rest", "proton", "deuteron")]
        nr = L["n_gt10"] / W["n_gt10"] if "n_gt10" in L and "n_gt10" in W else float("nan")
        print(f"{sp:<11}{nr:>16.2f}{L['H_BFO'] / W['H_BFO']:>17.3f}{ex:>18.3f}  " + ", ".join(f"{x:.2f}" for x in sh))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
