"""blunier_check.py - Ranking of February 1956 and August 1972 behind aluminium, for comparison with
Blunier et al. (2026, Space Weather 24, e2025SW004662), who find August 1972 the most severe event behind
4.1 g/cm2 of Al and February 1956 behind 50.1 g/cm2 (whole-body dose equivalent, ICRP 145 phantom, isotropic field,
Tylka & Dietrich Band fits; their "August 1972" is GLE 24 alone).
With the response matrix only (no new simulations), for Al 5-40 g/cm2 and several reconstructions:
  - integral fluence above 10, 30, 100, 300 MeV;
  - BFO absorbed dose and dose equivalent, and mean dose, for each event; ratio 1956/1972;
  - the areal density where the order changes, if it does within 5-40 g/cm2 (log interpolation, no extrapolation).
Writes analysis/blunier_check.csv.  Usage (from the repository root):  python analysis/blunier_check.py"""
import os, sys, csv
import numpy as np
sys.path.insert(0, os.getcwd()); sys.path.insert(0, "analysis")
import evaluate_spectrum as ev
import response_matrix as rm
from spectra import SPECTRA, koldobskiy_sum
from oltaris_larc import flux_integral

T = [5, 10, 20, 30, 40]
OUT = "analysis/blunier_check.csv"


def td_sum(gles, path="analysis/data/tylka_dietrich_band.csv"):
    """Sum of all Tylka-Dietrich components (GLE and ESP) of the given GLEs."""
    rows = [r for r in csv.reader(l for l in open(path) if not l.startswith("#")) if r[0] != "GLE"]
    fs = [ev.band(float(r[2]), float(r[4]), float(r[6]), float(r[8])) for r in rows if int(r[0]) in gles]
    return lambda E: sum(f(E) for f in fs)


def crossover(r):
    """Areal density where log(r) changes sign between grid points, or None."""
    lr = np.log(np.asarray(r))
    for i in range(len(T) - 1):
        if lr[i] * lr[i + 1] < 0:
            f = lr[i] / (lr[i] - lr[i + 1])
            return float(np.exp(np.log(T[i]) + f * (np.log(T[i + 1]) - np.log(T[i]))))
    return None


def pairs():
    L56, _ = flux_integral("LaRC56"); L72, _ = flux_integral("LaRC72")
    return [("TD_GLE5_vs_GLE24", td_sum([5]), td_sum([24])),
            ("TD_GLE5_vs_GLE24+25", td_sum([5]), td_sum([24, 25])),
            ("K21_GLE5_vs_GLE24+25", SPECTRA["kold1956"], SPECTRA["kold1972"]),
            ("K21_GLE5_vs_GLE24", SPECTRA["kold1956"], koldobskiy_sum([24])),
            ("Webber1956_vs_King1972", SPECTRA["webber1956"], SPECTRA["king1972"]),
            ("LaRC1956_vs_LaRC1972", L56, L72)]


def main():
    out = [["pair", "areal_gcm2", "D_BFO_1956_mGy", "D_BFO_1972_mGy", "H_BFO_1956_mSv", "H_BFO_1972_mSv",
            "D_mean_1956_mGy", "D_mean_1972_mGy", "ratio_D_BFO", "ratio_H_BFO", "ratio_D_mean"]]
    summary = [["pair", "Phi30_1956", "Phi30_1972", "Phi100_1956", "Phi100_1972",
                "cross_D_BFO", "cross_H_BFO", "cross_D_mean"]]
    for name, F56, F72 in pairs():
        print(f"\n{name}: Phi(>30) {float(F56(30)):.2e} / {float(F72(30)):.2e} cm^-2, "
              f"Phi(>100) {float(F56(100)):.2e} / {float(F72(100)):.2e}")
        r = {"D": [], "H": [], "M": []}
        for t in T:
            v = [10 * rm.fold(F, "Al", t, q, w) for F in (F56, F72)
                 for (q, w) in (("D", "BFO"), ("H", "BFO"), ("D", "mean"))]
            rr = (v[0] / v[3], v[1] / v[4], v[2] / v[5])
            for k, x in zip("DHM", rr): r[k].append(x)
            out.append([name, t, *[round(x, 2) for x in v], *[round(x, 3) for x in rr]])
            print(f"  Al {t:2d} g/cm2  1956/1972: D_BFO {rr[0]:.3f}  H_BFO {rr[1]:.3f}  D_mean {rr[2]:.3f}")
        c = [crossover(r[k]) for k in "DHM"]
        print("  change of order (g/cm2):", ", ".join("none in 5-40" if x is None else f"{x:.1f}" for x in c))
        summary.append([name, f"{float(F56(30)):.3e}", f"{float(F72(30)):.3e}", f"{float(F56(100)):.3e}",
                        f"{float(F72(100)):.3e}", *["" if x is None else round(x, 1) for x in c]])
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f); w.writerows(out); w.writerow([]); w.writerows(summary)
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()
