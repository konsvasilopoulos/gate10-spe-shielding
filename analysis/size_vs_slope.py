"""size_vs_slope.py - Do large GLEs have hard spectra, and does the size of an event predict the PE benefit?
Asvestari et al. (2017) found that all GLEs with an event-integrated neutron-monitor intensity I > 100 %*hr have hard
spectra (F30/F200 = 10-50), while weak events show no clear relation. Here three measures of size are compared with
the PE/Al ratio of the mean dose behind 20 g/cm2 (K21: analysis/fold_gle_scan.csv; Tylka & Dietrich fits:
analysis/gle_rule_td.csv):
  - I (%*hr), Asvestari et al. (2017), Table 1 (analysis/data/asvestari2017_intensity.csv; 48 GLEs);
  - F(>30 MeV) of the reconstruction;
  - BFO dose behind 20 g/cm2 Al (mGy-Eq), as in gle_cumulative.py.
Spearman rank correlations, and the PE/Al range of strong (I > 100 %*hr) and weak events.
Writes analysis/size_vs_slope.csv.  Usage (from the repository root):  python analysis/size_vs_slope.py"""
import os, sys, csv
import numpy as np
sys.path.insert(0, os.getcwd()); sys.path.insert(0, "analysis")

OUT = "analysis/size_vs_slope.csv"


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def load():
    A = {int(r["GLE"]): float(r["I_pct_hr"]) for r in
         csv.DictReader(l for l in open("analysis/data/asvestari2017_intensity.csv") if not l.startswith("#"))}
    K = {int(r["GLE"]): r for r in csv.DictReader(open("analysis/fold_gle_scan.csv"))}
    import response_matrix as rm
    from gle_rule_td import load as td_load
    td = td_load()
    T = {}
    for r in csv.DictReader(open("analysis/gle_rule_td.csv")):
        if r["material"] == "POLYETHYLENE" and r["areal"] == "20":
            g = int(r["GLE"]); F = td[g]
            T[g] = {"PE_Al": float(r["fold_ratio"]), "F30": float(F(30.0)),
                    "BFO": 1.5 * 10 * rm.fold(F, "Al", 20, "D", "BFO")}
    K = {g: {"PE_Al": float(r["PE_Al_20"]), "F30": float(r["F30_cm2"]), "BFO": float(r["BFO_Al20_mGyEq"])} for g, r in K.items()}
    return A, {"K21": K, "TD": T}


def main():
    A, sets = load()
    rows = [["source", "size_measure", "n", "spearman_size_PE_Al", "strong_n", "strong_PE_Al_min", "strong_PE_Al_median",
             "strong_PE_Al_max", "weak_PE_Al_min", "weak_PE_Al_median", "weak_PE_Al_max"]]
    for src, S in sets.items():
        for meas in ("I", "F30", "BFO"):
            g = sorted(set(S) & set(A)) if meas == "I" else sorted(S)
            size = np.array([A[x] if meas == "I" else S[x][meas] for x in g]); pe = np.array([S[x]["PE_Al"] for x in g])
            rho = spearman(size, pe)
            row = [src, meas, len(g), round(rho, 2)]
            if meas == "I":
                s = size > 100
                row += [int(s.sum()), round(pe[s].min(), 2), round(float(np.median(pe[s])), 2), round(pe[s].max(), 2),
                        round(pe[~s].min(), 2), round(float(np.median(pe[~s])), 2), round(pe[~s].max(), 2)]
            else:
                row += [""] * 7
            rows.append(row)
            print(f"{src:<4} size = {meas:<4} n = {len(g):2d}: Spearman(size, PE/Al at 20 g/cm2) = {rho:+.2f}"
                  + (f";  I > 100 %*hr: PE/Al {row[5]:.2f}-{row[7]:.2f} (median {row[6]:.2f}, {row[4]} events), "
                     f"weak: {row[8]:.2f}-{row[10]:.2f} (median {row[9]:.2f})" if meas == "I" else ""))
    with open(OUT, "w", newline="") as f:
        csv.writer(f).writerows(rows)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
