"""limit_depth.py - How the areal density for the NASA 30-day BFO limit (250 mGy-Eq, RBE 1.5), and the factor between
spectra, depend on the depth taken for the blood-forming organs. The BFO dose is taken in water windows of 1-3, 2-4,
4-6 (the standard choice), 7-9 and 9-11 g/cm2, for the 1956 spectra (Webber fit, K21 reconstruction, LaRC fit) and
the October 1989 design-reference SPE (K21, GLE 43-45), from the response matrix (normal incidence).
Writes analysis/limit_depth.csv.  Usage (from the repository root):  python analysis/limit_depth.py"""
import os, sys, csv
sys.path.insert(0, os.getcwd()); sys.path.insert(0, "analysis")
import response_matrix as rm
from spectra import SPECTRA
from oltaris_larc import flux_integral
from nasa_limits_thick import tmin, T

WINDOWS = [(1, 3), (2, 4), (4, 6), (7, 9), (9, 11)]
OUT = "analysis/limit_depth.csv"


def main():
    L56, _ = flux_integral("LaRC56")
    spectra = [("webber1956", SPECTRA["webber1956"]), ("kold1956", SPECTRA["kold1956"]), ("LaRC56", L56),
               ("kold1989oct", SPECTRA["kold1989oct"])]
    rows = [["depth_window_gcm2", "spectrum", "material", "min_areal_g_cm2"]]
    for lo, hi in WINDOWS:
        rm.WIN["depth"] = (lo, hi)
        res = {}
        for name, F in spectra:
            for m in ("Al", "POLYETHYLENE", "WATER"):
                tm = tmin([1.5 * 10 * rm.fold(F, m, t, "D", "depth") for t in T])
                res[(name, m)] = tm; rows.append([f"{lo}-{hi}", name, m, tm])
        w = res[("webber1956", "Al")]
        f = lambda s: (f"{float(res[(s, 'Al')]) / float(w):.1f}" if not w.startswith(("<", ">")) else
                       f">{float(res[(s, 'Al')]) / 5:.1f}" if w == "<=5" else "n/a")
        print(f"BFO at {lo}-{hi} g/cm2: Al  Webber {w:>5}  K21 {res[('kold1956', 'Al')]:>5}  LaRC {res[('LaRC56', 'Al')]:>5}"
              f"  (factor K21 {f('kold1956')}, LaRC {f('LaRC56')});  Oct 1989 Al/PE/water "
              f"{res[('kold1989oct', 'Al')]}/{res[('kold1989oct', 'POLYETHYLENE')]}/{res[('kold1989oct', 'WATER')]}")
    rm.WIN.pop("depth", None)
    with open(OUT, "w", newline="") as fo:
        csv.writer(fo).writerows(rows)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
