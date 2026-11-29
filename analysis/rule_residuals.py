"""rule_residuals.py - What Eq. (4) of the article is, and where it fails.
Eq. (4), D_m/D_Al ~ (E_th,m/E_th,Al)^(-gamma(E*)) with E* = sqrt(E_th,m E_th,Al), is the midpoint rule in ln E for
the ratio of transmitted primary fluences, Phi(>E_th,m)/Phi(>E_th,Al) = exp(-int gamma dlnE). This script separates
the two steps for the 58 GLEs of Koldobskiy et al. (2021) and the 59 Tylka & Dietrich fits (Raukunen et al. 2018),
for the eight materials at 5, 10, 20 and 40 g/cm2 (mean dose, response matrix):
  quad = Eq. (4) / exact transmitted-fluence ratio  (error of the midpoint rule only);
  resid = folded dose ratio / Eq. (4)              (dose per transmitted proton behind m relative to Al, plus quad);
and the correlation r(gamma, ln folded ratio).
Writes analysis/rule_residuals.csv.  Usage (from the repository root):  python analysis/rule_residuals.py"""
import os, sys, csv
import numpy as np
sys.path.insert(0, os.getcwd()); sys.path.insert(0, "analysis")
import response_matrix as rm
from evaluate_spectrum import e_th
from gle_table import F as k21_F, T2
from gle_rule_td import load as td_load

MATS = ["POLYETHYLENE", "LITHIUM_HYDRIDE", "WATER", "PLEXIGLASS", "Ti", "Fe", "Cu", "Pb"]
AREALS = [5, 10, 20, 40]
OUT = "analysis/rule_residuals.csv"


def gam(F, E): return float(-(np.log(F(E * 1.05)) - np.log(F(E / 1.05))) / np.log(1.05 ** 2))


def sets():
    return {"K21": {g: (lambda E, g=g: k21_F(E, g)) for g in sorted(T2)}, "TD": td_load()}


def main():
    eth = {(m, t): e_th(m, t) for m in MATS + ["Al"] for t in AREALS}
    out = [["source", "material", "areal", "n_events", "ratio_min", "ratio_max", "gamma_min", "gamma_max", "r_gamma_lnratio",
            "quad_median", "quad_min", "quad_max", "resid_median", "resid_min", "resid_max"]]
    for src, ev in sets().items():
        dAl = {(g, t): rm.fold(F, "Al", t, "D", "mean") for g, F in ev.items() for t in AREALS}
        for m in MATS:
            for t in AREALS:
                ea, em = eth[("Al", t)], eth[(m, t)]
                fo, ru, ex, ga = [], [], [], []
                for g, F in ev.items():
                    gg = gam(F, np.sqrt(ea * em)); ga.append(gg); ru.append((em / ea) ** (-gg))
                    ex.append(float(F(em) / F(ea))); fo.append(rm.fold(F, m, t, "D", "mean") / dAl[(g, t)])
                fo, ru, ex, ga = map(np.array, (fo, ru, ex, ga))
                q, d = ru / ex, fo / ru
                out.append([src, m, t, len(fo), round(fo.min(), 3), round(fo.max(), 3), round(ga.min(), 2), round(ga.max(), 2),
                            round(float(np.corrcoef(ga, np.log(fo))[0, 1]), 3),
                            round(float(np.median(q)), 4), round(q.min(), 4), round(q.max(), 4),
                            round(float(np.median(d)), 3), round(d.min(), 3), round(d.max(), 3)])
                print(f"{src:<4}{m:<16}{t:>3}: r {out[-1][8]:+.3f}  Eq4/exact {out[-1][9]:.4f} ({out[-1][10]:.4f}-{out[-1][11]:.4f})"
                      f"  fold/Eq4 {out[-1][12]:.3f} ({out[-1][13]:.3f}-{out[-1][14]:.3f})")
    with open(OUT, "w", newline="") as f:
        csv.writer(f).writerows(out)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
