"""benchmark_physics.py - NASA benchmark (Webber 1956, 20 g/cm2 Al + 30 g/cm2 water; Heinbockel et al., NASA/TP-2009-215560):
D and H of GATE with QGSP_BIC_EMZ (spe_runs/webber1956_Al20_wide_H) and with a second physics list (argument) against
HZETRN, HETC-HEDS (corrected H) and FLUKA at 0, 5, ..., 30 g/cm2 of water (GATE: mean over +-1 g/cm2).
For each list: GATE / code at each depth, the RMS deviation from FLUKA and from the mean of the three codes, and whether
GATE lies inside the spread of the codes. Code-to-code comparison: it shows which list is closer to the other codes,
not which is closer to measurement.
Writes <base>/benchmark_physics.csv.
Usage (from the repository root):  python analysis/benchmark_physics.py spe_runs/webber1956_Al20_wide_H_FTFP_BERT_EMZ"""
import os, sys, csv
import numpy as np

REF_RUN = ("QGSP_BIC_EMZ", os.environ.get("REF_RUN", "spe_runs/webber1956_Al20_wide_H"))
BENCH = "benchmark/nasa_tp2009_215560_digitized.csv"
CODES = {"D": ("dose_HZETRN_cGy", "dose_HETC_cGy", "dose_FLUKA_cGy"),
         "H": ("H_HZETRN_cSv", "H_HETC_corr_cSv", "H_FLUKA_cSv")}


def at_depths(base, zref):
    """Mean over +-1 g/cm2 around each benchmark depth (0-0.3 g/cm2 at the surface): a single 1 mm voxel of H is
    noisy at depth (rare high-LET fragments)."""
    a = np.genfromtxt(os.path.join(base, "dose_eq_depth.csv"), delimiter=",", names=True)
    z = a["depth_g_cm2"]
    sel = [(z < 0.3) if zr == 0 else ((z >= zr - 1) & (z <= zr + 1)) for zr in zref]
    return {"D": np.array([a["D_cGy"][s].mean() for s in sel]), "H": np.array([a["H_cSv"][s].mean() for s in sel])}


def main():
    test = sys.argv[1] if len(sys.argv) > 1 else "spe_runs/webber1956_Al20_wide_H_FTFP_BERT_EMZ"
    name = os.path.basename(test).replace("webber1956_Al20_wide_H_", "")
    ref = np.genfromtxt(BENCH, delimiter=",", names=True, skip_header=3)
    zr = ref["depth_g_cm2"]
    runs = {REF_RUN[0]: at_depths(REF_RUN[1], zr), name: at_depths(test, zr)}
    rows = []
    for q, cols in CODES.items():
        c = np.vstack([ref[k] for k in cols])            # HZETRN, HETC, FLUKA
        lo, hi, mean = c.min(axis=0), c.max(axis=0), c.mean(axis=0)
        print(f"\n{q}  depth: " + "".join(f"{z:>8.0f}" for z in zr))
        for k, lab in zip(cols, ("HZETRN", "HETC-HEDS", "FLUKA")):
            print(f"   {lab:<15}" + "".join(f"{v:>8.3f}" for v in ref[k]))
        for pl, g in runs.items():
            v = g[q]
            inside = (v >= lo) & (v <= hi)
            rms_fl = np.sqrt(np.mean((v / ref[cols[2]] - 1) ** 2))
            rms_mean = np.sqrt(np.mean((v / mean - 1) ** 2))
            print(f"   {pl:<15}" + "".join(f"{x:>8.3f}" for x in v)
                  + f"   RMS vs FLUKA {100 * rms_fl:4.1f} %, vs code mean {100 * rms_mean:4.1f} %, inside spread {inside.sum()}/{len(v)}")
            print(f"   {'  /code mean':<15}" + "".join(f"{x:>8.3f}" for x in v / mean))
            for z, x, m, l, h, f in zip(zr, v, mean, lo, hi, ref[cols[2]]):
                rows.append([q, pl, z, x, m, l, h, f, x / m, x / f, int(l <= x <= h)])
        dv = runs[name][q] / runs[REF_RUN[0]][q]
        print(f"   {name + '/BIC':<15}" + "".join(f"{x:>8.3f}" for x in dv))
    with open(os.path.join(test, "benchmark_physics.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "physics", "depth_g_cm2", "gate", "code_mean", "code_min", "code_max", "fluka",
                    "gate_over_code_mean", "gate_over_fluka", "inside_spread"])
        w.writerows(rows)
    print(f"\nwrote {test}/benchmark_physics.csv")


if __name__ == "__main__":
    main()
