"""
analyze_qstep.py - Dose equivalent from the LET classes (as in analyze_dose_eq.py) against the step-by-step
Q weighting of the REActor (run_spectrum.py --dose-eq --q-table ...), for every configuration of a run base.

Usage:  python analyze_qstep.py spe_runs/m6_qstep_kold1972 [spe_runs/m6_qstep_king1972 ...]

Per voxel, with E_tot the total energy deposit and D the dose:
  class method:  H = D [1 + sum_bins E_bin (Q(L_bin) - 1) / E_tot]               (L_bin: dose-averaged LET)
  step method:   H = D [E_tot - E_acc + sum_steps E_step Q(L(Z, E_step))] / E_tot
where E_acc is the deposit of the steps the REActor accepts (hadrons and ions); electrons, photons, neutrons and
mesons keep Q = 1 in both methods. Coverage: sum(E * 1) / E_acc from the table of ones must be 1.
Writes <base>/qstep_summary.csv.
"""
import os, sys, glob, json, csv
import numpy as np

WINDOWS = {"skin": (0.0, 0.3), "BFO": (4.0, 6.0), "mean": (0.0, 30.0)}


def Q_icrp60(L):
    L = np.asarray(L, dtype=float)
    q = np.ones_like(L)
    m = (L >= 10) & (L <= 100)
    q[m] = 0.32 * L[m] - 2.2
    m = L > 100
    q[m] = 300.0 / np.sqrt(L[m])
    return q


def read_mhd(path):
    hdr = {}
    for line in open(path):
        if "=" in line:
            k, v = line.split("=", 1)
            hdr[k.strip()] = v.strip()
    dt = np.dtype({"MET_DOUBLE": "f8", "MET_FLOAT": "f4"}[hdr["ElementType"]])
    dt = dt.newbyteorder(">" if hdr.get("BinaryDataByteOrderMSB", "False").lower() == "true" else "<")
    dims = [int(x) for x in hdr["DimSize"].split()]
    arr = np.fromfile(os.path.join(os.path.dirname(path), hdr["ElementDataFile"]), dtype=dt).astype(float)
    if sorted(dims)[:2] != [1, 1]:
        arr = arr.reshape(dims[2], dims[1], dims[0]).sum(axis=(1, 2))
    return arr, float(hdr["ElementSpacing"].split()[2])


def one(pattern):
    f = sorted(glob.glob(pattern))
    if len(f) != 1:
        raise FileNotFoundError(f"{pattern}: {len(f)} files")
    return read_mhd(f[0])[0]


def config(cdir):
    D = Hc = Hs = Ea = cov_n = cov_d = None
    for d in sorted(glob.glob(os.path.join(cdir, "g*"))):
        sj = os.path.join(d, "setup.json")
        if not os.path.exists(sj):
            print(f"[!] {d}: no setup.json"); continue
        s = json.load(open(sj))
        mat = s["material"]
        f = s["group_fluence_cm2"] * s["source_area_cm2"] / s["n"] * 100          # -> cGy (cSv)
        dose, dz = read_mhd(os.path.join(d, f"dose_{mat}_dose.mhd"))
        edep, _ = read_mhd(os.path.join(d, f"dose_{mat}_edep.mhd"))
        extra = np.zeros_like(dose)
        for npath in sorted(glob.glob(os.path.join(d, "let_*numerator*.mhd"))):
            num, _ = read_mhd(npath); den, _ = read_mhd(npath.replace("numerator", "denominator"))
            with np.errstate(divide="ignore", invalid="ignore"):
                Lbar = np.where(den > 0, num / den, 0.0)
            extra += den * (Q_icrp60(Lbar) - 1.0)
        nQ = one(os.path.join(d, "qstep_Q*numerator*.mhd")); dQ = one(os.path.join(d, "qstep_Q*denominator*.mhd"))
        n1 = one(os.path.join(d, "qstep_ones*numerator*.mhd")); d1 = one(os.path.join(d, "qstep_ones*denominator*.mhd"))
        with np.errstate(divide="ignore", invalid="ignore"):
            hc = dose * (1 + np.where(edep > 0, extra / edep, 0))
            hs = dose * np.where(edep > 0, (edep - dQ + nQ) / edep, 1)
            ea = np.where(edep > 0, dQ / edep, 0)
        add = lambda a, b: b if a is None else a + b
        D, Hc, Hs = add(D, dose * f), add(Hc, hc * f), add(Hs, hs * f)
        Ea = add(Ea, ea * dose * f)
        cov_n, cov_d = add(cov_n, n1), add(cov_d, d1)
    z = (np.arange(len(D)) + 0.5) * dz / 10
    out = {"coverage": float(cov_n.sum() / cov_d.sum())}
    for w, (lo, hi) in WINDOWS.items():
        m = (z >= lo) & (z <= hi) if w != "skin" else z < hi
        out[w] = dict(D=D[m].mean(), Hc=Hc[m].mean(), Hs=Hs[m].mean(), acc=Ea[m].sum() / D[m].sum())
    return out


def main():
    rows = [["base", "config", "window", "D_cGy", "H_class_cSv", "H_step_cSv", "step_over_class", "Q_class", "Q_step",
             "dose_share_scored", "coverage"]]
    for base in sys.argv[1:]:
        for cdir in sorted(glob.glob(os.path.join(base, "*_*"))):
            if not os.path.isdir(cdir) or cdir.endswith("logs"):
                continue
            try:
                r = config(cdir)
            except (FileNotFoundError, TypeError) as e:
                print(f"[!] {cdir}: {e}"); continue
            name = os.path.basename(cdir)
            print(f"\n{base} / {name}   (coverage of accepted steps: {r['coverage']:.5f})")
            print(f"{'window':<6}{'D (cGy)':>10}{'H class':>10}{'H step':>10}{'step/class':>12}{'Q class':>9}{'Q step':>8}{'scored':>8}")
            for w in WINDOWS:
                v = r[w]
                print(f"{w:<6}{v['D']:>10.3f}{v['Hc']:>10.3f}{v['Hs']:>10.3f}{v['Hs'] / v['Hc']:>12.3f}"
                      f"{v['Hc'] / v['D']:>9.3f}{v['Hs'] / v['D']:>8.3f}{v['acc']:>8.3f}")
                rows.append([base, name, w, v["D"], v["Hc"], v["Hs"], v["Hs"] / v["Hc"], v["Hc"] / v["D"], v["Hs"] / v["D"],
                             v["acc"], r["coverage"]])
        with open(os.path.join(base, "qstep_summary.csv"), "w", newline="") as fo:
            csv.writer(fo).writerows([rows[0]] + [x for x in rows[1:] if x[0] == base])
        print(f"\nwrote {base}/qstep_summary.csv")


if __name__ == "__main__":
    main()
