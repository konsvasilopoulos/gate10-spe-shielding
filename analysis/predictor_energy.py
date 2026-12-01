"""predictor_energy.py - Which single energy best predicts the BFO dose behind a shield?
For each material and areal density (response matrix folded with 117 GLE spectra, analysis/threshold_method_folds.csv):
  E_opt : the energy E at which D_BFO / Phi(>E) varies least over the spectra (proportional predictor, as the 'pivot
          energy' of Guo et al. 2019 and Liu et al. 2024, but with the integral fluence), compared with the CSDA threshold E_th;
  scatter of the threshold method k(E_th) Phi(>E_th) (one curve for all materials, threshold_method_k.csv);
  scatter of log-linear regressions on Phi(>E) at fixed E = 30, 60, 100, 200 MeV (as Kim et al. 2009, 2017).
Writes analysis/predictor_energy.csv.  Usage (from the repository root):  python analysis/predictor_energy.py"""
import os, sys, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import threshold_method as tm

def main():
    specs = tm.gle_spectra(); D = tm.fold_all(specs, tm.MATS, tm.AREALS, tm.FOLDS); c = tm.load_k(); S = list(specs)
    Eg = np.geomspace(30, 800, 120); F = np.array([[float(specs[s](E)) for E in Eg] for s in S])
    rows = []
    print(f"{'material':<16}{'g/cm2':>6}{'E_th':>6}{'E_opt':>7}{'E_opt/E_th':>11}{'sd(Eopt)%':>10}{'method rms%':>12}   fixed-E log-linear sd% (30/60/100/200 MeV)")
    for m in tm.MATS:
        for t in tm.AREALS:
            d = np.array([D[(s, m, t)][0] for s in S]); ld = np.log(d)
            sd = np.array([np.std(ld - np.log(F[:, j])) for j in range(len(Eg))]); j = int(np.argmin(sd)); Eth = tm.e_th(m, t)
            pred = np.array([tm.predict(c["BFO"], specs[s], m, t) for s in S]); rms = np.sqrt(np.mean(np.log(d / pred) ** 2))
            fixed = []
            for E in (30, 60, 100, 200):
                x = np.log([float(specs[s](E)) for s in S]); b = np.polyfit(x, ld, 1); fixed.append(np.std(ld - np.polyval(b, x), ddof=2))
            rows.append(dict(material=m, areal=t, E_th=Eth, E_opt=Eg[j], ratio=Eg[j] / Eth, sd_Eopt=sd[j], rms_method=rms,
                             sd_fixed30=fixed[0], sd_fixed60=fixed[1], sd_fixed100=fixed[2], sd_fixed200=fixed[3]))
            print(f"{m:<16}{t:>6}{Eth:6.0f}{Eg[j]:7.0f}{Eg[j] / Eth:11.2f}{100 * sd[j]:10.1f}{100 * rms:12.1f}   " + " / ".join(f"{100 * v:.0f}" for v in fixed))
    thick = [r for r in rows if r["areal"] >= 10]
    print(f"\nE_opt/E_th at 10-40 g/cm2: median {np.median([r['ratio'] for r in thick]):.2f}, range {min(r['ratio'] for r in thick):.2f}-{max(r['ratio'] for r in thick):.2f}")
    print(f"scatter (ln units, ~fraction): method median {np.median([r['rms_method'] for r in thick]):.3f}; best fixed energy median "
          f"{np.median([min(r['sd_fixed30'], r['sd_fixed60'], r['sd_fixed100'], r['sd_fixed200']) for r in thick]):.3f}; Phi100 median "
          f"{np.median([r['sd_fixed100'] for r in thick]):.3f}")
    with open("analysis/predictor_energy.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("wrote analysis/predictor_energy.csv")

if __name__ == "__main__":
    main()
