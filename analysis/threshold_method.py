"""threshold_method.py - Shielding of a solar-particle-event proton spectrum from its integral fluence and a range table,
without transport and without the response matrix.

  E_th(m, t)  = energy whose CSDA range in material m equals the areal density t (PSTAR, or Bethe-scaled PSTAR)
  D_BFO(m, t) ~ k(E_th) * Phi(>E_th)                                  dose at the BFO depth (4-6 g/cm2 of water)
  k(E)        = exp(a ln^2 E + b ln E + c)                            one curve for all materials (E in MeV, k in cGy cm2)
  equal protection:  t_m / t_Al = R_m(E) / R_Al(E)                    independent of the spectrum
  equal mass:        D_m / D_Al ~ (E_th,m / E_th,Al)^(-gamma(E*))     Eq. (4) of the article
  NASA 30-day limit: 1.5 k(E_lim) Phi(>E_lim) = 250 mGy-Eq  ->  t_m = R_m(E_lim) for every material

k(E) is fitted to the GATE response matrix (analysis/response_matrix.npz: slab, normal incidence, QGSP_BIC_EMZ) folded with
117 reconstructed GLE spectra (58 Koldobskiy et al. 2021, 59 Tylka & Dietrich / Raukunen et al. 2018), nine materials and
5-40 g/cm2. It inherits the geometry of the matrix. It holds best at 10-40 g/cm2 and for spectra with gamma <~ 4.

Commands (from the repository root):
  python analysis/threshold_method.py fit       fit k_BFO and k_mean and test them: in-sample, leave one material out,
                                                Koldobskiy <-> Tylka-Dietrich, HZETRN (OLTARIS), NASA limit of the named
                                                spectra, equal-protection ratios -> analysis/threshold_method_k.csv,
                                                analysis/threshold_method_tests.txt (folds cached in
                                                analysis/threshold_method_folds.csv, ~2 min the first time)
  python analysis/threshold_method.py blind     same tests, with k fixed, for materials that were not fitted
                                                (run_blind_materials.sh: graphite, SiO2, Kapton) -> also writes
                                                analysis/response_matrix_blind.npz and analysis/threshold_method_blind.txt
  python analysis/threshold_method.py estimate --spectrum kold1972 | --gle 24 [--materials Al POLYETHYLENE ...]
                                                the method for one spectrum (any material with a table pstar/G4_<m>.txt)
"""
import os, sys, csv, glob, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]; os.chdir(ROOT)
import response_matrix as rm
import gle_table as gt
from gle_rule_td import load as td_load
from spectra import SPECTRA

MATS = ["POLYETHYLENE", "LITHIUM_HYDRIDE", "WATER", "PLEXIGLASS", "Al", "Ti", "Fe", "Cu", "Pb"]
BLIND = ["GRAPHITE", "SILICON_DIOXIDE", "KAPTON"]
AREALS = [5, 10, 20, 30, 40]
FOLDS, KOUT = "analysis/threshold_method_folds.csv", "analysis/threshold_method_k.csv"
LIMIT, RBE = 250.0, 1.5
Q = {"BFO": 0, "mean": 1}


# ------------------------------------------------------------------ range tables and spectra
_R = {}
def table(m):
    if m not in _R:
        a = np.array([[float(x) for x in l.split()] for l in open(f"pstar/G4_{m}.txt") if len(l.split()) == 7])
        _R[m] = (np.log(a[:, 0]), np.log(a[:, 4]))
    return _R[m]

def csda_range(m, E):
    lE, lR = table(m); return float(np.exp(np.interp(np.log(E), lE, lR)))

def e_th(m, t):
    lE, lR = table(m); return float(np.exp(np.interp(np.log(t), lR, lE)))

def gle_spectra():
    s = {f"K21_{g}": (lambda E, g=g: gt.F(E, g)) for g in gt.T2 if gt.valid(g)}
    s.update({f"TD_{g}": f for g, f in td_load().items()})
    return s

def gamma(F, E):
    return float(-(np.log(F(E * 1.05)) - np.log(F(E / 1.05))) / np.log(1.05 ** 2))


# ------------------------------------------------------------------ the method
def k_of(c, E):
    return float(np.exp(np.polyval(c, np.log(E))))

def predict(c, F, m, t):
    """Dose (cGy) in the window of c at areal density t of material m."""
    E = e_th(m, t); return k_of(c, E) * float(F(E))

def e_lim(c, F, limit=LIMIT, rbe=RBE):
    """Energy at which rbe * k(E) * Phi(>E) (mGy-Eq) falls to the limit."""
    E = np.geomspace(30, 3000, 6000); g = rbe * 10 * np.array([k_of(c, e) for e in E]) * F(E)
    if g[0] < limit: return None
    i = np.where(g < limit)[0]
    if len(i) == 0: return None
    i = i[0]
    return float(np.exp(np.interp(np.log(limit), [np.log(g[i]), np.log(g[i - 1])], [np.log(E[i]), np.log(E[i - 1])])))

def load_k():
    r = {row["window"]: [float(row["a"]), float(row["b"]), float(row["c"])] for row in csv.DictReader(open(KOUT))}
    return {w: np.array(v) for w, v in r.items()}


# ------------------------------------------------------------------ folds (response matrix) and fit
def fold_all(specs, mats, areals, cache=None):
    D = {}
    if cache and os.path.exists(cache):
        for r in csv.DictReader(open(cache)):
            D[(r["spectrum"], r["material"], int(r["areal"]))] = (float(r["D_BFO_cGy"]), float(r["D_mean_cGy"]))
    todo = [(s, m, t) for s in specs for m in mats for t in areals if (s, m, t) not in D and f"D_{m}_{t}" in rm._M]
    for s, m, t in todo:
        D[(s, m, t)] = (rm.fold(specs[s], m, t, "D", "BFO"), rm.fold(specs[s], m, t, "D", "mean"))
    if cache and todo:
        with open(cache, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["spectrum", "material", "areal", "D_BFO_cGy", "D_mean_cGy"])
            for (s, m, t), v in sorted(D.items()): w.writerow([s, m, t, f"{v[0]:.6e}", f"{v[1]:.6e}"])
    return D

def fit_k(D, specs, mats, q, areals=AREALS):
    X, Y = [], []
    for m in mats:
        for t in areals:
            E = e_th(m, t); ks = [D[(s, m, t)][Q[q]] / float(specs[s](E)) for s in specs if (s, m, t) in D]
            if ks: X.append(np.log(E)); Y.append(np.log(np.median(ks)))
    return np.polyfit(X, Y, 2)

def errors(c, D, specs, m, t, q):
    E = e_th(m, t); k = k_of(c, E)
    return np.array([k * float(specs[s](E)) / D[(s, m, t)][Q[q]] - 1 for s in specs if (s, m, t) in D])

def summ(e):
    return (f"median {100 * np.median(e):+5.1f} %, 5-95 % {100 * np.percentile(e, 5):+5.1f}/{100 * np.percentile(e, 95):+5.1f} %, "
            f"within 10 %: {100 * np.mean(np.abs(e) < 0.1):3.0f} %")

def t_limit_folded(D, s, m, q="BFO"):
    b = np.array([RBE * 10 * D[(s, m, t)][Q[q]] for t in AREALS])
    if not (b[0] > LIMIT > b[-1]): return None
    i = int(np.where(b <= LIMIT)[0][0])
    return float(np.exp(np.interp(np.log(LIMIT), [np.log(b[i]), np.log(b[i - 1])], [np.log(AREALS[i]), np.log(AREALS[i - 1])])))

def equal_protection(D, specs, m, tA, q="BFO"):
    out = []
    for s in specs:
        if (s, "Al", tA) not in D or any((s, m, t) not in D for t in AREALS): continue
        dA = D[(s, "Al", tA)][Q[q]]; ld = np.log([D[(s, m, t)][Q[q]] for t in AREALS])
        if ld[-1] < np.log(dA) < ld[0]:
            out.append(float(np.exp(np.interp(np.log(dA), ld[::-1], np.log(AREALS)[::-1]))) / tA)
    return np.array(out)


def report_material_tests(c, D, specs, mats, out, label):
    for q in ("BFO", "mean"):
        out.append(f"\n[{q}] {label}: k(E_th) Phi(>E_th) / folded - 1, over the spectra")
        for m in mats:
            line = []
            for t in AREALS:
                if (next(iter(specs)), m, t) not in D: continue
                e = errors(c[q], D, specs, m, t, q)
                line.append(f"{t:>2}: {100 * np.median(e):+5.1f} [{100 * np.percentile(e, 5):+4.0f},{100 * np.percentile(e, 95):+4.0f}]")
            out.append(f"  {m:<16}" + "  ".join(line))
        for lab, ts in (("10-40 g/cm2", [10, 20, 30, 40]), ("5 g/cm2", [5])):
            e = [errors(c[q], D, specs, m, t, q) for m in mats for t in ts if (next(iter(specs)), m, t) in D]
            if e: out.append(f"  ALL {lab:<12} {summ(np.concatenate(e))}")


# ------------------------------------------------------------------ commands
def cmd_fit():
    if not rm._M: rm._M.update(dict(np.load(rm.OUT)))
    specs = gle_spectra(); D = fold_all(specs, MATS, AREALS, FOLDS)
    c = {q: fit_k(D, specs, MATS, q) for q in Q}
    with open(KOUT, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["window", "a", "b", "c", "note"])
        for q in Q: w.writerow([q] + [f"{x:.6f}" for x in c[q]] + ["k = exp(a ln^2 E + b ln E + c), E in MeV, k in cGy cm2"])
    out = [f"k(E) fitted to {len(specs)} spectra x {len(MATS)} materials x {AREALS} g/cm2 (median over spectra)"]
    for q in Q:
        out.append(f"  k_{q}: a={c[q][0]:.4f} b={c[q][1]:.4f} c={c[q][2]:.4f};  " +
                   ", ".join(f"k({E})={k_of(c[q], E):.3e}" for E in (50, 100, 150, 200, 300)) + " cGy cm2")
    report_material_tests(c, D, specs, MATS, out, "in-sample")
    # leave one material out
    out.append("\nLeave one material out (k fitted to the other eight)")
    for q in Q:
        e_all = {g: [] for g in ("10-40", "5")}
        for m in MATS:
            cl = fit_k(D, specs, [x for x in MATS if x != m], q)
            e10 = np.concatenate([errors(cl, D, specs, m, t, q) for t in (10, 20, 30, 40)]); e5 = errors(cl, D, specs, m, 5, q)
            e_all["10-40"].append(e10); e_all["5"].append(e5)
            out.append(f"  [{q}] {m:<16} 10-40: {summ(e10)}")
        for g, v in e_all.items(): out.append(f"  [{q}] ALL {g:<6} {summ(np.concatenate(v))}")
    # one set of reconstructions -> the other
    K = {s: f for s, f in specs.items() if s.startswith("K21")}; T = {s: f for s, f in specs.items() if s.startswith("TD")}
    out.append("\nFit on one set of reconstructions, test on the other (10-40 g/cm2)")
    for q in Q:
        cK, cT = fit_k(D, K, MATS, q), fit_k(D, T, MATS, q)
        eK = np.concatenate([errors(cK, D, T, m, t, q) for m in MATS for t in (10, 20, 30, 40)])
        eT = np.concatenate([errors(cT, D, K, m, t, q) for m in MATS for t in (10, 20, 30, 40)])
        out.append(f"  [{q}] K21 -> T&D: {summ(eK)}  |  T&D -> K21: {summ(eT)}")
    # equal protection
    out.append("\nEqual protection (BFO dose): areal density relative to Al, over the spectra, against R_m(E_th,Al)/t_Al")
    for tA in (10, 20, 30):
        for m in MATS:
            if m == "Al": continue
            r = equal_protection(D, specs, m, tA)
            if len(r): out.append(f"  t_Al={tA:>2} {m:<16} n={len(r):3d} median {np.median(r):.3f} (5-95 % {np.percentile(r, 5):.3f}-"
                                  f"{np.percentile(r, 95):.3f})   CSDA {csda_range(m, e_th('Al', tA)) / tA:.3f}")
    # HZETRN
    out.append("\nIndependent check: BFO dose behind 20 g/cm2 against HZETRN (OLTARIS, 5 g/cm2 of water)")
    names = {"King72": "king1972", "Kold72": "kold1972", "Webber56": "webber1956"}; mm = {"Al": "Al", "PE": "POLYETHYLENE", "Pb": "Pb"}
    for r in csv.DictReader(open("analysis/oltaris_compare.csv")):
        if not r["point"].startswith("20 + water 5") or r["spectrum"] not in names: continue
        F = SPECTRA[names[r["spectrum"]]]; m = mm[r["material"]]; p = 10 * predict(c["BFO"], F, m, 20)
        hz, ga = float(r["OLTARIS_D_mGy"]), float(r["GATE_D_mGy"])
        out.append(f"  {r['spectrum']:<9}{r['material']:<3} method/HZETRN {p / hz:.3f}   GATE/HZETRN {ga / hz:.3f}   gamma(E_th)={gamma(F, e_th(m, 20)):.1f}")
    # NASA limit
    out.append("\nNASA 30-day BFO limit: areal density R_m(E_lim) against the response matrix")
    tab = {(r["spectrum"], r["material"]): r["min_areal_g_cm2"] for r in csv.DictReader(open("analysis/nasa_limits_thick.csv"))}
    for sp in [x for x in ("kold1956", "webber1956", "kold1972", "king1972", "kold1989", "kold1989oct") if x in SPECTRA]:
        El = e_lim(c["BFO"], SPECTRA[sp])
        out.append(f"  {sp:<12} E_lim {El:5.0f} MeV, Phi(>E_lim) {float(SPECTRA[sp](El)):.2e} cm^-2:  " +
                   "  ".join(f"{m[:4]} {csda_range(m, El):4.1f}/{tab.get((sp, m), '?')}" for m in MATS))
    d = {m: [] for m in MATS}
    for s in specs:
        El = e_lim(c["BFO"], specs[s])
        for m in MATS:
            tl = t_limit_folded(D, s, m)
            if tl and El: d[m].append(csda_range(m, El) - tl)
    out.append("  all GLE spectra with the limit inside 5-40 g/cm2 (method - matrix, g/cm2): " +
               ", ".join(f"{m[:4]} {np.median(v):+.1f} [{min(v):+.1f},{max(v):+.1f}] n={len(v)}" for m, v in d.items() if v))
    txt = "\n".join(out); print(txt); open("analysis/threshold_method_tests.txt", "w").write(txt + "\n")
    print(f"\nwrote {KOUT}, analysis/threshold_method_tests.txt")


def blind_arrays():
    """Response arrays of the blind materials from the raw runs (or from analysis/response_matrix_blind.npz)."""
    if not rm._M: rm._M.update(dict(np.load(rm.OUT)))
    out = "analysis/response_matrix_blind.npz"; B = {}
    for base, areals in (("spe_runs/response_matrix_blind", (5, 10, 20)), ("spe_runs/response_matrix_blind_thick", (30, 40))):
        for m in BLIND:
            for t in areals:
                dirs = sorted(glob.glob(f"{base}/{m}_{t}/g*"), key=lambda p: float(p.split("/g")[-1].split("-")[0]))
                dirs = [d for d in dirs if os.path.exists(f"{d}/setup.json")]
                if len(dirs) != len(rm._M["edges"]) - 1:
                    if dirs: print(f"  [!] {m} {t} g/cm2: {len(dirs)} of {len(rm._M['edges']) - 1} windows, skipped")
                    continue
                rows = [rm.run_DH(d) for d in dirs]
                e = np.array([r[0] for r in rows] + [rows[-1][1]])
                assert np.allclose(e, rm._M["edges"], rtol=1e-3), "different energy windows"
                B[f"D_{m}_{t}"] = np.array([r[2] for r in rows]); B[f"H_{m}_{t}"] = np.array([r[3] for r in rows])
    if B:
        np.savez(out, edges=rm._M["edges"], z=rm._M["z"], **B); print(f"wrote {out} ({len(B) // 2} material-thickness pairs)")
    elif os.path.exists(out):
        B = {k: v for k, v in np.load(out).items() if k.startswith(("D_", "H_"))}; print(f"read {out}")
    rm._M.update(B)
    return sorted({(k.split("_", 1)[1].rsplit("_", 1)[0], int(k.rsplit("_", 1)[1])) for k in B if k.startswith("D_")})


def cmd_blind():
    if not os.path.exists(KOUT): cmd_fit()
    c = load_k(); have = blind_arrays()
    if not have: sys.exit("no blind runs found (run_blind_materials.sh)")
    mats = sorted({m for m, _ in have}, key=BLIND.index); areals = sorted({t for _, t in have})
    specs = gle_spectra()
    D = fold_all(specs, MATS, AREALS, FOLDS); D.update(fold_all(specs, mats, areals))
    out = [f"Blind test: {', '.join(mats)} at {areals} g/cm2, k fixed from the nine materials ({KOUT})"]
    report_material_tests(c, D, specs, mats, out, "blind")
    out.append("\nEq. (4): folded ratio to Al / (E_th,m/E_th,Al)^(-gamma(E*)) - 1, BFO dose")
    for m in mats:
        line = []
        for t in areals:
            Em, Ea = e_th(m, t), e_th("Al", t); Es = np.sqrt(Em * Ea)
            e = np.array([(D[(s, m, t)][0] / D[(s, "Al", t)][0]) / (Em / Ea) ** (-gamma(specs[s], Es)) - 1 for s in specs])
            line.append(f"{t:>2}: {100 * np.median(e):+5.1f} [{100 * np.percentile(e, 5):+4.0f},{100 * np.percentile(e, 95):+4.0f}]")
        out.append(f"  {m:<16}" + "  ".join(line))
    if areals == AREALS:
        out.append("\nEqual protection (BFO dose): areal density relative to Al, against R_m(E_th,Al)/t_Al")
        for tA in (10, 20, 30):
            for m in mats:
                r = equal_protection(D, specs, m, tA)
                if len(r): out.append(f"  t_Al={tA:>2} {m:<16} n={len(r):3d} median {np.median(r):.3f} (5-95 % {np.percentile(r, 5):.3f}-"
                                      f"{np.percentile(r, 95):.3f})   CSDA {csda_range(m, e_th('Al', tA)) / tA:.3f}")
        d = {m: [] for m in mats}
        for s in specs:
            El = e_lim(c["BFO"], specs[s])
            for m in mats:
                tl = t_limit_folded(D, s, m)
                if tl and El: d[m].append(csda_range(m, El) - tl)
        out.append("NASA limit, GLE spectra with the limit inside 5-40 g/cm2 (method - matrix, g/cm2): " +
                   ", ".join(f"{m} {np.median(v):+.1f} [{min(v):+.1f},{max(v):+.1f}] n={len(v)}" for m, v in d.items() if v))
        for sp in [x for x in ("kold1956", "kold1972", "kold1989oct", "kold1989") if x in SPECTRA]:
            F = SPECTRA[sp]; El = e_lim(c["BFO"], F)
            Db = {(sp, m, t): (rm.fold(F, m, t, "D", "BFO"), 0.0) for m in mats for t in AREALS}
            out.append(f"  {sp:<12} E_lim {El:4.0f} MeV: " + "  ".join(f"{m} {csda_range(m, El):.1f}/{t_limit_folded(Db, sp, m)}" for m in mats))
    txt = "\n".join(out); print(txt); open("analysis/threshold_method_blind.txt", "w").write(txt + "\n")


def cmd_estimate(a):
    c = load_k()
    F = SPECTRA[a.spectrum] if a.spectrum else (lambda E: gt.F(E, a.gle))
    El = e_lim(c["BFO"], F)
    print(f"Threshold method, {'spectrum ' + a.spectrum if a.spectrum else 'GLE ' + str(a.gle)} (slab, normal incidence; see the module doc)")
    print(f"  E_lim = {El:.0f} MeV (Phi(>E_lim) = {float(F(El)):.3g} cm^-2)" if El else "  below the NASA limit already at 30 MeV")
    print(f"{'material':<18}{'g/cm2':>6}{'E_th MeV':>9}{'gamma':>7}{'BFO mGy':>10}{'BFO mGy-Eq':>12}{'mean mGy':>10}{'/Al (Eq.4)':>11}")
    for m in a.materials:
        for t in a.areals:
            E, Ea = e_th(m, t), e_th("Al", t); g = gamma(F, np.sqrt(E * Ea))
            d = 10 * predict(c["BFO"], F, m, t); dm = 10 * predict(c["mean"], F, m, t)
            print(f"{m:<18}{t:>6}{E:>9.0f}{g:>7.2f}{d:>10.4g}{RBE * d:>12.4g}{dm:>10.4g}{(E / Ea) ** (-g):>11.3f}")
        if El: print(f"{'':<18}NASA 30-day BFO limit at {csda_range(m, El):.1f} g/cm2")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fit"); sub.add_parser("blind")
    e = sub.add_parser("estimate"); g = e.add_mutually_exclusive_group(required=True)
    g.add_argument("--spectrum", choices=sorted(SPECTRA)); g.add_argument("--gle", type=int)
    e.add_argument("--materials", nargs="+", default=["POLYETHYLENE", "WATER", "Al", "Pb"])
    e.add_argument("--areals", nargs="+", type=float, default=[10, 20, 30])
    a = ap.parse_args()
    {"fit": cmd_fit, "blind": cmd_blind}.get(a.cmd, lambda: cmd_estimate(a))()


if __name__ == "__main__":
    main()
