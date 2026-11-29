"""gle_rule.py - Threshold rule: the dose ratio of a material to Al depends on the slope gamma of the integral
spectrum at the transmission threshold:  D_m/D_Al ~ (E_th,m / E_th,Al)^(-gamma(E*)),  E* = sqrt(E_th,m * E_th,Al),
gamma(E) = -d ln Phi(>E) / d ln E. Checked (a) against folding for 58 GLEs, (b) against the direct GATE runs,
(c) against folding of the OLTARIS spectra Feb 1956 (LaRC) and Aug 1972 (LaRC) (oltaris_larc.py).
The direct runs are read from spe_runs/*/materials_summary.csv; without them (repository without the Zenodo
dataset) their rows are taken from the existing analysis/gle_rule.csv.
Writes analysis/gle_rule.csv and figures/gle_rule.png/.pdf."""
import os, sys, csv
import numpy as np
sys.path.insert(0, os.getcwd()); sys.path.insert(0, "analysis")
from gle_table import F, T2
from spectra import SPECTRA
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullFormatter, NullLocator
ETH = {}
for r in csv.DictReader(open("analysis/thresholds_pstar.csv")):
    ETH[(r["material"], int(float(r["areal_g_cm2"])))] = float(r["E_th_MeV"])
def gam(Ff, E): return -(np.log(Ff(E * 1.05)) - np.log(Ff(E / 1.05))) / np.log(1.05 ** 2)
def rule(Ff, m, t):
    ea, em = ETH[("Al", t)], ETH[(m, t)]; return (em / ea) ** (-gam(Ff, np.sqrt(ea * em)))
scan = list(csv.DictReader(open("analysis/fold_gle_scan.csv")))
out = []; dev = []
for r in scan:
    Ff = lambda E, g=int(r["GLE"]): F(E, g)
    for m, key in (("POLYETHYLENE", "PE"), ("Pb", "Pb")):
        for t in (5, 10, 20):
            fo = float(r[f"{key}_Al_{t}"]); ru = float(rule(Ff, m, t)); dev.append(fo / ru)
            out.append(["GLE" + r["GLE"], m, t, float(gam(Ff, np.sqrt(ETH[("Al", t)] * ETH[(m, t)]))), ru, fo, "fold"])
dev = np.array(dev); print(f"Folding / rule (58 GLEs x PE, Pb x 3 thicknesses): median {np.median(dev):.3f}, range {dev.min():.3f}-{dev.max():.3f}")
# lithium hydride and water (added 19 Nov 2026): folded directly here, 58 GLEs x 3 thicknesses
import response_matrix as rm
for m in ("LITHIUM_HYDRIDE", "WATER"):
    dv = []; gs = []; fs = []
    for r in scan:
        Ff = lambda E, g=int(r["GLE"]): F(E, g)
        for t in (5, 10, 20):
            fo = rm.fold(Ff, m, t, "D", "mean") / rm.fold(Ff, "Al", t, "D", "mean"); ru = float(rule(Ff, m, t))
            g_ = float(gam(Ff, np.sqrt(ETH[("Al", t)] * ETH[(m, t)]))); dv.append(fo / ru)
            out.append(["GLE" + r["GLE"], m, t, g_, ru, fo, "fold"])
            if t == 20: gs.append(g_); fs.append(fo)
    dv = np.array(dv); rr = np.corrcoef(gs, np.log(fs))[0, 1]
    print(f"Folding / rule (58 GLEs x {m} x 3 thicknesses): median {np.median(dv):.3f}, range {dv.min():.3f}-{dv.max():.3f}; "
          f"r(gamma, ln ratio) at 20 g/cm2 = {rr:.3f}; ratio at 20 g/cm2 {min(fs):.2f}-{max(fs):.2f}")
# direct GATE runs
PREV = [r for r in csv.DictReader(open("analysis/gle_rule.csv")) if r["source"] == "GATE"] if os.path.exists("analysis/gle_rule.csv") else []
DIR = {"kold1956": "spe_runs/materials_kold1956", "kold1972": "spe_runs/materials_kold1972", "kold1989": "spe_runs/materials_kold1989",
       "webber1956": "spe_runs/materials", "king1972": "spe_runs/materials_king1972"}
dd = []
for k, b in DIR.items():
    f = f"{b}/materials_summary.csv"
    if not os.path.exists(f):
        for r in (r for r in PREV if r["event"] == k):
            g_, ru = float(r["ratio"]), float(r["rule_ratio"]); dd.append((k, r["material"], int(r["areal"]), g_ / ru))
            out.append([k, r["material"], int(r["areal"]), float(r["gamma_at_Estar"]), ru, g_, "GATE"])
        continue
    s = {(x["material"], int(float(x["areal_g_cm2"]))): float(x["D_cGy_mean_0-30"]) for x in csv.DictReader(open(f))}
    for m in ("LITHIUM_HYDRIDE", "POLYETHYLENE", "WATER", "PLEXIGLASS", "Ti", "Fe", "Cu", "Pb"):
        for t in (5, 10, 20):
            if (m, t) not in s: continue
            g_ = s[(m, t)] / s[("Al", t)]; ru = float(rule(SPECTRA[k], m, t)); dd.append((k, m, t, g_ / ru))
            out.append([k, m, t, float(gam(SPECTRA[k], np.sqrt(ETH[("Al", t)] * ETH[(m, t)]))), ru, g_, "GATE"])
dd_r = np.array([x[3] for x in dd])
print(f"GATE / rule ({len(dd)} cases, all materials): median {np.median(dd_r):.3f}, range {dd_r.min():.3f}-{dd_r.max():.3f}")
for k in DIR:
    v = [x[3] for x in dd if x[0] == k]
    if v: print(f"   {k:<11} {np.median(v):.3f} ({min(v):.3f}–{max(v):.3f})")
# OLTARIS LaRC spectra folded with the response matrix
from oltaris_larc import flux_integral
LARC = {"larc1956": flux_integral("LaRC56")[0], "larc1972": flux_integral("LaRC72")[0]}
for k, Ff in LARC.items():
    for m in ("POLYETHYLENE", "Pb"):
        for t in (5, 10, 20):
            fo = rm.fold(Ff, m, t, "D", "mean") / rm.fold(Ff, "Al", t, "D", "mean"); ru = float(rule(Ff, m, t))
            out.append([k, m, t, float(gam(Ff, np.sqrt(ETH[("Al", t)] * ETH[(m, t)]))), ru, fo, "fold-OLTARIS"])
            print(f"   {k} {m:<13}{t:>3} g/cm2: gamma {out[-1][3]:.2f}, fold {fo:.3f}, rule {ru:.3f}")
with open("analysis/gle_rule.csv", "w", newline="") as fo:
    w = csv.writer(fo); w.writerow(["event", "material", "areal", "gamma_at_Estar", "rule_ratio", "ratio", "source"]); w.writerows(out)
# figure
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "savefig.bbox": "tight"})
fig, axx = plt.subplots(2, 2, figsize=(7.48, 4.7), sharex="col", gridspec_kw={"height_ratios": [2.3, 1]})
ax, rx = axx[0], axx[1]
gg = np.linspace(0.5, 6.5, 100)
SIM = (("kold1956", "o"), ("kold1972", "s"), ("kold1989", "D"), ("webber1956", "^"), ("king1972", "v"), ("larc1956", "P"), ("larc1972", "X"))
for a, b, t in zip(ax, rx, (5, 20)):
    for m, c in (("POLYETHYLENE", "C0"), ("Pb", "C3")):
        sel = [o for o in out if o[1] == m and o[2] == t and o[6] == "fold"]
        a.plot([o[3] for o in sel], [o[5] for o in sel], ".", color=c, alpha=0.45, ms=5)
        b.plot([o[3] for o in sel], [o[5] / o[4] for o in sel], ".", color=c, alpha=0.45, ms=5)
        ratio = ETH[(m, t)] / ETH[("Al", t)]; a.plot(gg, ratio ** (-gg), "-", color=c, lw=1)
        for k, mk in SIM:
            pts = [o for o in out if o[0] == k and o[1] == m and o[2] == t]
            if pts:
                a.plot(pts[0][3], pts[0][5], mk, mfc="white", mec="k", ms=6, zorder=5)
                b.plot(pts[0][3], pts[0][5] / pts[0][4], mk, mfc="white", mec="k", ms=5, zorder=5)
    a.set_yscale("log"); a.yaxis.set_major_locator(FixedLocator([0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4])); a.yaxis.set_major_formatter(FormatStrFormatter("%g"))
    a.yaxis.set_minor_locator(NullLocator()); a.set_ylim(0.27, 4.2); a.set_xlim(0.4, 6.5); a.axhline(1, color="0.5", lw=0.6); a.grid(alpha=0.3)
    a.set_title(f"{t} g/cm² shield")
    b.axhline(1, color="0.3", lw=0.8); b.axhspan(0.95, 1.05, color="0.9", zorder=0); b.set_ylim(0.68, 1.22); b.grid(alpha=0.3)
    b.set_xlabel(r"Integral spectral index $\gamma$ at $E^*=(E_\mathrm{th}^{m}\,E_\mathrm{th}^\mathrm{Al})^{1/2}$")
ax[0].set_ylabel("Mean dose relative to Al"); rx[0].set_ylabel("Folded / rule")
from matplotlib.lines import Line2D
h = [Line2D([], [], ls="", marker=".", color="0.4", ms=7), Line2D([], [], color="0.3", lw=1)] + \
    [Line2D([], [], ls="", marker=mk, mfc="white", mec="k") for _, mk in SIM]
ax[1].legend(h, ["58 GLEs (folded)", "Eq. (4)", "Feb 1956 K.", "Aug 1972 K.", "Sep–Oct 1989 K.", "Webber 1956", "King 1972", "Feb 1956 LaRC", "Aug 1972 LaRC"],
             frameon=False, fontsize=7, loc="center right")
ax[0].text(0.5, 0.31, "PE (blue), Pb (red)", fontsize=7)
for a, t in zip(list(ax) + list(rx), ("(a)", "(b)", "(c)", "(d)")): a.text(0.02, 0.88 if a in rx else 0.93, t, transform=a.transAxes, fontweight="bold")
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(f"figures/gle_rule.{e}", dpi=300)
print("Written: analysis/gle_rule.csv, figures/gle_rule.png/.pdf")
