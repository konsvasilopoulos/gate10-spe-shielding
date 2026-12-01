"""range_tables_blind.py - PSTAR-format range tables for the three materials of the blind test of the threshold
method (analysis/threshold_method.py): graphite, silicon dioxide and Kapton, which are not among the nine materials of
the article. PSTAR lists them, but its tables cannot be downloaded from here, so they are built as for lithium hydride
(analysis/pstar_scaled.py): the PSTAR table of a chemically similar reference is scaled with the ratio of Bethe
stopping powers. This is also the recipe for any material that PSTAR does not list.

  target            reference    Z/A       I (eV, Geant4/NIST)
  G4_GRAPHITE       PLEXIGLASS   0.49955   81.0   (PSTAR uses 78.0 for graphite)
  G4_SILICON_DIOXIDE Al          0.49930   139.2
  G4_KAPTON         PLEXIGLASS   0.51264   79.6

The accuracy of the scaling is checked first on pairs that PSTAR does list (e.g. Al from PMMA, Ti from Al, PMMA from
water): range ratio scaled/PSTAR at 50-300 MeV.
Usage (from the repository root):  python analysis/range_tables_blind.py [--I-graphite 81] [--I-sio2 139.2] [--I-kapton 79.6]
"""
import os, sys, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pstar_scaled as ps

ZA = {"WATER_PSTAR": (0.55509, 75.0), "POLYETHYLENE": (0.57034, 57.4), "PLEXIGLASS": (0.53937, 74.0),
      "Al": (0.48181, 166.0), "Ti": (0.45961, 233.0), "Fe": (0.46557, 286.0), "Cu": (0.45636, 322.0)}
CHECKS = [("PLEXIGLASS", "Al"), ("WATER_PSTAR", "PLEXIGLASS"), ("Al", "Ti"), ("Fe", "Cu"), ("POLYETHYLENE", "PLEXIGLASS"),
          ("PLEXIGLASS", "WATER_PSTAR")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--I-graphite", type=float, default=81.0)
    ap.add_argument("--I-sio2", type=float, default=139.2)
    ap.add_argument("--I-kapton", type=float, default=79.6)
    a = ap.parse_args()
    ps.MAT.update(ZA)
    ps.MAT["GRAPHITE"] = (6 / 12.0107, a.I_graphite)
    ps.MAT["SILICON_DIOXIDE"] = (30 / 60.0843, a.I_sio2)
    ps.MAT["KAPTON"] = (196 / 382.325, a.I_kapton)
    print("Check of the Bethe scaling on PSTAR pairs: CSDA range scaled / PSTAR")
    for ref, tgt in CHECKS:
        fref = "WATER" if ref == "WATER_PSTAR" else ref; ftgt = "WATER" if tgt == "WATER_PSTAR" else tgt
        t = ps.scaled(fref, tgt, ref_bethe=ref); p = ps.read(ftgt)
        out = []
        for e in (50, 100, 150, 200, 300):
            rt = np.exp(np.interp(np.log(e), np.log(t[:, 0]), np.log(t[:, 4])))
            rp = np.exp(np.interp(np.log(e), np.log(p[:, 0]), np.log(p[:, 4])))
            out.append(f"{e}: {rt / rp:.4f}")
        print(f"  {tgt:<12} from {ref:<12} " + "  ".join(out))
    for tgt, ref in (("GRAPHITE", "PLEXIGLASS"), ("SILICON_DIOXIDE", "Al"), ("KAPTON", "PLEXIGLASS")):
        t = ps.scaled(ref, tgt); ps.write(tgt, t)
        r = [np.exp(np.interp(np.log(e), np.log(t[:, 0]), np.log(t[:, 4]))) for e in (100, 150, 200)]
        print(f"Written pstar/G4_{tgt}.txt (from {ref}, Z/A {ps.MAT[tgt][0]:.5f}, I {ps.MAT[tgt][1]} eV): CSDA range at 100/150/200 MeV "
              + " / ".join(f"{x:.2f}" for x in r) + " g/cm2")


if __name__ == "__main__":
    main()
