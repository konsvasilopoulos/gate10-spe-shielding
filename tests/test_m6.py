"""Review point M6: step-by-step Q table and the LiH dose-equivalent excess."""
import csv
import numpy as np


def test_q_table():
    from make_q_table import let_water, q_icrp60
    L = lambda Z, T: float(let_water(Z, np.array([T]))[0])
    assert abs(L(1, 1.0) - 26.1) < 0.3          # PSTAR, 1 MeV protons in water
    assert 80 < L(2, 5.0) < 95                   # 5 MeV alpha (ASTAR ~ 89 keV/um)
    assert float(q_icrp60(5.0)) == 1.0 and abs(float(q_icrp60(50.0)) - 13.8) < 1e-9
    blocks = open("analysis/data/q_icrp60_water.txt").read().strip().split("\n\n")
    assert len(blocks) == 10 and blocks[0].startswith("Fragment H") and blocks[-1].startswith("Fragment Ne")


def test_lih_excess():
    r = {(x["spectrum"], x["material"]): x for x in csv.DictReader(open("analysis/lih_excess.csv"))}
    for sp in ("king1972", "kold1972", "kold1956", "kold1989", "webber1956"):
        ratio = float(r[(sp, "LITHIUM_HYDRIDE")]["n_gt10"]) / float(r[(sp, "WATER")]["n_gt10"])
        assert 1.3 < ratio < 1.9
    L, W = r[("king1972", "LITHIUM_HYDRIDE")], r[("king1972", "WATER")]
    ex = (float(L["H_BFO"]) - float(L["D_BFO"])) - (float(W["H_BFO"]) - float(W["D_BFO"]))
    assert abs((float(L["alpha_BFO"]) - float(W["alpha_BFO"])) / ex - 0.56) < 0.02


def test_qstep_summary():
    r = list(csv.DictReader(open("analysis/qstep_summary.csv")))
    assert len(r) == 18
    for x in r:
        assert abs(float(x["coverage"]) - 1) < 1e-3
        assert 1.0 < float(x["step_over_class"]) < 1.03
    pe = {x["window"]: x for x in r if x["base"] == "m6_qstep_kold1972" and x["config"] == "POLYETHYLENE_20"}
    al = {x["window"]: x for x in r if x["base"] == "m6_qstep_kold1972" and x["config"] == "Al_20"}
    for w in ("skin", "BFO", "mean"):
        step = float(pe[w]["H_step_cSv"]) / float(al[w]["H_step_cSv"])
        cls = float(pe[w]["H_class_cSv"]) / float(al[w]["H_class_cSv"])
        assert abs(step / cls - 1) < 0.007
