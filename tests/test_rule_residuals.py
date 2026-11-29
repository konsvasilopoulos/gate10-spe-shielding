"""Eq. (4) as the midpoint rule for the transmitted-fluence ratio, and the BFO-depth dependence of the NASA limit."""
import csv
import numpy as np


def test_eq4_is_transmitted_fluence_ratio():
    from evaluate_spectrum import e_th
    from gle_table import F
    from rule_residuals import gam
    for g in (5, 24, 42, 60):
        f = lambda E, g=g: F(E, g)
        for m in ("POLYETHYLENE", "WATER", "Fe"):
            for t in (5, 20, 40):
                ea, em = e_th("Al", t), e_th(m, t)
                eq4 = (em / ea) ** (-gam(f, np.sqrt(ea * em)))
                assert abs(eq4 / (f(em) / f(ea)) - 1) < 0.005, (g, m, t)


def test_stored_residual_table():
    r = list(csv.DictReader(open("analysis/rule_residuals.csv")))
    assert len(r) == 2 * 8 * 4
    pe20 = next(x for x in r if x["source"] == "K21" and x["material"] == "POLYETHYLENE" and x["areal"] == "20")
    assert 1.0 < float(pe20["resid_min"]) and float(pe20["resid_max"]) < 1.05 and int(pe20["n_events"]) == 58
    assert all(abs(float(x["quad_min"]) - 1) < 0.013 and abs(float(x["quad_max"]) - 1) < 0.013 for x in r)


def test_limit_depth():
    import response_matrix as rm
    from spectra import SPECTRA
    from nasa_limits_thick import tmin, T
    rm.WIN["depth_test"] = (1, 3)
    try:
        al = tmin([1.5 * 10 * rm.fold(SPECTRA["kold1956"], "Al", t, "D", "depth_test") for t in T])
        we = tmin([1.5 * 10 * rm.fold(SPECTRA["webber1956"], "Al", t, "D", "depth_test") for t in T])
    finally:
        rm.WIN.pop("depth_test")
    assert (al, we) == ("24.0", "10.0")
    stored = {(x["depth_window_gcm2"], x["spectrum"], x["material"]): x["min_areal_g_cm2"]
              for x in csv.DictReader(open("analysis/limit_depth.csv"))}
    assert stored[("1-3", "kold1956", "Al")] == "24.0" and stored[("4-6", "kold1989oct", "Al")] == "18.3"
