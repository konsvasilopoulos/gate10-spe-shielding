"""Ranking of February 1956 and August 1972 behind Al (comparison with Blunier et al. 2026)."""
import numpy as np


def test_crossover_interpolation():
    from blunier_check import crossover
    assert crossover([0.5, 0.8, 1.2, 2.0, 3.0]) is not None
    assert 10 < crossover([0.5, 0.8, 1.2, 2.0, 3.0]) < 20
    assert crossover([0.5, 0.6, 0.7, 0.8, 0.9]) is None


def test_order_changes_near_5_with_tylka_dietrich():
    import response_matrix as rm
    from blunier_check import td_sum, crossover, T
    F56, F72 = td_sum([5]), td_sum([24])
    r = [rm.fold(F56, "Al", t, "H", "BFO") / rm.fold(F72, "Al", t, "H", "BFO") for t in T]
    assert np.all(np.diff(r) > 0)                    # 1956 gains on 1972 with thickness
    assert 5.0 < crossover(r) < 6.0
    assert 7.5e9 < float(F72(30)) < 8.2e9            # T&D GLE 24, Phi(>30 MeV) close to King (7.9e9)


def test_order_changes_later_with_k21():
    import response_matrix as rm
    from spectra import SPECTRA
    from blunier_check import crossover, T
    r = [rm.fold(SPECTRA["kold1956"], "Al", t, "D", "BFO") / rm.fold(SPECTRA["kold1972"], "Al", t, "D", "BFO")
         for t in T]
    assert 12.0 < crossover(r) < 14.5
