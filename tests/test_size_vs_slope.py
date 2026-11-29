"""Event size against PE benefit (Asvestari et al. 2017 intensities)."""
import csv


def test_asvestari_table():
    r = list(csv.DictReader(l for l in open("analysis/data/asvestari2017_intensity.csv") if not l.startswith("#")))
    assert len(r) == 48
    g5 = next(x for x in r if x["GLE"] == "5")
    assert (float(g5["I_pct_hr"]), float(g5["F30_over_F200"])) == (5202.0, 11.0)
    assert sum(float(x["I_pct_hr"]) > 100 for x in r) == 10


def test_size_correlations():
    from size_vs_slope import load, spearman
    import numpy as np
    A, sets = load()
    K = sets["K21"]; g = sorted(set(K) & set(A))
    rho = spearman(np.array([A[x] for x in g]), np.array([K[x]["PE_Al"] for x in g]))
    assert 0.3 < rho < 0.5
    rho30 = spearman(np.array([K[x]["F30"] for x in K]), np.array([K[x]["PE_Al"] for x in K]))
    assert rho30 < -0.2
