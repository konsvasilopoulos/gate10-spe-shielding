"""make_q_table.py - Lookup tables for the step-by-step dose-equivalent check (GATE REActor, opengate >= 10.1).
The REActor multiplies the energy deposit of every step by a value read from a table of kinetic energy per atomic
number Z (1-10) and sums: numerator = sum(Edep * value), denominator = sum(Edep). With value = Q(L), the ICRP 60
quality factor of the unrestricted LET in water at the kinetic energy of the step, numerator / denominator is the
dose-weighted mean Q of the particles the actor accepts, scored step by step instead of from the dose-averaged LET
of particle and energy classes (analyze_dose_eq.py).
LET in water: PSTAR electronic stopping power for protons; for Z >= 2, z_eff^2 times the proton value at the same
velocity, z_eff = Z [1 - exp(-125 beta Z^(-2/3))] (Barkas 1963). Kinetic energy is the total kinetic energy of the
ion (energy_per_nucleon = False), for the most abundant isotope of each Z; deuterons and tritons are therefore read
as protons of the same kinetic energy and 3He as 4He (their share of H - D is about 1 % in this work).
Writes analysis/data/q_icrp60_water.txt and analysis/data/q_ones.txt (value 1, to check which steps are scored).
Usage (from the repository root):  python analysis/make_q_table.py"""
import os
import numpy as np

ELEMENTS = ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne"]
MASS_U = [1.00728, 4.00151, 7.01436, 9.00999, 11.00656, 11.99671, 13.99923, 15.99052, 18.99347, 19.98694]  # nuclear masses (u)
U_MEV, MP_MEV = 931.494, 938.272
E_GRID = np.geomspace(1e-3, 5e4, 600)          # total kinetic energy (MeV)


def proton_let_water(Tp):
    """Unrestricted electronic LET of protons in water (keV/um) from PSTAR, log-log interpolation."""
    a = np.loadtxt("pstar/G4_WATER.txt")
    E, S = a[:, 0], a[:, 1]                     # MeV, MeV cm2/g (electronic)
    Tp = np.clip(Tp, E[0], E[-1])
    return 0.1 * np.exp(np.interp(np.log(Tp), np.log(E), np.log(S)))   # MeV cm2/g x 1 g/cm3 -> keV/um


def let_water(Z, T):
    M = MASS_U[Z - 1] * U_MEV
    gamma = 1 + T / M
    beta = np.sqrt(1 - 1 / gamma ** 2)
    Tp = MP_MEV * (gamma - 1)
    if Z == 1:
        return proton_let_water(Tp)
    zeff = Z * (1 - np.exp(-125 * beta * Z ** (-2 / 3)))
    return zeff ** 2 * proton_let_water(Tp)


def q_icrp60(L):
    L = np.asarray(L, float)
    return np.where(L < 10, 1.0, np.where(L <= 100, 0.32 * L - 2.2, 300 / np.sqrt(np.maximum(L, 1e-30))))


def write(path, values):
    with open(path, "w") as f:
        for Z, el in enumerate(ELEMENTS, start=1):
            f.write(f"Fragment {el}\n")
            for E, v in zip(E_GRID, values(Z)):
                f.write(f"{E:.6e} {v:.6e}\n")
            f.write("\n")


def main():
    os.makedirs("analysis/data", exist_ok=True)
    write("analysis/data/q_icrp60_water.txt", lambda Z: q_icrp60(let_water(Z, E_GRID)))
    write("analysis/data/q_ones.txt", lambda Z: np.ones_like(E_GRID))
    for Z, T in ((1, 1.0), (1, 10.0), (2, 5.0), (2, 20.0), (6, 100.0), (8, 50.0)):
        L = float(let_water(Z, np.array([T]))[0])
        print(f"{ELEMENTS[Z - 1]:<2} {T:>6.1f} MeV: L = {L:7.1f} keV/um, Q = {float(q_icrp60(L)):5.2f}")
    print("wrote analysis/data/q_icrp60_water.txt, analysis/data/q_ones.txt")


if __name__ == "__main__":
    main()
