"""Reproduce the CHSH statistic and the complete Phi+ tomography."""
import argparse
import csv
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit, minimize

DATA = Path(__file__).resolve().parent / "data"
SETTINGS = tuple(product(range(2), repeat=4))
H, V = np.eye(2, dtype=complex)
POLARIZATIONS = {
    "H": H, "V": V, "D": (H + V) / np.sqrt(2),
    "R": (H + 1j * V) / np.sqrt(2), "L": (H - 1j * V) / np.sqrt(2),
}


def csv_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def count_events(folder, lower_ps, upper_ps):
    counts = {}
    for x, a, y, b in SETTINGS:
        records = np.loadtxt(folder / f"x{x}a{a}y{y}b{b}.txt", delimiter=";", dtype=np.int64, ndmin=2)
        alice = np.sort(records[records[:, 1] == 1, 0]) * 81
        bob = np.sort(records[records[:, 1] == 2, 0]) * 81
        left = np.searchsorted(bob, alice + lower_ps, side="left")
        right = np.searchsorted(bob, alice + upper_ps, side="right")
        counts[x, a, y, b] = int(np.sum(right - left))
    return counts


def chsh(counts):
    correlations = []
    variances = []
    for x, y in product(range(2), repeat=2):
        same = counts[x, 0, y, 0] + counts[x, 1, y, 1]
        different = counts[x, 0, y, 1] + counts[x, 1, y, 0]
        total = same + different
        if not total:
            raise ValueError(f"No coincidences for measurement setting {(x, y)}")
        correlations.append((same - different) / total)
        variances.append(4 * same * different / total**3)
    return {
        "correlations": correlations,
        "parameter": abs(float(np.dot(correlations, [1, 1, 1, -1]))),
        "standard_error": float(np.sqrt(sum(variances))),
    }


def calibration():
    rows = csv_rows(DATA / "waveplate.csv")
    angle, counts = np.array([(row["angle_deg"], row["count"]) for row in rows], dtype=float).T

    def malus(theta, amplitude, offset, background):
        return amplitude * np.cos(2 * np.deg2rad(theta - offset))**2 + background

    params, covariance = curve_fit(malus, angle, counts, p0=(np.ptp(counts), 30, counts.min()))
    return {"offset_deg": float(params[1]), "standard_error_deg": float(np.sqrt(covariance[1, 1]))}


def projectors_and_counts():
    rows = csv_rows(DATA / "phi-plus.csv")
    states = np.array([np.kron(POLARIZATIONS[row["alice"]], POLARIZATIONS[row["bob"]]) for row in rows])
    return np.einsum("ni,nj->nij", states, states.conj()), np.array([int(row["count"]) for row in rows])


def density_matrix(parameters):
    factor = np.diag(parameters[:4].astype(complex))
    factor[np.tril_indices(4, -1)] = parameters[4::2] + 1j * parameters[5::2]
    rho = factor.conj().T @ factor
    return rho / np.trace(rho)


def fit_physical(projectors, counts):
    total = sum(counts[:4])  # H/V projections form a complete basis.

    def loss(parameters):
        predicted = total * np.trace(projectors @ density_matrix(parameters), axis1=1, axis2=2).real
        return float(np.sum((predicted - counts)**2 / (2 * predicted + 1e-9)))

    initial = np.full(16, 0.1)
    initial[:4] = 0.5
    result = minimize(loss, initial, method="L-BFGS-B", options={"maxiter": 5000})
    if not result.success:
        raise RuntimeError(f"Tomography fit failed: {result.message}")
    return density_matrix(result.x)


def metrics(rho):
    phi_plus = (np.kron(H, H) + np.kron(V, V)) / np.sqrt(2)
    fidelity = np.vdot(phi_plus, rho @ phi_plus).real
    eigenvalues = np.linalg.eigvalsh(rho)
    positive = eigenvalues[eigenvalues > 0]
    entropy = -np.sum(positive * np.log2(positive))
    pauli_y = np.array([[0, -1j], [1j, 0]])
    flip = np.kron(pauli_y, pauli_y)
    roots = np.sort(np.sqrt(np.maximum(0, np.linalg.eigvals(rho @ flip @ rho.conj() @ flip).real)))
    concurrence = max(0, roots[-1] - roots[:-1].sum())
    return {"fidelity": float(fidelity), "entropy_bits": float(entropy), "concurrence": float(concurrence)}


def tomography(samples, seed):
    projectors, counts = projectors_and_counts()
    # Tr(P rho) pairs entries rho[i,j] with P[j,i].
    system = projectors.transpose(0, 2, 1).reshape(16, 16)
    linear = np.linalg.solve(system, counts / sum(counts[:4])).reshape(4, 4)
    rho = fit_physical(projectors, counts)
    report = {
        "linear_minimum_eigenvalue": float(np.linalg.eigvalsh(linear).min()),
        "rho_real": rho.real.tolist(),
        "rho_imag": rho.imag.tolist(),
        **metrics(rho),
    }
    if samples:
        random = np.random.default_rng(seed)
        draws = [metrics(fit_physical(projectors, random.poisson(counts))) for _ in range(samples)]
        report["poisson_bootstrap_std"] = {
            key: float(np.std([draw[key] for draw in draws], ddof=1)) for key in draws[0]
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timestamps", type=Path, help="Optional directory of raw detector logs.")
    parser.add_argument("--window-ps", type=int, nargs=2, default=(-2405, 705))
    parser.add_argument("--bootstrap", type=int, default=0, help="Number of Poisson replicates (0 or at least 2).")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.bootstrap < 0 or args.bootstrap == 1 or args.seed < 0 or args.window_ps[0] > args.window_ps[1]:
        parser.error("Use an ordered window, nonnegative seed, and zero or at least two replicates.")
    if args.timestamps:
        counts = count_events(args.timestamps, *args.window_ps)
    else:
        if args.window_ps != (-2405, 705):
            parser.error("--window-ps requires --timestamps")
        counts = {
            tuple(int(row[key]) for key in ("x", "a", "y", "b")): int(row["count"])
            for row in csv_rows(DATA / "coincidences.csv")
        }
    print(json.dumps({
        "calibration": calibration(),
        "chsh": chsh(counts),
        "phi_plus": tomography(args.bootstrap, args.seed),
    }, indent=2))


if __name__ == "__main__":
    main()
