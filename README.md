# Photonic Bell test and two-qubit tomography

Quantum Information and Computing project by Mattia Calzavara. The Python analysis calibrates a waveplate, computes the CHSH statistic from detector coincidences, and reconstructs the density matrix of a two-photon polarization state.

## Experimental data

The repository includes three tables of measured data: [coincidence totals](data/coincidences.csv), [Φ⁺ projection counts](data/phi-plus.csv) and [waveplate calibration counts](data/waveplate.csv). The analysis computes correlations, the CHSH statistic and the reconstructed density matrix from those tables. Seeded Poisson resampling estimates uncertainty on the tomography metrics.

## Results

- CHSH statistic **2.545 ± 0.019**, using Gaussian propagation of Poisson counting uncertainty for the chosen window.
- Waveplate calibration offset **23.794° ± 0.105°**.
- Φ⁺ state fidelity **0.887**, concurrence **0.808** and entropy **0.452 bits**. Linear inversion gives a negative eigenvalue. The physical fit enforces positivity and unit trace with a triangular factor and uses a Gaussian approximation to the Poisson counting model.

The tomography release uses the complete 16-projection experiment. The original six-projection runs leave the unrestricted density matrix underdetermined.

See the [CHSH paper](https://doi.org/10.1103/PhysRevLett.23.880) and [James et al., Measurement of qubits](https://doi.org/10.1103/PhysRevA.64.052312) for the methods.

## Report and figures

[Photonic experiment results (PDF)](docs/assets/photonic-experiment-results.pdf) · [Project page](https://mattiacalzavara.github.io/photonic-bell-test/)

The report summarizes the calibration, CHSH result and complete Φ⁺ reconstruction. It also records the counting uncertainty for CHSH and the Poisson resampling estimate for fidelity.
