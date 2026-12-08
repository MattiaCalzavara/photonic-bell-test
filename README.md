# Photonic Bell test and two-qubit tomography

Quantum Information and Computing project by Mattia Calzavara. The Python analysis calibrates a waveplate, computes the CHSH statistic from detector coincidences, and reconstructs the density matrix of a two-photon polarization state.

## Reproduce the results

```sh
python -m pip install -r requirements.txt
python analyze.py --bootstrap 100
```

The script uses three compact tables of real experimental data: [coincidence totals](data/coincidences.csv), [Φ⁺ projection counts](data/phi-plus.csv) and [waveplate calibration counts](data/waveplate.csv). It emits JSON with the measured correlations, CHSH statistic, fitted density matrix, fidelity, entropy and concurrence. The optional seeded Poisson resampling estimates uncertainty on the tomography metrics.

To recompute coincidences, supply a local directory containing your own detector logs from the lab:

```sh
python analyze.py --timestamps /path/to/detector-logs --window-ps -2405 705
```

Each of the 16 files follows the pattern `x0a0y0b0.txt` and contains semicolon-delimited timestamp ticks and detector channel numbers. The analysis uses 81 ps per tick, channels 1 and 2, and the inclusive window from −2,405 to 705 ps for Bob’s time minus Alice’s time. The count tables reproduce the downstream calculations without the raw timestamp files.

## Results

- CHSH statistic **2.545 ± 0.019**, using Gaussian propagation of Poisson counting uncertainty for the chosen window.
- Waveplate calibration offset **23.794° ± 0.105°**.
- Φ⁺ state fidelity **0.887**, concurrence **0.808** and entropy **0.452 bits**. Linear inversion gives a negative eigenvalue. The physical fit enforces positivity and unit trace with a triangular factor and uses a Gaussian approximation to the Poisson counting model.

The tomography release uses the complete 16-projection experiment. The original six-projection runs leave the unrestricted density matrix underdetermined.

See the [CHSH paper](https://doi.org/10.1103/PhysRevLett.23.880) and [James et al., Measurement of qubits](https://doi.org/10.1103/PhysRevA.64.052312) for the methods.

## GitHub Pages

Open the [project page](docs/index.html) for the density matrix figure. In **Settings → Pages**, choose **Deploy from a branch**, select `main` and `/docs`, then save.
