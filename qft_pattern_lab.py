#!/usr/bin/env python3
"""
Quantum Fourier Transform Pattern Lab
-------------------------------------
A small interactive DFT/QFT learning program.

Classical mode:
    Generates the normalized Fourier matrix and calculates its coefficients.

Quantum mode:
    Amplitude-encodes the same normalized data, applies QFT gates, and
    estimates frequency-bin probabilities from repeated measurements.

The QFT circuit uses a positive-exponent Fourier convention and reverses
the qubit order with SWAP gates so measured bit strings correspond to the
usual bin numbers 0, 1, ..., N-1.
"""

import ast
import math
import sys

import numpy as np


SHOTS = 1000
SEED = 42


def make_examples():
    """Return built-in eight-point examples and their expected bins."""
    j = np.arange(8)
    return {
        "1": ("Constant signal", np.full(8, 3.0), [0],
              "Only a constant/DC component."),
        "2": ("One-cycle cosine", np.cos(2 * np.pi * j / 8), [1, 7],
              "One complete cosine cycle across eight samples."),
        "3": ("One-cycle sine", np.sin(2 * np.pi * j / 8), [1, 7],
              "One complete sine cycle across eight samples."),
        "4": ("Two-cycle cosine", np.cos(2 * np.pi * 2 * j / 8), [2, 6],
              "Two complete cosine cycles across eight samples."),
        "5": ("Two-cycle sine", np.sin(2 * np.pi * 2 * j / 8), [2, 6],
              "Two complete sine cycles across eight samples."),
        "6": ("Alternating values", np.array([1, -1] * 4, dtype=float), [4],
              "The value changes sign at every sample."),
        "7": ("Repeating [2, 4, 6, 8]",
              np.array([2, 4, 6, 8, 2, 4, 6, 8], dtype=float),
              [0, 2, 6], "Two repetitions; non-zero average adds DC/bin 0."),
        "8": ("Mixed one-cycle + two-cycle",
              np.cos(2 * np.pi * j / 8) +
              0.5 * np.sin(2 * np.pi * 2 * j / 8),
              [1, 2, 6, 7], "A one-cycle component plus a smaller two-cycle component."),
        "9": ("Impulse", np.array([1, 0, 0, 0, 0, 0, 0, 0], dtype=float),
              list(range(8)), "A single non-zero sample spreads equally across bins."),
        "10": ("Ramp", np.arange(8, dtype=float), list(range(8)),
               "A non-periodic ramp has a DC component and several frequency components."),
    }


def choose_data():
    examples = make_examples()
    print("\nChoose an input data set:")
    for key, (name, values, expected, note) in examples.items():
        print(f" {key:>2}. {name:<29} expected bins: {expected}")
    print("  C. Enter your own list, e.g. [2, 4, 6, 8, 2, 4, 6, 8]")

    while True:
        choice = input("\nYour choice: ").strip().lower()
        if choice in examples:
            name, values, expected, note = examples[choice]
            return np.asarray(values, dtype=float), name, expected, note
        if choice == "c":
            while True:
                raw = input("Enter numbers inside [ and ], e.g. [1, 0, -1, 0]: ")
                try:
                    parsed = ast.literal_eval(raw)
                    values = np.asarray(parsed, dtype=float)
                    if values.ndim != 1 or len(values) == 0:
                        raise ValueError("Please enter a one-dimensional non-empty list.")
                    if not np.all(np.isfinite(values)):
                        raise ValueError("All values must be finite numbers.")
                    return values, "Custom input", None, "No prior guess supplied; inspect the strongest bins."
                except (ValueError, SyntaxError, TypeError) as exc:
                    print(f"Invalid list: {exc}")
        else:
            print("Please choose 1-10 or C.")


def validate_and_normalize(x):
    n_points = len(x)
    if n_points < 2 or (n_points & (n_points - 1)) != 0:
        raise ValueError(
            f"You entered {n_points} points. The count must be a power of two "
            "(2, 4, 8, 16, 32, ...)."
        )
    norm = np.linalg.norm(x)
    if norm == 0:
        raise ValueError("The input cannot be all zeros; amplitude encoding needs a non-zero vector.")
    n_qubits = int(math.log2(n_points))
    return x / norm, n_qubits


def fourier_matrix(n_points):
    """Normalized positive-exponent DFT/QFT matrix."""
    omega = np.exp(2j * np.pi / n_points)
    j = np.arange(n_points)
    k = j.reshape((n_points, 1))
    # F[k,j] = omega ** (j*k) / sqrt(N)
    return (omega ** (k @ j.reshape((1, n_points)))) / np.sqrt(n_points), omega


def power_spectrum(amplitudes):
    """Return normalized bin probabilities from complex Fourier amplitudes."""
    power = np.abs(amplitudes) ** 2
    total = power.sum()
    if total:
        power = power / total
    return power


def strongest_bins(probabilities, threshold=1e-8):
    """Return bins with meaningful probability, sorted by descending power."""
    max_p = float(np.max(probabilities))
    # Include bins that have at least 0.1% of the strongest bin.
    selected = [
        i for i, p in enumerate(probabilities)
        if p > max( threshold, max_p * 1e-3)
    ]
    return sorted(selected, key=lambda i: probabilities[i], reverse=True)


def print_bin_table(probabilities, counts=None):
    print("\nFrequency-bin results:")
    print(" Bin   Binary       Probability" +
          ("       Count" if counts is not None else ""))
    n = len(probabilities)
    width = int(math.log2(n))
    for k, p in enumerate(probabilities):
        extra = f"       {counts.get(format(k, f'0{width}b'), 0):>5}" if counts is not None else ""
        print(f" {k:>3}   {format(k, f'0{width}b'):<8}     {p:>10.6f}{extra}")


def classical_run(x, psi, expected):
    n_points = len(x)
    matrix, omega = fourier_matrix(n_points)
    print("\n--- CLASSICAL MATRIX APPROACH ---")
    print(f"N = {n_points}")
    print(f"Fourier root omega = exp(+2*pi*i/N) = {omega:.6f}")
    print("Fourier matrix formula: F[k,j] = omega**(j*k) / sqrt(N)")
    print(f"Generated matrix shape: {matrix.shape}")
    print("\nNormalized input amplitudes:")
    print(np.array2string(psi, precision=5, suppress_small=True))

    coefficients = matrix @ psi
    probabilities = power_spectrum(coefficients)

    print("\nComplex Fourier coefficients (matrix @ normalized input):")
    for k, value in enumerate(coefficients):
        print(f" Bin {k:>2}: {value.real:+.6f} {value.imag:+.6f}j")

    print_bin_table(probabilities)
    detected = strongest_bins(probabilities)
    print(f"\nStrongest bins (descending power): {detected}")
    report_guess(expected, detected)
    return probabilities


def build_qft_circuit(n_qubits, psi):
    """Prepare amplitudes, apply manual QFT gates, and measure."""
    from qiskit import QuantumCircuit

    qc = QuantumCircuit(n_qubits, n_qubits)
    qc.initialize(psi.tolist(), list(range(n_qubits)))
    qc.barrier(label="encoded data")

    # This is the gate pattern used in the previous 3-qubit example.
    # q_target is reversed because Qiskit uses little-endian qubit indexing.
    for target in range(n_qubits):
        q_target = n_qubits - 1 - target
        qc.h(q_target)

        for k_step in range(2, n_qubits - target + 1):
            control = target + k_step - 1
            q_control = n_qubits - 1 - control
            angle = 2 * np.pi / (2 ** k_step)
            qc.cp(angle, q_control, q_target)

    # Reverse qubit order to make measured bit strings conventional bin labels.
    for q in range(n_qubits // 2):
        qc.swap(q, n_qubits - 1 - q)

    qc.barrier(label="QFT")
    qc.measure(list(range(n_qubits)), list(range(n_qubits)))
    return qc


def quantum_run(x, psi, n_qubits, expected):
    print("\n--- QUANTUM GATE APPROACH ---")
    try:
        from qiskit import transpile
        from qiskit_aer import AerSimulator
    except ImportError:
        print("\nQiskit or Qiskit Aer is not installed.")
        print("Install dependencies with: python -m pip install -r requirements.txt")
        return None

    print(f"Data points N = {len(x)}")
    print(f"Number of qubits n = log2({len(x)}) = {n_qubits}")
    print("\nAmplitude encoding:")
    print("|psi> = sum_j (x[j] / ||x||) |j>")
    print("Normalized amplitudes:")
    print(np.array2string(psi, precision=5, suppress_small=True))

    qc = build_qft_circuit(n_qubits, psi)
    print("\nQFT circuit:")
    print(qc.draw(output="text"))

    simulator = AerSimulator()
    compiled = transpile(qc, simulator, seed_transpiler=SEED)
    result = simulator.run(
        compiled, shots=SHOTS, seed_simulator=SEED
    ).result()

    counts = result.get_counts()
    probabilities = np.zeros(len(x), dtype=float)
    for k in range(len(x)):
        bitstring = format(k, f"0{n_qubits}b")
        probabilities[k] = counts.get(bitstring, 0) / SHOTS

    print(f"\nMeasurement counts from {SHOTS} shots:")
    print(counts)
    print_bin_table(probabilities, counts)
    detected = strongest_bins(probabilities)
    print(f"\nStrongest measured bins (descending probability): {detected}")
    report_guess(expected, detected)
    print("\nReminder: shots estimate probabilities, not the complex Fourier phases.")
    return probabilities


def report_guess(expected, detected):
    if expected is None:
        print("No preset expectation was supplied. Compare the strongest bins with your visual guess.")
    else:
        expected_set = set(expected)
        detected_set = set(detected)
        print(f"Expected bins for this example: {expected}")
        if expected_set == detected_set:
            print("Result check: the detected bin locations match the expected pattern.")
        elif expected_set.issubset(detected_set):
            print("Result check: all expected bins are present; small extra bins may be numerical or shot noise.")
        else:
            print("Result check: the detected bins do not fully match the simple expectation. Inspect the data and powers.")


def main():
    print("=" * 64)
    print("QUANTUM FOURIER TRANSFORM (QFT) PATTERN LAB")
    print("=" * 64)
    print("Explore frequency patterns in 2^n data points.")
    print("Choose a built-in example or enter your own list.")

    x, name, expected, note = choose_data()
    try:
        psi, n_qubits = validate_and_normalize(x)
    except ValueError as exc:
        print(f"\nInput error: {exc}")
        sys.exit(1)

    print(f"\nSelected data: {name}")
    print("Input:", np.array2string(x, precision=5, suppress_small=True))
    print("Observation:", note)
    print(f"Number of data points: {len(x)}")
    print(f"Automatically selected qubits: {n_qubits}")

    if expected is not None:
        print(f"Your visual/known expectation: frequency bins {expected}")

    print("\nChoose the transform method:")
    print(" 1. Classical Fourier matrix")
    print(" 2. Quantum Fourier Transform using gates and measurement shots")
    while True:
        method = input("Your choice (1 or 2): ").strip()
        if method in ("1", "2"):
            break
        print("Please enter 1 or 2.")

    if method == "1":
        classical_run(x, psi, expected)
    else:
        quantum_run(x, psi, n_qubits, expected)

    print("\nDone. Try another pattern or change the input values to explore further.")


if __name__ == "__main__":
    main()
