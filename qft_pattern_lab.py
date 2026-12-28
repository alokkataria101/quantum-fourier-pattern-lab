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
import re
import sys

import matplotlib.pyplot as plt
import numpy as np


SHOTS = 1000
SINUSOID_TERM = re.compile(
    r"\s*([+-]?)\s*(?:(\d+(?:\.\d*)?|\.\d+)\s*\*?\s*)?"
    r"(sin|cos)\s*\(\s*(?:(\d+(?:\.\d*)?|\.\d+)\s*\*?\s*)?t\s*\)",
    re.IGNORECASE,
)


def make_examples(n_points=8):
    """Return built-in examples and expected bins for the requested size."""
    j = np.arange(n_points)
    two_cycle_bins = [2, n_points - 2]
    return {
        "1": ("Constant signal", np.full(n_points, 3.0), [0],
              "xⱼ = 3 (constant/DC)."),
        "2": ("One-cycle cosine", np.cos(2 * np.pi * j / n_points),
              [1, n_points - 1], "xⱼ = cos(2πj/N)."),
        "3": ("One-cycle sine", np.sin(2 * np.pi * j / n_points),
              [1, n_points - 1], "xⱼ = sin(2πj/N)."),
        "4": ("Two-cycle cosine", np.cos(2 * np.pi * 2 * j / n_points),
              two_cycle_bins, "xⱼ = cos(4πj/N)."),
        "5": ("Two-cycle sine", np.sin(2 * np.pi * 2 * j / n_points),
              two_cycle_bins, "xⱼ = sin(4πj/N)."),
        "6": ("Alternating values",
              np.array([1, -1] * (n_points // 2), dtype=float),
              [n_points // 2],
              "xⱼ = (−1)ʲ."),
        "7": ("Repeating [2, 4, 6, 8]",
              np.tile([2, 4, 6, 8], n_points // 4),
              [0, n_points // 4, n_points // 2, 3 * n_points // 4],
              "xⱼ repeats [2, 4, 6, 8]."),
        "8": ("Mixed one-cycle + two-cycle",
              np.cos(2 * np.pi * j / n_points) +
              0.5 * np.sin(2 * np.pi * 2 * j / n_points),
              [1, 2, n_points - 2, n_points - 1],
              "xⱼ = cos(2πj/N) + 0.5 sin(4πj/N)."),
        "9": ("Impulse", np.eye(1, n_points, 0, dtype=float).flatten(),
              list(range(n_points)), "x₀ = 1; xⱼ = 0 for j > 0."),
        "10": ("Ramp", j.astype(float), list(range(n_points)),
               "xⱼ = j."),
    }


def choose_qubit_count():
    print("\nChoose qubit count for the built-in examples (press Enter for 3).")
    while True:
        raw = input("Number of qubits [3]: ").strip()
        if not raw:
            return 3
        try:
            n_qubits = int(raw)
            if n_qubits < 3:
                raise ValueError("Enter at least 3 qubits.")
            return n_qubits
        except ValueError as exc:
            print(f"Invalid qubit count: {exc}")


def evaluate_sinusoidal_sum(expression, n_points):
    sample_angles = 2 * np.pi * np.arange(n_points) / n_points
    values = np.zeros(n_points, dtype=float)
    expected_bins = set()
    harmonics = []
    position = 0

    while position < len(expression):
        match = SINUSOID_TERM.match(expression, position)
        if match is None:
            raise ValueError(
                "Use a sum of terms like 5sin(3t) + 7sin(7t), with integer harmonics."
            )

        sign, amplitude_text, function, harmonic_text = match.groups()
        amplitude = float(amplitude_text) if amplitude_text else 1.0
        if sign == "-":
            amplitude = -amplitude
        harmonic_value = float(harmonic_text) if harmonic_text else 1.0
        if not math.isfinite(amplitude) or not math.isfinite(harmonic_value):
            raise ValueError("Amplitudes and harmonics must be finite numbers.")
        if harmonic_value < 1 or not harmonic_value.is_integer():
            raise ValueError("Harmonics must be positive integers.")

        harmonic = int(harmonic_value)
        harmonics.append(harmonic)
        positive_bin = harmonic % n_points
        negative_bin = (-harmonic) % n_points
        function = function.lower()
        if function == "sin" and positive_bin in (0, n_points // 2):
            wave = np.zeros(n_points)
        else:
            angle = harmonic * sample_angles
            wave = np.sin(angle) if function == "sin" else np.cos(angle)
            expected_bins.update((positive_bin, negative_bin))
        values += amplitude * wave

        position = match.end()
        remainder = expression[position:].strip()
        if remainder and remainder[0] not in "+-":
            raise ValueError("Separate sinusoidal terms with + or -.")

    if not harmonics:
        raise ValueError("Enter at least one sinusoidal term.")
    if not np.any(values):
        raise ValueError("These terms produce an all-zero signal.")

    note = f"x(t) = {expression}; t = 2πj/N, with N = {n_points}."
    if max(harmonics) >= n_points / 2:
        note += " A harmonic at or above the Nyquist limit may alias; increase the qubit count."
    return values, sorted(expected_bins), note


def choose_data(n_points):
    examples = make_examples(n_points)
    print(f"\nChoose an input data set for {n_points} samples:")
    for key, (name, values, expected, note) in examples.items():
        print(f" {key:>2}. {name:<29} expected bins: {format_bins(expected)}")
    print("  C. Enter a custom list; its power-of-two length determines its qubit count.")
    print("  S. Enter a sum of sine/cosine terms, e.g. 5sin(3t) + 7sin(7t).")

    while True:
        choice = input("\nYour choice: ").strip().lower()
        if choice in examples:
            name, values, expected, note = examples[choice]
            return np.asarray(values, dtype=float), name, expected, note
        if choice == "c":
            while True:
                raw = input("Enter a power-of-two-length list, e.g. [1, 0, -1, 0]: ")
                try:
                    parsed = ast.literal_eval(raw)
                    values = np.asarray(parsed, dtype=float)
                    if values.ndim != 1 or len(values) == 0:
                        raise ValueError("Please enter a one-dimensional non-empty list.")
                    if len(values) < 8 or (len(values) & (len(values) - 1)) != 0:
                        raise ValueError("Enter at least 8 values, with a power-of-two length.")
                    if not np.all(np.isfinite(values)):
                        raise ValueError("All values must be finite numbers.")
                    return values, "Custom input", None, "Custom samples xⱼ at tⱼ = 2πj/N."
                except (ValueError, SyntaxError, TypeError) as exc:
                    print(f"Invalid list: {exc}")
        elif choice == "s":
            while True:
                expression = input("Enter terms such as 5sin(3t) + 7sin(7t), with t = 2πj/N: ")
                try:
                    values, expected, note = evaluate_sinusoidal_sum(expression, n_points)
                    return values, "Sinusoidal sum", expected, note
                except ValueError as exc:
                    print(f"Invalid sinusoidal sum: {exc}")
        else:
            print("Please choose 1-10, C, or S.")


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


def format_bins(bins):
    if len(bins) <= 16:
        return str(bins)
    return f"{bins[:8]} ... {bins[-8:]} ({len(bins)} bins)"


def print_bin_table(probabilities, counts=None):
    print("\nFrequency-bin results:")
    print(" Bin   Binary       Probability" +
          ("       Count" if counts is not None else ""))
    n = len(probabilities)
    width = int(math.log2(n))
    for k, p in enumerate(probabilities):
        extra = f"       {counts.get(format(k, f'0{width}b'), 0):>5}" if counts is not None else ""
        print(f" {k:>3}   {format(k, f'0{width}b'):<8}     {p:>10.6f}{extra}")


def plot_bin_probabilities(data, probabilities, counts=None, signal_label=None):
    n = len(probabilities)
    figure_width = max(11, min(n * 1.2, 24))
    fig, (data_ax, ax) = plt.subplots(
        2,
        1,
        figsize=(figure_width, 9),
        gridspec_kw={"height_ratios": [1, 2]},
    )

    sample_angles = 2 * np.pi * np.arange(len(data)) / n
    data_ax.plot(sample_angles, data, marker="o", color="#F58518")
    if len(data) <= 16:
        for sample_angle, value in zip(sample_angles, data):
            data_ax.annotate(
                f"{value:g}",
                (sample_angle, value),
                xytext=(0, 5),
                textcoords="offset points",
                ha="center",
                fontsize=8,
            )
    data_ax.set_title(f"Original signal x(tⱼ), N = {n}\n{signal_label or 'Input samples'}")
    data_ax.set_xticks(
        np.linspace(0, 2 * np.pi, 5),
        ["0", "π/2", "π", "3π/2", "2π"],
    )
    data_ax.set_xlim(0, 2 * np.pi)
    data_ax.set_xlabel("tⱼ = 2πj/N (radians)")
    data_ax.set_ylabel("Input value")
    data_ax.grid(axis="y", linestyle="--", alpha=0.35)

    max_probability = float(np.max(probabilities))
    visible_bins = strongest_bins(
        probabilities, threshold=max_probability * 0.01
    )[:12]
    positions = np.arange(len(visible_bins))
    percentages = probabilities[visible_bins] * 100
    bars = ax.bar(positions, percentages, color="#4C78A8", edgecolor="white")

    for position, (bin_index, bar, percentage) in enumerate(
        zip(visible_bins, bars, percentages)
    ):
        label = f"{percentage:.1f}%"
        if counts is not None:
            bitstring = format(bin_index, f"0{int(math.log2(n))}b")
            label += f"\n{counts.get(bitstring, 0)} shots"
        ax.annotate(
            label,
            (position, bar.get_height()),
            xytext=(0, 4),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=8,
        )

    tick_labels = []
    for bin_index in visible_bins:
        signed_bin = bin_index if bin_index <= n // 2 else bin_index - n
        if signed_bin == 0:
            tick_labels.append(f"bin {bin_index}\nDC\nno period")
        else:
            frequency = abs(signed_bin) / n
            period_days = n / abs(signed_bin)
            tick_labels.append(
                f"bin {bin_index}\nf={frequency:.3g} cycles/day\nT={period_days:g} days"
            )

    ax.set_xticks(positions, tick_labels)
    ax.tick_params(axis="x", labelsize=8)
    ax.set_ylabel("Probability (%)")
    ax.set_xlabel("Most prominent bins, ordered by probability")
    ax.set_title(f"Top {len(visible_bins)} prominent frequency bins")
    ax.set_ylim(0, max(1, float(np.max(percentages, initial=0)) * 1.2))
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    fig.suptitle("Input data and frequency-bin probabilities")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    plt.show()
    plt.close(fig)


def classical_run(x, psi, expected, signal_label):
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
    plot_bin_probabilities(x, probabilities, signal_label=signal_label)
    detected = strongest_bins(probabilities)
    print(f"\nStrongest bins (descending power): {format_bins(detected)}")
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


def quantum_run(x, psi, n_qubits, expected, signal_label):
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
    compiled = transpile(qc, simulator)
    result = simulator.run(compiled, shots=SHOTS).result()

    counts = result.get_counts()
    probabilities = np.zeros(len(x), dtype=float)
    for k in range(len(x)):
        bitstring = format(k, f"0{n_qubits}b")
        probabilities[k] = counts.get(bitstring, 0) / SHOTS

    print(f"\nMeasurement counts from {SHOTS} shots:")
    print(counts)
    print_bin_table(probabilities, counts)
    plot_bin_probabilities(x, probabilities, counts, signal_label)
    detected = strongest_bins(probabilities)
    print(f"\nStrongest measured bins (descending probability): {format_bins(detected)}")
    report_guess(expected, detected)
    print("\nReminder: shots estimate probabilities, not the complex Fourier phases.")
    return probabilities


def report_guess(expected, detected):
    if expected is None:
        print("No preset expectation was supplied. Compare the strongest bins with your visual guess.")
    else:
        expected_set = set(expected)
        detected_set = set(detected)
        print(f"Expected bins for this example: {format_bins(expected)}")
        if expected_set == detected_set:
            print("Result check: the detected bin locations match the expected pattern.")
        elif expected_set.issubset(detected_set):
            print("Result check: all expected bins are present; small extra bins may be numerical or shot noise.")
        elif detected_set.issubset(expected_set):
            print("Result check: detected bins are expected; weaker bins may fall below the display threshold.")
        else:
            print("Result check: the detected bins do not fully match the simple expectation. Inspect the data and powers.")


def main():
    print("=" * 64)
    print("QUANTUM FOURIER TRANSFORM (QFT) PATTERN LAB")
    print("=" * 64)
    print("Explore frequency patterns in 2^n data points.")
    print("Built-in examples default to 8 samples (3 qubits) and can be resized.")

    n_qubits = choose_qubit_count()
    x, name, expected, note = choose_data(2 ** n_qubits)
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
        print(f"Your visual/known expectation: frequency bins {format_bins(expected)}")

    print("\nChoose the transform method:")
    print(" 1. Classical Fourier matrix")
    print(" 2. Quantum Fourier Transform using gates and measurement shots")
    while True:
        method = input("Your choice (1 or 2): ").strip()
        if method in ("1", "2"):
            break
        print("Please enter 1 or 2.")

    if method == "1":
        classical_run(x, psi, expected, note)
    else:
        quantum_run(x, psi, n_qubits, expected, note)

    print("\nDone. Try another pattern or change the input values to explore further.")


if __name__ == "__main__":
    main()
