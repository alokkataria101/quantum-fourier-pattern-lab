# Quantum Fourier Transform (QFT) — A Practical 8-Point and 2ⁿ-Point Tutorial

This repository is a hands-on introduction to the Discrete Fourier Transform (DFT), the Fast Fourier Transform (FFT), and the Quantum Fourier Transform (QFT). It starts with small signals whose frequency patterns can be guessed by looking at the data, then compares a classical matrix calculation with a gate-based Qiskit circuit and shot-based measurements.

The aim is understanding, not claiming that a quantum computer is automatically faster or more accurate for ordinary signal analysis.

## Repository

GitHub repository: [alokkataria101/quantum-fourier-pattern-lab](https://github.com/alokkataria101/quantum-fourier-pattern-lab)

Repository files:

```text
quantum-fourier-pattern-lab/
├── README.md
├── qft_pattern_lab.py
└── requirements.txt
```

Python program: [`qft_pattern_lab.py`](qft_pattern_lab.py)

---

## 1. What are DFT, FFT and QFT?

A Fourier transform changes the way we describe data.

- In the time/domain view, we see the original sequence of measurements: for example, eight daily values.
- In the frequency/domain view, we see how much of each repeating frequency is present in that sequence.

The **Discrete Fourier Transform (DFT)** is the mathematical operation that converts a finite sequence into frequency components. The **Fast Fourier Transform (FFT)** is a family of efficient classical algorithms for calculating the DFT. The **Quantum Fourier Transform (QFT)** is the quantum-circuit operation that performs the corresponding Fourier basis change on quantum-state amplitudes.

For this tutorial, use this positive-exponent convention:

\[
F_N[k,j] = \frac{1}{\sqrt{N}} e^{+2\pi i jk/N}
\]

Some classical libraries define the forward DFT with a negative exponent. For real-valued input, the sign convention changes the complex phases/conjugate ordering, but not the power spectrum used in the examples here.

## 2. Why do we use a Fourier transform?

A Fourier transform helps reveal repeating patterns that are not necessarily obvious from the raw values. In this tutorial we use \(N=2^n\) samples, because \(n\) qubits have \(2^n\) computational basis states.

Examples:

- A repeating daily or weekly pattern in measurements.
- A vibration sensor containing one or more oscillations.
- A signal made by adding several sine waves.
- A sequence with a trend plus a repeating component.

For eight samples, the frequency-bin labels are 0 through 7. Bin 0 is the constant/DC component. For real-valued data, positive and negative frequency components appear as paired bins: for example, bins 1 and 7 represent the positive/negative one-cycle pair.

A transform does not magically tell us the cause of a pattern. It gives a frequency-domain representation that we can inspect and interpret.

## 3. Start with patterns we can guess by eye

The examples below all have eight samples. Let the sample index be \(j=0,1,\ldots,7\).

### Example A — one complete cosine wave

\[
x_j = \cos\left(\frac{2\pi j}{8}\right)
\]

Approximate data:

```text
[1.000, 0.707, 0.000, -0.707, -1.000, -0.707, 0.000, 0.707]
```

**Visual guess:** one complete cycle occurs across the eight samples. We therefore expect the one-cycle frequency pair: **bins 1 and 7**. The two bins share the power for a real cosine.

### Example B — two complete sine waves

\[
x_j = \sin\left(\frac{2\pi \cdot 2j}{8}\right)
\]

Approximate data:

```text
[0.000, 1.000, 0.000, -1.000, 0.000, 1.000, 0.000, -1.000]
```

**Visual guess:** two cycles occur across the eight samples. We expect **bins 2 and 6**.

### Example C — a repeating four-value sequence

```text
[2, 4, 6, 8, 2, 4, 6, 8]
```

**Visual guess:** the four-value block repeats twice. That is a two-cycle pattern across the full eight-sample window, so expect bins 2 and 6. Because the values have a non-zero average (5), expect a DC component at bin 0 as well.

### Example D — alternating values

```text
[1, -1, 1, -1, 1, -1, 1, -1]
```

**Visual guess:** the value changes sign at every sample. This is the highest representable alternating pattern for eight samples, so expect bin 4.

### Example E — constant values

```text
[3, 3, 3, 3, 3, 3, 3, 3]
```

**Visual guess:** there is no oscillation; only a constant offset. Expect bin 0.

### Example F — a mixture

\[
x_j =
\cos\left(\frac{2\pi j}{8}\right)
+0.5\sin\left(\frac{2\pi\cdot2j}{8}\right)
\]

**Visual guess:** two components are present: one cycle and two cycles. Expect bins 1, 7, 2 and 6. Their relative powers will differ because the second component has half the amplitude.

### What if the pattern is complicated?

A realistic signal may contain several frequencies, different amplitudes, phase shifts, noise, offsets and trends. Looking at the raw values alone can make those components difficult to separate. The DFT/FFT gives us a systematic frequency-domain view; the QFT gives a quantum way to transform amplitudes into a Fourier basis.

The program lets you choose a known pattern first, make a prediction, and then compare that prediction with the computed frequency-bin power. This is a learning exercise: the transform reveals the components, while interpretation still requires thought.

## 4. Classical Fourier transform using a matrix

For \(N\) data points, the normalized Fourier matrix is an \(N\times N\) matrix:

\[
F_N[k,j] = \frac{1}{\sqrt{N}}\omega^{jk},
\qquad
\omega = e^{+2\pi i/N}
\]

Here:

- \(N=2^n\), where \(n\) is the number of qubits in the matching QFT.
- \(j\) is the input-sample index, from \(0\) to \(N-1\).
- \(k\) is the output-frequency-bin index, from \(0\) to \(N-1\).
- \(i=\sqrt{-1}\).
- \(\omega\) is the \(N\)th root of unity. Its value is determined by \(N\).

For three qubits, \(N=8\):

\[
\omega=e^{+2\pi i/8}=e^{+i\pi/4}
\]

The matrix entries are powers of \(\omega\). We do not need to type an \(8\times8\) matrix by hand. The program generates it from \(N\).

Given an input vector

\[
x =
\begin{bmatrix}
x_0 & x_1 & \cdots & x_{N-1}
\end{bmatrix}^{T},
\]

first normalize it using its Euclidean (L2) norm:

\[
\|x\|_2 = \sqrt{\sum_{j=0}^{N-1}|x_j|^2},
\qquad
\psi = \frac{x}{\|x\|_2}
\]

Then calculate:

\[
y=F_N\psi
\]

The classical output \(y_k\) is a complex amplitude for frequency bin \(k\). Its power/probability is:

\[
P(k)=|y_k|^2
\]

Because \(F_N\) is unitary and \(\psi\) is normalized, the probabilities add up to 1:

\[
\sum_{k=0}^{N-1}P(k)=1
\]

The program prints the complex transform, the power in every bin, and the strongest bins.

**Important:** the classical matrix calculation is a direct and transparent way to learn the transform. A classical FFT calculates the same DFT much more efficiently for large arrays than a straightforward dense matrix multiplication.

## 5. QFT using quantum gates

A QFT circuit implements the same normalized Fourier basis transformation on a quantum state.

For \(N=8\), we need three qubits because:

\[
2^3=8
\]

### Step 1 — encode the input data

For this demonstration, the program uses **amplitude encoding**:

\[
|\psi\rangle
=
\frac{1}{\|x\|_2}
\sum_{j=0}^{N-1}x_j|j\rangle
=
\sum_{j=0}^{N-1}\psi_j|j\rangle
\]

For example, the eight input values become the amplitudes of the eight computational basis states:

```text
|000>, |001>, |010>, |011>, |100>, |101>, |110>, |111>
```

The input vector must be non-zero. Qiskit's `initialize` instruction prepares this state in the simulator. State preparation is a real part of the algorithm, not a free operation. For arbitrary classical data, preparing the amplitudes can be costly on actual hardware.

### Step 2 — apply the QFT gates

The circuit is built from:

- **Hadamard (H) gates**, which create and combine equal-weight basis contributions.
- **Controlled phase (CP) gates**, which apply phase rotations conditional on another qubit.
- **SWAP gates**, which reverse the qubit order so that measured bit strings line up with the conventional frequency-bin numbering used in this tutorial.

For three qubits, the controlled phase angles include:

\[
\frac{\pi}{2}
\quad\text{and}\quad
\frac{\pi}{4}
\]

The program builds these gates in loops, so the same construction works for other supported values of \(n\).

### Step 3 — measure using shots

After the QFT, the circuit measures the three qubits. A single measurement gives one bit string, such as `001`; it does not return all eight amplitudes.

The program repeats the circuit, for example, 1,000 shots. It counts how often each bit string occurs and estimates:

\[
P(k)\approx
\frac{\text{count of bin }k}{\text{number of shots}}
\]

For an ideal simulator, these measured probabilities should approach the classical matrix probabilities as the number of shots increases. They will not generally be numerically identical because finite-shot sampling is statistical.

On real quantum hardware, gate imperfections, readout errors, decoherence and other noise can cause additional deviations.

### What does measurement give us — and what does it not give us?

This distinction is essential:

- The classical matrix calculation can display each complex Fourier coefficient, including its phase.
- Standard computational-basis measurement after QFT estimates the probability/power in each frequency bin.
- It does not directly reveal the complete complex coefficient or its phase from one ordinary measurement run.

Therefore, when we say the classical and quantum results should be almost the same in this tutorial, we mean that their frequency-bin probability/power distributions should agree within shot-sampling variation (and, on hardware, noise). We are not claiming that a basic measurement returns the full complex DFT output.

## 6. Classical matrix vs quantum gates

| Topic | Classical matrix / FFT | Quantum gates + shots |
|---|---|---|
| Input | Classical list of \(N\) numbers | Quantum state whose amplitudes encode \(N\) numbers |
| Transform | Matrix multiplication or FFT algorithm | H, controlled-phase and SWAP gates |
| Output | Complex Fourier coefficients | Measurement samples from Fourier-bin probabilities |
| Frequency interpretation | Magnitude/power and phase can be calculated | Bin probabilities estimated from repeated shots |
| Data preparation | Data is already in classical memory | State preparation/encoding is required |
| Practical note | Direct, mature and efficient for ordinary signal analysis | Interesting quantum operation, but encoding and measurement matter |

For ordinary classical data analysis, the classical DFT/FFT is generally the sensible practical choice. It is direct, efficient, easy to inspect and gives the complex coefficients.

QFT remains an important quantum operation and a building block in quantum algorithms. It is worth learning because it demonstrates how quantum gates transform amplitudes and how measurement produces statistical information. But this tutorial does not claim that a quantum computer is better for conventional Fourier analysis of a classical list. Efficiently loading arbitrary classical data into amplitudes and extracting useful output are significant challenges.

Quantum computing is a developing field with future potential; the usefulness depends on the complete algorithm and application, not on the QFT circuit alone.

## 7. Run the interactive Python tutorial

### Create and activate a virtual environment

A virtual environment keeps this project's Python packages separate from packages used by other projects.

Use Python 3.10 or later. Open a terminal in the repository directory (`quantum-fourier-pattern-lab`) before running these commands.

#### macOS or Linux

```bash
python3 -m venv .venv
source .venv/bin/activate
```

#### Windows: PowerShell

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
```

If PowerShell blocks script execution, allow activation for the current user:

```powershell
Set-ExecutionPolicy -Scope CurrentUser -ExecutionPolicy RemoteSigned
```

Then activate the environment again.

#### Windows: Command Prompt

```bat
py -m venv .venv
.venv\Scripts\activate.bat
```

When the environment is active, the terminal prompt normally starts with `(.venv)`. Install the dependencies with:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Verify that the required packages are available:

```bash
python -c "import numpy, qiskit, qiskit_aer; print('Dependencies are ready')"
```

### Run the program

With `.venv` activated, start the tutorial:

```bash
python qft_pattern_lab.py
```

To stop using the virtual environment, run:

```bash
deactivate
```

For a later session, enter the repository directory and activate `.venv` again. macOS/Linux uses `source .venv/bin/activate`; Windows PowerShell uses `.venv\Scripts\Activate.ps1`; Windows Command Prompt uses `.venv\Scripts\activate.bat`.

The program asks you to:

1. Select one of the built-in patterns, or enter your own list such as `[2, 4, 6, 8, 2, 4, 6, 8]`.
2. Confirm that the number of data points is a power of two: 2, 4, 8, 16, 32, and so on.
3. Select Classical matrix or Quantum gates.
4. For the classical option, see how the Fourier matrix is generated and inspect the transform and power in each bin.
5. For the quantum option, see the amplitude-encoded state, the QFT circuit, and the counts/probabilities estimated from shots.
6. Compare the strongest measured/computed bins with the expected pattern for the built-in examples.

The program chooses the number of qubits automatically:

\[
n=\log_2(N)
\]

For example, 8 points require 3 qubits; 16 points require 4 qubits. The number of points must be a power of two for this \(n\)-qubit demonstration.

### Built-in data choices

The menu includes:

1. Constant signal — DC/bin 0.
2. One-cycle cosine — bins 1 and 7.
3. One-cycle sine — bins 1 and 7.
4. Two-cycle cosine — bins 2 and 6.
5. Two-cycle sine — bins 2 and 6.
6. Alternating values — bin 4.
7. Repeating `[2, 4, 6, 8]` — bins 0, 2 and 6.
8. Mixed one-cycle and two-cycle signal — bins 1, 2, 6 and 7.
9. Impulse — energy spread across all bins.
10. Ramp — DC plus a broad set of frequency components.

The exact numerical powers depend on the data and normalization. The listed bins are the expected locations of non-zero or dominant components for the ideal eight-point examples.

## 8. A note on phases and frequency bins

A sine and a cosine at the same frequency have the same frequency-bin locations but different complex phases. Looking only at power tells us **where** the frequency energy is, but not the full phase information.

For a real-valued sequence, bins \(k\) and \(N-k\) are conjugate-frequency partners. For example, with \(N=8\), bins 1 and 7 form a pair, and bins 2 and 6 form another pair. Bin 0 is DC; bin 4 is the Nyquist bin.

A finite sample window can also cause spectral leakage when a signal does not complete an integer number of cycles in the sampled interval. This tutorial begins with clean examples whose frequencies fit the eight-point window, so their expected bins are easy to recognize.

## 9. Suggested learning sequence

1. Run the one-cycle cosine using the classical matrix.
2. Predict bins 1 and 7 before looking at the output.
3. Run the same input using quantum gates and compare the shot probabilities.
4. Repeat with the two-cycle sine and the repeating `[2, 4, 6, 8]` sequence.
5. Try the mixed signal and notice that more than one frequency pair appears.
6. Enter 16 values of your own and observe that the program automatically uses four qubits.
7. Increase the shot count and observe how the quantum probability estimates become more stable.

The central lesson is: the transform exposes frequency structure; the user still has to interpret what that structure means.
