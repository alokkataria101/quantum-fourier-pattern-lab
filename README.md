# Quantum Fourier Transform (QFT) — A Practical 8-Point and 2ⁿ-Point Tutorial

This repository is a hands-on introduction to the Discrete Fourier Transform (DFT), the Fast Fourier Transform (FFT), and the Quantum Fourier Transform (QFT). It starts with small signals whose frequency patterns can be guessed by looking at the data, then compares a classical matrix calculation with a gate-based Qiskit circuit and shot-based measurements.

The aim is understanding, not claiming that a quantum computer is automatically faster or more accurate for ordinary signal analysis.

### Educational stock-data exploration

You can enter a stock time series (for example, 32 closing-price observations)
and use either the classical matrix method or the simulated quantum QFT method
to explore its frequency-bin patterns. This is educational frequency analysis,
not a forecast: the program does not predict future prices or provide
investment advice. Market data is noisy and non-stationary, so patterns in a
short sample should not be treated as reliable predictions. For 32 observations,
the program uses 5 qubits; the reported period is in samples (trading sessions
for typical market data), not necessarily calendar days.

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

<p align="center"><strong>F<sub>N</sub>[k, j] = (1 / √N) · e^(+2πijk/N)</strong></p>

Some classical libraries define the forward DFT with a negative exponent. For real-valued input, the sign convention changes the complex phases/conjugate ordering, but not the power spectrum used in the examples here.

## 2. Why do we use a Fourier transform?

A Fourier transform helps reveal repeating patterns that are not necessarily obvious from the raw values. In this tutorial we use N = 2ⁿ samples, because n qubits have 2ⁿ computational basis states.

Examples:

- A repeating daily or weekly pattern in measurements.
- A vibration sensor containing one or more oscillations.
- A signal made by adding several sine waves.
- A sequence with a trend plus a repeating component.

For eight samples, the frequency-bin labels are 0 through 7. Bin 0 is the constant/DC component. For real-valued data, positive and negative frequency components appear as paired bins: for example, bins 1 and 7 represent the positive/negative one-cycle pair.

A transform does not magically tell us the cause of a pattern. It gives a frequency-domain representation that we can inspect and interpret.

## 3. Start with patterns we can guess by eye

The examples below all have eight samples. Let the sample index be j = 0, 1, …, 7.

### Example A — one complete cosine wave

<p align="center"><strong>xⱼ = cos(2πj / 8)</strong></p>

Approximate data:

```text
[1.000, 0.707, 0.000, -0.707, -1.000, -0.707, 0.000, 0.707]
```

**Visual guess:** one complete cycle occurs across the eight samples. We therefore expect the one-cycle frequency pair: **bins 1 and 7**. The two bins share the power for a real cosine.

### Example B — two complete sine waves

<p align="center"><strong>xⱼ = sin(2π · 2j / 8)</strong></p>

Approximate data:

```text
[0.000, 1.000, 0.000, -1.000, 0.000, 1.000, 0.000, -1.000]
```

**Visual guess:** two cycles occur across the eight samples. We expect **bins 2 and 6**.

### Example C — a repeating four-value sequence

```text
[2, 4, 6, 8, 2, 4, 6, 8]
```

**Visual guess:** the four-value block repeats twice, producing frequency components at bins 2, 4 and 6. Because the values have a non-zero average (5), expect a DC component at bin 0 as well.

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

<p align="center"><strong>xⱼ = cos(2πj / 8) + 0.5 sin(2π · 2j / 8)</strong></p>

**Visual guess:** two components are present: one cycle and two cycles. Expect bins 1, 7, 2 and 6. Their relative powers will differ because the second component has half the amplitude.

### What if the pattern is complicated?

A realistic signal may contain several frequencies, different amplitudes, phase shifts, noise, offsets and trends. Looking at the raw values alone can make those components difficult to separate. The DFT/FFT gives us a systematic frequency-domain view; the QFT gives a quantum way to transform amplitudes into a Fourier basis.

The program lets you choose a known pattern first, make a prediction, and then compare that prediction with the computed frequency-bin power. This is a learning exercise: the transform reveals the components, while interpretation still requires thought.

## 4. Classical Fourier transform using a matrix

For N data points, the normalized Fourier matrix is an N × N matrix:

<p align="center"><strong>F<sub>N</sub>[k, j] = (1 / √N) · ωʲᵏ, where ω = e^(+2πi/N)</strong></p>

Here:

- N = 2ⁿ, where n is the number of qubits in the matching QFT.
- j is the input-sample index, from 0 to N−1.
- k is the output-frequency-bin index, from 0 to N−1.
- i = √−1.
- ω is the Nth root of unity. Its value is determined by N.

### Fourier matrices for 1–4 qubits

For n qubits, the matrix size is N = 2ⁿ and its root of unity is
ω = e^(+2πi/N). Each matrix below uses the positive-exponent convention above.
The 8 × 8 and 16 × 16 matrices are abbreviated; the ellipses stand for the
omitted rows and columns.

**1 qubit — N = 2**

ω₂ = e^(+2πi/2) = −1

```text
F₂ = (1 / √2) ×
⎡  1   1 ⎤
⎣  1  −1 ⎦
```

**2 qubits — N = 4**

ω₄ = e^(+2πi/4) = e^(+iπ/2) = i

```text
F₄ = (1 / 2) ×
⎡ 1   1   1   1 ⎤
⎢ 1   i  −1  −i ⎥
⎢ 1  −1   1  −1 ⎥
⎣ 1  −i  −1   i ⎦
```

**3 qubits — N = 8**

ω₈ = e^(+2πi/8) = e^(+iπ/4) = (1 + i) / √2

```text
F₈ = (1 / √8) ×
⎡ 1   1    1    1   …   1 ⎤
⎢ 1   ω    ω²   ω³  …   ω⁷ ⎥
⎢ 1   ω²   ω⁴   ω⁶  …   ω¹⁴⎥
⎢ 1   ω³   ω⁶   ω⁹  …   ω²¹⎥
⎢ ⋮   ⋮    ⋮    ⋮   ⋱   ⋮ ⎥
⎣ 1   ω⁷   ω¹⁴  ω²¹ …   ω⁴⁹⎦
```

**4 qubits — N = 16**

ω₁₆ = e^(+2πi/16) = e^(+iπ/8)

```text
F₁₆ = (1 / 4) ×
⎡ 1   1    1    1   …   1 ⎤
⎢ 1   ω    ω²   ω³  …   ω¹⁵ ⎥
⎢ 1   ω²   ω⁴   ω⁶  …   ω³⁰ ⎥
⎢ 1   ω³   ω⁶   ω⁹  …   ω⁴⁵ ⎥
⎢ ⋮   ⋮    ⋮    ⋮   ⋱   ⋮ ⎥
⎣ 1   ω¹⁵  ω³⁰  ω⁴⁵ …   ω²²⁵⎦
```

The program generates the matrix from N instead of typing out larger
matrices by hand.

Given an input vector

<p align="center"><strong>x = [x₀, x₁, …, xₙ₋₁]ᵀ</strong></p>

first normalize it using its Euclidean (L2) norm:

<p align="center"><strong>‖x‖₂ = √(Σ |xⱼ|², for j = 0,…,N−1), ψ = x / ‖x‖₂</strong></p>

Then calculate:

<p align="center"><strong>y = F<sub>N</sub>ψ</strong></p>

The classical output yₖ is a complex amplitude for frequency bin k. Its power/probability is:

<p align="center"><strong>P(k) = |yₖ|²</strong></p>

Because F<sub>N</sub> is unitary and ψ is normalized, the probabilities add up to 1:

<p align="center"><strong>Σ P(k) = 1, for k = 0,…,N−1</strong></p>

The program prints the complex transform, the power in every bin, and the strongest bins.

**Important:** the classical matrix calculation is a direct and transparent way to learn the transform. A classical FFT calculates the same DFT much more efficiently for large arrays than a straightforward dense matrix multiplication.

## 5. QFT using quantum gates

A QFT circuit implements the same normalized Fourier basis transformation on a quantum state.

For N = 8, we need three qubits because:

<p align="center"><strong>2³ = 8</strong></p>

### Step 1 — encode the input data

For this demonstration, the program uses **amplitude encoding**:

<p align="center"><strong>|ψ⟩ = (1 / ‖x‖₂) · Σ xⱼ|j⟩ = Σ ψⱼ|j⟩, with j = 0,…,N−1</strong></p>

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

<p align="center"><strong>π / 2 and π / 4</strong></p>

The program builds these gates in loops, so the same construction works for other supported values of n.

### Step 3 — measure using shots

After the QFT, the circuit measures the three qubits. A single measurement gives one bit string, such as `001`; it does not return all eight amplitudes.

The program repeats the circuit, for example, 1,000 shots. It counts how often each bit string occurs and estimates:

<p align="center"><strong>P(k) ≈ count of bin k / number of shots</strong></p>

For an ideal simulator, these measured probabilities should approach the classical matrix probabilities as the number of shots increases. They will not generally be numerically identical because finite-shot sampling is statistical. The simulator is run without a fixed random seed, so each QFT run draws a fresh sample and its counts may vary. This is simulator sampling, not a source of physical quantum randomness.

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
| Input | Classical list of N numbers | Quantum state whose amplitudes encode N numbers |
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

### Interactive choices

The program prompts you for these choices in order:

1. **Number of qubits** — At `Number of qubits [3]:`, press Enter for the
   default of 3 or enter any integer of 3 or more. This sets N = 2ⁿ samples
   for a built-in pattern or a sinusoidal sum.
2. **Input data** — Choose a numbered built-in pattern (`1`–`10`), **C** for
   a custom list, or **S** for a sinusoidal sum:
   - Built-in patterns are generated using the selected number of qubits.
   - **C** accepts a list of at least 8 finite values whose length is a power
     of two. The list length determines the qubit count, regardless of the
     first prompt.
   - **S** asks for a sum of `sin`/`cos` terms, such as `5sin(3t) + 7sin(7t)`.
     It samples that expression using the selected N.
3. **Transform method** — Enter `1` for the classical Fourier matrix or `2`
   for the gate-based Quantum Fourier Transform (QFT).

For example, to run the sinusoidal sum with 16 samples using the QFT, enter:

```text
Number of qubits [3]: 4
Your choice: S
Enter terms such as 5sin(3t) + 7sin(7t), with t = 2πj/N: 5sin(3t) + 7sin(7t)
Your choice (1 or 2): 2
```

The classical option displays the Fourier matrix, transform, per-bin power
table, and a chart. The quantum option displays the amplitude-encoded state,
QFT circuit, shot counts/probabilities, and a chart. Both charts compare the
input signal with its frequency probabilities. You can compare the strongest
measured/computed bins with the expected pattern for built-in examples.

### Entering a sinusoidal sum

At the data menu, choose **S** and enter an expression such as
`5sin(3t) + 7sin(7t)`. Terms may use `sin` or `cos`, an optional amplitude,
and a positive integer harmonic. The program samples the expression at
t = 2πj/N, where j is the sample index and N is the selected number of
samples.

For the example above, choose 4 qubits (N = 16) so the two components appear
without aliasing. The expected bins are 3, 7, 9, and 13. Use enough samples so
N is greater than twice the highest harmonic; otherwise high frequencies can
alias to lower bins.

### Using more qubits

The built-in examples default to 8 samples (3 qubits), but the startup prompt
lets you change their size before choosing a pattern. For n qubits, each
built-in pattern is generated with N = 2ⁿ samples:

| Qubits | Required samples/bins |
|---:|---:|
| 3 (default) | 8 |
| 4 | 16 |
| 5 | 32 |
| 10 | 1,024 |

The same built-in patterns (constant, one-cycle/two-cycle waves, alternating
values, repeating sequence, mixed signal, impulse, and ramp) are regenerated
for the selected sample count. For example, the one-cycle cosine uses bins 1
and N−1, so with 16 samples it appears in bins 1 and 15.

You can also enter a custom list of at least 8 values. Its power-of-two length
determines the qubit count automatically: 8 values use 3 qubits, 16 use 4,
32 use 5, and 1,024 use 10.
More samples provide finer frequency resolution. Large inputs require more
memory and processing, especially for the classical dense-matrix calculation.

Each chart shows the selected input function and N in the upper panel, sampled
at tⱼ = 2πj/N. Its lower panel shows only the most prominent frequency bins
(up to 12), ordered by probability, to keep the plot clear. Each bar is labeled
with its probability percentage; the quantum chart also shows shot counts.
Bin labels include frequency magnitude and repeat period, assuming one input
sample represents one day. For other sample intervals, read these units as
cycles per sample and samples per period. The DC bin has no oscillation period.

The program determines the number of qubits from the selected built-in size or
custom input length:

<p align="center"><strong>n = log₂(N)</strong></p>

For example, 8 points require 3 qubits; 16 points require 4 qubits. This program requires at least 3 qubits; custom input lengths must be powers of two with at least 8 values.

### Built-in data choices

The menu includes:

1. Constant signal — DC/bin 0.
2. One-cycle cosine — bins 1 and 7.
3. One-cycle sine — bins 1 and 7.
4. Two-cycle cosine — bins 2 and 6.
5. Two-cycle sine — bins 2 and 6.
6. Alternating values — bin 4.
7. Repeating `[2, 4, 6, 8]` — bins 0, 2, 4 and 6.
8. Mixed one-cycle and two-cycle signal — bins 1, 2, 6 and 7.
9. Impulse — energy spread across all bins.
10. Ramp — DC plus a broad set of frequency components.

The exact numerical powers depend on the data and normalization. The listed bins show the default eight-point examples; the expected bins scale with the selected sample count.

## 8. A note on phases and frequency bins

A sine and a cosine at the same frequency have the same frequency-bin locations but different complex phases. Looking only at power tells us **where** the frequency energy is, but not the full phase information.

For a real-valued sequence, bins k and N−k are conjugate-frequency partners. For example, with N = 8, bins 1 and 7 form a pair, and bins 2 and 6 form another pair. Bin 0 is DC; bin 4 is the Nyquist bin.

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
