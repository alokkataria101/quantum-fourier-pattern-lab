# Fourier Basics: From the QFT Matrix to Quantum Gates

This note builds the Quantum Fourier Transform (QFT) matrix, shows the
matrices for one, two, and three qubits, then gives a general gate routine and
step-by-step one- and two-qubit examples.

Throughout, the convention is the **positive-exponent QFT**:
the phase is $e^{+2\pi ixy/N}$. Basis states are ordered from most
significant bit (MSB) on the left to least significant bit (LSB) on the
right.

## 1. Start with the general n-qubit QFT matrix

For $n$ qubits, the matrix has $N = 2^n$ rows and $N = 2^n$ columns. Label the input
column by $x$ and output row by $y$, where $x,y = 0,1,\ldots,N-1$. The QFT matrix with
the positive-exponent convention is defined entry by entry as

$$
(F_N)_{y,x}
= \frac{1}{\sqrt{N}}e^{2\pi ixy/N},
\qquad x,y=0,1,\ldots,N-1.
$$

Equivalently, define the Nth root of unity

$$
\omega_N=e^{+2\pi i/N}.
$$

Then the entries are

$$
(F_N)_{y,x}=\frac{1}{\sqrt{N}}\omega_N^{xy}.
$$

To prepare any QFT matrix, substitute the desired qubit count $n$, calculate
$N = 2^n$, evaluate each entry using the formula, and place it in row $y$ and
column $x$. Each column $x$ gives the output amplitudes for input basis state
$|x\rangle$.

## 2. Use the same formula for one, two, and three qubits

The examples below all use the same entry rule from Section 1:
$F_N[y,x] = \omega_N^{xy}/\sqrt{N}$.

### One qubit: N = 2

With $n=1$, $N=2$, and $\omega_2=e^{+2\pi i/2}=-1$:

$$
F_2
=\frac{1}{\sqrt{2}}
\begin{bmatrix}
1 & 1\\
1 & -1
\end{bmatrix}.
$$

### Two qubits: N = 4

With $n=2$, $N=4$, and $\omega_4=e^{+2\pi i/4}=i$:

$$
F_4
=\frac{1}{2}
\begin{bmatrix}
1 & 1  & 1  & 1 \\
1 & i  & -1 & -i \\
1 & -1 & 1  & -1 \\
1 & -i & -1 & i
\end{bmatrix}.
$$

### Three qubits: N = 8

With $n=3$, $N=8$, and $\omega_8=e^{+2\pi i/8}=e^{+i\pi/4}$:

$$
F_8=\frac{1}{\sqrt{8}}
\begin{bmatrix}
1 & 1 & 1 & 1 & 1 & 1 & 1 & 1\\
1 & \omega & \omega^2 & \omega^3 & \omega^4 & \omega^5 & \omega^6 & \omega^7\\
1 & \omega^2 & \omega^4 & \omega^6 & 1 & \omega^2 & \omega^4 & \omega^6\\
1 & \omega^3 & \omega^6 & \omega & \omega^4 & \omega^7 & \omega^2 & \omega^5\\
1 & \omega^4 & 1 & \omega^4 & 1 & \omega^4 & 1 & \omega^4\\
1 & \omega^5 & \omega^2 & \omega^7 & \omega^4 & \omega & \omega^6 & \omega^3\\
1 & \omega^6 & \omega^4 & \omega^2 & 1 & \omega^6 & \omega^4 & \omega^2\\
1 & \omega^7 & \omega^6 & \omega^5 & \omega^4 & \omega^3 & \omega^2 & \omega
\end{bmatrix},
\qquad \omega=\omega_8.
$$

## 3. Apply the general QFT to a state

For $n$ qubits, the number of basis states is $N=2^n$. Define

$$
\omega_N=e^{+2\pi i/N}.
$$

The positive-exponent QFT maps a basis state $|x\rangle$ to

$$
\operatorname{QFT}_N\lvert x\rangle
=\frac{1}{\sqrt{N}}\sum_{y=0}^{N-1}
\omega_N^{xy}\lvert y\rangle.
$$

Equivalently, the matrix is

$$
(F_N)_{y,x}
=\frac{1}{\sqrt{N}}\omega_N^{xy},
\qquad x,y=0,\ldots,N-1.
$$

For a general input state with amplitudes $a_x$, the output amplitudes $b_y$ are

$$
b_y=\sum_{x=0}^{N-1}(F_N)_{y,x}a_x,
\qquad
\begin{bmatrix}b_0\\b_1\\\vdots\\b_{N-1}\end{bmatrix}
=F_N
\begin{bmatrix}a_0\\a_1\\\vdots\\a_{N-1}\end{bmatrix}.
$$

## 4. A generic Qiskit gate routine

Use qubit $q_0$ as the LSB and $q_{n-1}$ as the MSB. In Qiskit, the exact
positive-exponent transform can be built as follows:

```python
from math import pi
from qiskit import QuantumCircuit


def apply_positive_qft(qc: QuantumCircuit, n_qubits: int) -> QuantumCircuit:
    """Apply the positive-exponent QFT to qubits 0 through n_qubits - 1."""
    if n_qubits < 1 or n_qubits > qc.num_qubits:
        raise ValueError("n_qubits must be between 1 and qc.num_qubits.")

    for target in range(n_qubits - 1, -1, -1):
        qc.h(target)
        for control in range(target - 1, -1, -1):
            angle = pi / (2 ** (target - control))
            qc.cp(+angle, control, target)

    for left in range(n_qubits // 2):
        qc.swap(left, n_qubits - 1 - left)

    return qc
```

The controlled-phase angle for qubits $q_i$ and $q_j$, with $i<j$, is

$$
\theta_{i,j}=+\frac{\pi}{2^{j-i}}.
$$

Thus, adjacent qubits use $+\pi/2$, qubits with one qubit between them use $+\pi/4$,
and the angle continues halving as the separation grows. The final swaps
reverse the qubit order back to the standard basis order $|q_{n-1}\ldots q_0\rangle$.

For $n=3$, the routine applies $H(q_2)$, $CP(+\pi/2)$ between $q_1$ and $q_2$,
$CP(+\pi/4)$ between $q_0$ and $q_2$, $H(q_1)$, $CP(+\pi/2)$ between $q_0$ and $q_1$, $H(q_0)$, and
$SWAP(q_0,q_2)$.

This exact routine uses $n$ Hadamard gates, $n(n-1)/2$ controlled-phase gates,
and floor(n/2) SWAP gates. To implement the negative-exponent convention,
negate each controlled-phase angle.

## 5. Expanded gate steps for one qubit

For one qubit, N = 2 and the QFT matrix is

$$
F_2
=\frac{1}{\sqrt{2}}
\begin{bmatrix}
1 & 1\\
1 & -1
\end{bmatrix}
=H.
$$

Therefore, the circuit consists of a single Hadamard gate:

```text
q0: ---H---
```

Its action on the two basis states is

$$
\operatorname{QFT}_2\lvert 0\rangle
=\frac{\lvert 0\rangle+\lvert 1\rangle}{\sqrt{2}},
\qquad
\operatorname{QFT}_2\lvert 1\rangle
=\frac{\lvert 0\rangle-\lvert 1\rangle}{\sqrt{2}}.
$$

For N = 2, the positive- and negative-exponent conventions give the same
matrix because the only nontrivial phase is $-1$.

## 6. Expanded gate steps for two qubits

Use basis order $|q_1q_0\rangle$, where $q_1$ is the MSB and $q_0$ is the LSB. The positive
two-qubit QFT circuit applies:

1. H to $q_1$.
2. $CP(+\pi/2)$ between $q_0$ and $q_1$.
3. H to $q_0$.
4. $SWAP(q_0,q_1)$ to restore the standard output-bit order.

```text
q1: ---H--o-------X---
         |
q0: ------P(pi/2)--H--X--
```

For a worked example, start with $|x=1\rangle=|01\rangle$. After H on $q_1$:

$$
\lvert 01\rangle
\longrightarrow
\frac{1}{\sqrt{2}}\Big(\lvert 01\rangle+\lvert 11\rangle\Big).
$$

The controlled-phase gate multiplies $|11\rangle$ by $e^{+i\pi/2}=i$:

$$
\frac{1}{\sqrt{2}}\Big(\lvert 01\rangle+i\lvert 11\rangle\Big).
$$

After H on $q_0$, expand in the ordered basis $|q_1q_0\rangle$:

$$
\frac{1}{2}\Big(
\lvert 00\rangle-\lvert 01\rangle
+i\lvert 10\rangle-i\lvert 11\rangle
\Big).
$$

Finally, SWAP exchanges $|01\rangle$ and $|10\rangle$:

$$
\begin{aligned}
\operatorname{QFT}_4\lvert 1\rangle
&=\frac{1}{2}\Big(
\lvert 00\rangle+i\lvert 01\rangle
-\lvert 10\rangle-i\lvert 11\rangle
\Big)\\
&=\frac{1}{2}\Big(
\lvert 0\rangle+i\lvert 1\rangle
-\lvert 2\rangle-i\lvert 3\rangle
\Big).
\end{aligned}
$$

This is column 1 of $F_4$, so the gate sequence agrees with the matrix
constructed in Section 1.
