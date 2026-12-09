# Huffman Source Coding and Hamming Error Correction over a BSC

## Overview

This project simulates a communication system that combines Huffman source coding with binary Hamming error-correcting codes. A source message is first compressed into a variable-length bitstream, divided into fixed-length blocks, and encoded for transmission through a Binary Symmetric Channel (BSC). At the receiver, the syndrome of each received codeword is used to locate and correct a single-bit error.

The simulation measures the bit error rate of the recovered Huffman bitstream and compares it with a theoretical reference based on the Shannon capacity of the BSC.

## Communication process

1. Generate a random message using the source-symbol probabilities.
2. Encode each symbol using its Huffman codeword.
3. Pad the bitstream if necessary and divide it into information blocks.
4. Encode each information block using a binary Hamming code.
5. Transmit the codewords through a BSC.
6. Calculate the syndrome of each received codeword and correct a single-bit error.
7. Extract the original information bits and calculate their bit error rate.
8. Plot the simulated error rate against `(1-p)/p` and mark the Shannon-capacity threshold.

## Huffman source coding

The source alphabet and codewords are:

| Symbol | Probability | Codeword |
|---|---:|---|
| `a` | 0.4 | `1` |
| `b` | 0.3 | `00` |
| `c` | 0.2 | `010` |
| `d` | 0.1 | `011` |

The code is prefix-free: no codeword is the prefix of another. The program generates symbols according to the specified probabilities and concatenates their codewords.

The encoded bitstream is padded with zeroes when its length is not divisible by the Hamming information-block length. These padding bits are included in the bit-error-rate calculation.

## Hamming code parameters

For a binary Hamming code with `r` parity bits:

$$
n = 2^r - 1
$$

$$
k = 2^r - r - 1
$$

Here, `n` is the codeword length and `k` is the number of information bits in each block. The code rate is:

$$
R = \frac{k}{n} = \frac{2^r-r-1}{2^r-1}
$$

## Parity-check matrix and the syndrome convention

The project deliberately preserves the column convention used in the original implementation.

The matrix `Original_H` has `r` rows and `n` columns. Its column at one-based position `j` is the binary representation of the integer `j`, where:

$$
j = 1, 2, \ldots, 2^r - 1
$$

The first row represents the least significant binary digit, the second row represents the next digit, and so on. Thus, the syndrome bits are interpreted in the same order:

$$
s = \text{Original\_H} \, y^T \pmod 2
$$

If the syndrome bits are \(s_0, s_1, \ldots, s_{r-1}\), the corresponding integer is:

$$
j = \sum_{i=0}^{r-1} s_i 2^i
$$

For a single-bit error, this integer `j` directly identifies the one-based position of the error. The decoder corrects that bit by flipping position `j - 1` in the Python list.

This direct syndrome-to-position interpretation is why the decoder uses `Original_H`, not the column-permuted matrix `H`.

## Constructing the generator matrix

A second matrix, `H`, is created by copying `Original_H` and moving the columns corresponding to powers of two to the end. This gives:

$$
H = [A \mid I_r]
$$

The systematic generator matrix in this rearranged coordinate order is:

$$
G_{\text{systematic}} = [I_k \mid A^T]
$$

However, the codewords must use the original coordinate order so that they remain compatible with `Original_H` and its direct syndrome convention.

For this reason, `make_G()` reverses the column swaps when constructing the final `G`. It also builds `place_of_I`, which records where the information coordinates lie in this restored coordinate order. The decoder uses this mapping to extract the information bits in their original order.

The resulting matrices satisfy:

$$
G \, \text{Original\_H}^T = 0
$$

The matrix multiplication and all binary arithmetic are performed modulo 2 (over \(GF(2)\)).

**Important:** Column permutations are not arbitrary changes that can be ignored. A permutation changes the coordinate positions of codewords. This implementation keeps track of the permutation so that the generator matrix, transmitted codewords, syndrome calculation, and information-bit extraction all use compatible coordinate orders.

## Binary Symmetric Channel

The BSC independently flips each bit with probability \(p\):

- `0` changes to `1` with probability \(p\).
- `1` changes to `0` with probability \(p\).
- Either bit remains unchanged with probability \(1-p\).

Thus, \(p\) is the crossover probability, not the probability of a particular direction of change.

## Syndrome decoding

For a received codeword \(y\), the syndrome is:

\[
s=Original\_H\,y^T\pmod 2
\]

- A zero syndrome indicates that the received vector satisfies the parity checks.
- A nonzero syndrome is interpreted as a binary integer.
- Because the columns of `Original_H` are ordered as the binary representations of \(1,\ldots,2^r-1\), the integer gives the one-based error position.
- The decoder flips the bit at that position.

A Hamming code corrects every single-bit error. If two or more bits are changed in one codeword, the syndrome may point to a different single-bit position, causing a miscorrection. The decoder is not designed to reliably correct multiple-bit errors.

After correction, `place_of_I` is used to extract the original information bits in their correct order.

## Shannon-capacity threshold

The capacity of a BSC is:

\[
C(p)=1-H_2(p)
\]

where the binary entropy function is:

\[
H_2(p)=-p\log_2(p)-(1-p)\log_2(1-p)
\]

Equivalently:

\[
C(p)=1+p\log_2(p)+(1-p)\log_2(1-p)
\]

The program numerically finds the value \(p^*\) in the interval \(0<p^*<0.5\) for which:

\[
C(p^*)=R
\]

Here, \(R=k/n\) is the Hamming code rate. The plot uses the horizontal variable:

\[
x=\frac{1-p}{p}
\]

and marks the corresponding threshold:

\[
x^*=\frac{1-p^*}{p^*}
\]

The threshold is a theoretical capacity reference. It does not guarantee that this particular finite-length Hamming code achieves a low error rate at or below \(p^*\). Shannon's channel-coding theorem concerns suitable code families and sufficiently large block lengths; this simulation measures the performance of the specific Hamming code used here.

At the endpoints \(p=0\) and \(p=1\), the BSC capacity is 1: when \(p=1\), every bit is flipped, but the transformation is deterministic and can be reversed.

## Error-rate calculation

The program compares the recovered information bits with the original padded Huffman bitstream:

\[
P_{\mathrm{error}}=
\frac{\text{Number of incorrect recovered information bits}}
{\text{Number of original information bits}}
\]

This is a bit error rate after Hamming decoding. The current program does not Huffman-decode the recovered bitstream, so it does not calculate a source-symbol error rate.

## Requirements

- Python 3
- NumPy
- SciPy
- Matplotlib

Install the dependencies:

```bash
python -m pip install numpy scipy matplotlib
```

## Running the program

Run:

```bash
python huffman_hamming_bsc.py
```

The program first executes its tests, then asks for:

1. The number of channel probabilities (experiments) to evaluate.
2. The number of parity-check bits `r`.
3. The number of source symbols in the generated message.

It then prints the error-rate results and displays the plot.

## Running the tests separately

The test function verifies:

- The binary-number column ordering of `Original_H`.
- The dimensions of `H`, `Original_H`, and `G`.
- The compatibility of the generated codewords with `Original_H`.
- Direct syndrome-to-position correction for every possible single-bit error.
- Correct extraction of information bits using `place_of_I`.
- Error-free transmission through a BSC with `p=0`.
- The Shannon-capacity threshold calculation.

Run the tests independently with:

```bash
python -c "from huffman_hamming_bsc import test_project; test_project()"
```

A successful run ends with:

```text
All project tests passed.
```

## Main functions

| Function | Purpose |
|---|---|
| `channel_capacity(p)` | Calculates BSC capacity. |
| `code_rate(r)` | Calculates the Hamming code rate. |
| `solve_for_p(r)` | Finds the Shannon-capacity threshold. |
| `make_H(r)` | Creates `Original_H` and the column-permuted `H`. |
| `make_G(H, row)` | Constructs `G`, reverses the column permutation, and returns `place_of_I`. |
| `MakeText(...)` | Generates and Huffman-encodes the source message and forms information blocks. |
| `channel(p, codeWords)` | Simulates transmission through the BSC. |
| `correct_block(H, block)` | Calculates the syndrome and corrects a single-bit error using the original binary-column convention. |
| `decode(...)` | Corrects received codewords and extracts the information bits. |
| `VxM(V, M)` | Multiplies matrices over \(GF(2)\). |
| `test_project()` | Runs the project verification tests. |

## Limitations and possible extensions

- The Huffman codewords are supplied directly; the program does not construct a Huffman tree dynamically.
- The Hamming decoder corrects single-bit errors but can miscorrect multiple-bit errors.
- The same generated message is transmitted for each tested crossover probability, as in the original experiment. Averaging results over multiple independently generated messages would make the measured error rates more statistically stable.
- The plot measures bit errors in the recovered Huffman stream, not errors in the decoded source symbols.
- The Shannon threshold is theoretical and should not be interpreted as a guaranteed performance boundary for this particular finite-length code.
