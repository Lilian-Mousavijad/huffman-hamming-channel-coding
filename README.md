# Huffman Source Coding and Hamming Error Correction over a BSC

## Overview

This project simulates a digital communication system that combines Huffman source coding with binary Hamming error-correcting codes. A randomly generated source message is compressed into a variable-length bitstream, divided into fixed-length information blocks, and encoded before transmission through a Binary Symmetric Channel (BSC). At the receiver, syndrome decoding is used to correct single-bit errors in each received Hamming codeword.

The program measures the bit error rate of the recovered Huffman bitstream and compares the simulation results with a theoretical reference derived from the Shannon capacity of the BSC.

## Communication process

1. Generate a random source message using the specified symbol probabilities.
2. Encode each source symbol with its Huffman codeword.
3. Pad the encoded bitstream with zeros when necessary and divide it into information blocks.
4. Encode each information block with a binary Hamming code.
5. Transmit the codewords through a BSC, where each bit is independently flipped with probability `p`.
6. Calculate the syndrome of each received codeword and correct a single-bit error when present.
7. Extract the information bits and calculate the bit error rate.
8. Plot the measured error rate against `(1-p)/p` and mark the Shannon-capacity threshold.

## Huffman source coding

The source alphabet and its assigned codewords are:

| Symbol | Probability | Codeword |
|---|---:|---|
| `a` | 0.4 | `1` |
| `b` | 0.3 | `00` |
| `c` | 0.2 | `010` |
| `d` | 0.1 | `011` |

The code is prefix-free: no codeword is the prefix of another. The program generates symbols according to the given probabilities and concatenates their codewords to form the source bitstream.

If the bitstream length is not divisible by the Hamming information-block length, zeros are appended. These padding bits are included in the bit-error-rate calculation.

## Hamming code parameters

For a binary Hamming code with `r` parity-check bits, the codeword length is:

$$
n = 2^r - 1
$$

The number of information bits in each block is:

$$
k = 2^r - r - 1
$$

The code rate is:

$$
R = \frac{k}{n} = \frac{2^r-r-1}{2^r-1}
$$

## Parity-check and generator matrices

The matrix `Original_H` has `r` rows and `n` columns. Its column at one-based position `j` is the binary representation of the integer `j`, with the least significant bit in the first row. The columns therefore represent the integers from 1 to `2^r - 1`.

A second matrix, `H`, is created by moving the columns corresponding to powers of two to the end of `Original_H`. This rearrangement gives the matrix the form:

$$
H = [A \mid I_r]
$$

where `I_r` is the `r` by `r` identity matrix. The generator matrix is constructed in systematic form:

$$
G = [I_k \mid A^T]
$$

The implementation uses the permuted matrix `H` consistently when constructing codewords and performing syndrome decoding. The resulting matrices satisfy:

$$
G H^T = 0 \pmod 2
$$

All matrix operations for the code are performed over the binary field, `GF(2)`, so additions and multiplications are evaluated modulo 2.

## Binary Symmetric Channel

The BSC independently flips each transmitted bit with probability `p`:

- `0` changes to `1` with probability `p`.
- `1` changes to `0` with probability `p`.
- Either bit remains unchanged with probability `1-p`.

Thus, `p` is the bit-flip or crossover probability.

## Syndrome decoding

For a received codeword represented by the vector `y`, the syndrome is:

$$
s = H y^T \pmod 2
$$

- A zero syndrome means that the received vector satisfies the parity checks.
- A nonzero syndrome is matched with the corresponding column of `H`.
- The matching column identifies the bit position that the decoder flips.

A Hamming code can correct every single-bit error. If two or more bits are changed in the same codeword, the syndrome may identify an incorrect single-bit position, resulting in a miscorrection. The decoder is not designed to reliably correct multiple-bit errors.

After correction, the first `k` positions of each systematic codeword are extracted as the information block.

## What Does the Experiment Aim to Show?

The main objective of this experiment is to investigate how effectively a Hamming code protects transmitted information against errors in a Binary Symmetric Channel (BSC), and how its performance changes as the channel becomes increasingly noisy.

For a fixed Hamming code configuration, the code rate \(R=k/n\) remains constant. However, the channel capacity depends on the crossover probability \(p\), which determines the probability of a transmitted bit being flipped. By varying \(p\), the experiment examines how the residual bit error rate changes after syndrome-based error correction.

To provide a theoretical reference for this evaluation, the program calculates the crossover probability \(p^*\) at which the BSC capacity equals the Hamming code rate:

\[
C(p^*)=R
\]

The value \(p^*\) is obtained numerically by solving this equation. It represents the Shannon-capacity threshold for the selected code rate and provides a reference point against which the simulated results can be examined.

The experiment therefore brings together two aspects of channel coding: the theoretical capacity of a communication channel and the practical error-correction performance of a specific Hamming code.

## Interpreting the Plot

The plot illustrates the relationship between the channel's crossover probability and the residual information-bit error rate after Hamming decoding.

The horizontal axis represents the transformed crossover probability:

\[
x=\frac{1-p}{p}
\]

The vertical axis represents the proportion of information bits that remain incorrect after decoding:

\[
P_{\mathrm{error}}=
\frac{\text{Number of incorrect recovered information bits}}
{\text{Total number of information bits}}
\]

The horizontal axis uses a logarithmic scale, while the vertical axis uses a symmetric logarithmic scale to accommodate zero error rates.

The vertical dashed line marks the transformed Shannon-capacity threshold:

\[
x^*=\frac{1-p^*}{p^*}
\]

This reference line indicates where the theoretical channel capacity equals the rate of the selected Hamming code.

Because the horizontal axis uses \((1-p)/p\), its direction is the reverse of the original crossover probability:

- **To the left of the reference line:** larger crossover probabilities correspond to noisier channel conditions. More transmission errors occur, and the decoder generally leaves a higher proportion of residual errors.
- **To the right of the reference line:** smaller crossover probabilities correspond to more reliable channel conditions. Hamming decoding generally achieves a lower residual bit error rate.
- **At the reference line:** the channel capacity equals the code rate, providing a theoretical benchmark for interpreting the experimental results.

The resulting curve illustrates how the error-correction performance changes across different channel conditions. The transition in residual error rate reflects the ability and limitations of the selected Hamming code when dealing with increasing levels of transmission noise.

Importantly, the Shannon-capacity threshold is a theoretical reference, not a guaranteed boundary at which this particular Hamming code suddenly stops working. The simulation evaluates a specific finite-length code, whereas Shannon's capacity theorem concerns the theoretical limits achievable by suitable coding schemes.
## Error-rate calculation

The program compares the recovered information bits with the original padded Huffman bitstream. The measured bit error rate is:

$$
P_{\mathrm{error}} =
\frac{\text{Number of incorrect recovered information bits}}
{\text{Number of original information bits}}
$$

This is the bit error rate after Hamming decoding. The current implementation does not Huffman-decode the recovered bitstream, so it does not calculate a source-symbol error rate.

## Requirements

- Python 3
- NumPy
- SciPy
- Matplotlib

Install the dependencies from PowerShell, Command Prompt, or a terminal:

```bash
python -m pip install numpy scipy matplotlib
```

## Running the program

Run:

```bash
python huffman_hamming_bsc.py
```

The program first runs the verification tests without opening the test plot. It then asks for:

1. The number of channel crossover probabilities to evaluate.
2. The number of parity-check bits, `r`.
3. The number of source symbols in the generated message.

It prints the generated message, bitstream length, and measured bit error rate for each channel probability, then displays the plot for the requested experiment.

## Running the tests separately

Run:

```bash
python -c "from huffman_hamming_bsc import test_project; test_project()"
```

The test function checks:

- That the Huffman code is prefix-free and the source probabilities sum to one.
- The dimensions and systematic structure of the parity-check and generator matrices.
- That an encoded information block satisfies the parity checks.
- That every possible single-bit error in a test codeword is corrected.
- That transmission through a BSC with `p = 0` preserves the codeword and allows exact information recovery.
- The BSC capacity at its endpoints and the numerical Shannon-threshold calculation.

It prints the details of each check and, after the checks pass, runs a reproducible simulation with a fixed random seed and displays a test plot. To run the checks without opening a plot from another Python script, use `test_project(show_plot=False)`.

## Main functions

| Function | Purpose |
|---|---|
| `channel_capacity(p)` | Calculates the capacity of a BSC. |
| `code_rate(r)` | Calculates the rate of a binary Hamming code. |
| `solve_for_p(r)` | Finds the Shannon-capacity threshold. |
| `make_H(r)` | Creates the original binary-column matrix and its column-permuted version. |
| `make_G(H, row)` | Constructs the systematic generator matrix. |
| `MakeText(...)` | Generates a source message, Huffman-encodes it, and forms information blocks. |
| `channel(p, codeWords)` | Simulates transmission through the BSC. |
| `correct_block(H, block)` | Uses the syndrome to correct a single-bit error. |
| `decode(...)` | Corrects received codewords and extracts information bits. |
| `VxM(V, M)` | Multiplies matrices over `GF(2)`. |
| `run_experiment(...)` | Runs the transmission simulation for a set of crossover probabilities. |
| `plot_results(...)` | Plots the measured bit error rates and capacity threshold. |
| `test_project(...)` | Runs verification tests and, by default, displays a reproducible test plot. |

## Limitations and possible extensions

- The Huffman codewords are supplied directly; the program does not construct a Huffman tree dynamically.
- The Hamming decoder corrects single-bit errors but can miscorrect multiple-bit errors.
- The same generated message is transmitted for each tested crossover probability. Averaging results over multiple independently generated messages would make the measured error rates more statistically stable.
- The plot measures bit errors in the recovered Huffman stream, not errors in decoded source symbols.
- The Shannon threshold is theoretical and should not be interpreted as a guaranteed performance boundary for this particular finite-length code.
