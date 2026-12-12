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

This experiment investigates how well a Hamming code can protect transmitted information from errors in a Binary Symmetric Channel (BSC). It examines how the number of errors remaining after decoding changes as the channel becomes increasingly noisy.

In a BSC, each transmitted bit has a probability $p$ of being flipped. This probability is called the *crossover probability*. A higher value of $p$ means a noisier channel and, generally, a greater chance of transmission errors.

The Hamming code has a fixed code rate:

$$
R = \frac{k}{n}
$$

where $k$ is the number of information bits and $n$ is the total number of bits in a codeword. Since the code configuration does not change during the experiment, its rate remains constant while the channel conditions vary.

The program also calculates a theoretical reference point: the crossover probability $p^*$ at which the channel capacity becomes equal to the code rate:

$$
C(p^*) = R
$$

This value is found numerically and provides a theoretical benchmark for examining the simulation results.

By comparing the measured error rate across different channel conditions with this theoretical reference, the experiment illustrates the relationship between channel capacity and the practical error-correction performance of a specific Hamming code.

## Interpreting the Plot

The plot shows how the residual information-bit error rate changes with the channel conditions.

**Horizontal axis — Transformed crossover probability**

Instead of plotting the original crossover probability $p$, the program uses the following transformation:

$$
x = \frac{1-p}{p}
$$

This transformation is used for the horizontal axis, which is displayed on a logarithmic scale.

**Vertical axis — Residual information-bit error rate**

The vertical axis shows the proportion of information bits that remain incorrect after Hamming decoding:

$$
P_{\mathrm{error}} =
\frac{\text{Number of incorrect recovered information bits}}
{\text{Total number of original information bits}}
$$

The vertical axis uses a symmetric logarithmic scale so that both zero and nonzero error rates can be displayed.

**Vertical dashed line — Theoretical threshold**

The dashed line marks the transformed value of the Shannon-capacity threshold:

$$
x_{\mathrm{threshold}} = \frac{1-p_{\mathrm{threshold}}}{p_{\mathrm{threshold}}}
$$

It indicates the point at which the theoretical channel capacity equals the rate of the selected Hamming code.

**How to read the results**

Because the horizontal axis uses $(1-p)/p$, its direction is opposite to that of the original crossover probability:

- **Left of the dashed line:** The crossover probability is higher, meaning the channel is noisier. More transmission errors are expected, and the decoder generally leaves a higher residual error rate.
- **Right of the dashed line:** The crossover probability is lower, meaning the channel is more reliable. The decoder generally leaves fewer residual errors.
- **At the dashed line:** The channel capacity equals the code rate. This is a theoretical reference point, not a guaranteed performance boundary for the implemented Hamming code.

The curve therefore illustrates how the selected code performs under different levels of channel noise and how its practical error-correction performance relates to the theoretical capacity of the channel.

Importantly, the Shannon-capacity threshold does not mean that this particular Hamming code suddenly stops correcting errors at that point. Shannon's theorem describes the theoretical limits achievable by suitable coding schemes, whereas this experiment measures the performance of one specific finite-length code.

## Error-Rate Calculation

To measure the performance of the Hamming decoder, the program compares the recovered information bits with the original padded Huffman bitstream.

The residual bit error rate is calculated as:

$$
P_{\mathrm{error}} =
\frac{\text{Number of incorrect recovered information bits}}
{\text{Total number of original information bits}}
$$

This metric measures the proportion of information bits that remain incorrect after Hamming decoding.

**Note:** The current implementation does not Huffman-decode the recovered bitstream. Therefore, it measures the residual bit error rate, not the error rate of the recovered source symbols.

## Shannon-Capacity Threshold

The channel capacity of a Binary Symmetric Channel is given by:

$$
C(p) = 1 - H_2(p)
$$

where $H_2(p)$ is the binary entropy function:

$$
H_2(p) =
-p\log_2(p)
-(1-p)\log_2(1-p)
$$

Substituting the entropy expression gives:

$$
C(p) =
1 + p\log_2(p)
+ (1-p)\log_2(1-p)
$$

The program numerically finds the crossover probability $p^*$ for which the channel capacity equals the Hamming code rate:

$$
C(p^*) = R
$$

The calculation searches within the interval:

$$
0 < p^* < 0.5
$$

This value represents the theoretical Shannon-capacity threshold for the selected code rate.

To display this threshold on the plot, the program transforms it using the same expression as the horizontal axis:

$$
x_{\mathrm{threshold}} = \frac{1-p_{\mathrm{threshold}}}{p_{\mathrm{threshold}}}
$$

The resulting value determines the position of the vertical dashed reference line.

It is important to distinguish this theoretical threshold from the actual performance of the implemented code. Shannon's channel-coding theorem concerns the limits achievable by suitable coding schemes, particularly as code block lengths become sufficiently large. The simulation, on the other hand, evaluates a specific Hamming code with a fixed configuration. Consequently, the threshold serves as a theoretical reference rather than a guarantee of the code's error-correction performance.

For completeness, the BSC capacity is also equal to 1 at both $p=0$ and $p=1$. At $p=0$, no bits are flipped. At $p=1$, every bit is flipped deterministically, so the received bits can theoretically be recovered by reversing every bit.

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
