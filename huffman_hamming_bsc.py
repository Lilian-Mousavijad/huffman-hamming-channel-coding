"""Huffman source coding and Hamming channel coding over a BSC.

The program:
1. Encodes a randomly generated source message with a prefix-free Huffman code.
2. Splits the resulting bitstream into information blocks.
3. Encodes each block with a binary Hamming code.
4. Transmits the codewords through a Binary Symmetric Channel (BSC).
5. Corrects single-bit errors using syndrome decoding.
6. Measures the information-bit error rate and compares the result with
   the Shannon-capacity threshold for the selected Hamming code rate.

Run:
    python huffman_hamming_bsc.py
"""

import math
import random

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq


# ---------------------------------------------------------------------------
# Source-coding configuration
# Each entry is [symbol_probability, Huffman_codeword].
# The code is prefix-free and corresponds to the supplied source probabilities.
# ---------------------------------------------------------------------------

SOURCE = {
    "a": [0.4, "1"],
    "b": [0.3, "00"],
    "c": [0.2, "010"],
    "d": [0.1, "011"],
}
SYMBOLS = list(SOURCE)
SYMBOL_PROBABILITIES = [SOURCE[symbol][0] for symbol in SYMBOLS]


# ---------------------------------------------------------------------------
# Shannon capacity and Hamming-code rate
# ---------------------------------------------------------------------------

def channel_capacity(p):
    """Return the capacity (bits per channel use) of a BSC with crossover p.

    A BSC flips either input bit with probability p and leaves it unchanged
    with probability 1-p. Its capacity is 1 - H_2(p).
    """
    if not 0 <= p <= 1:
        raise ValueError("The crossover probability p must be between 0 and 1.")

    if p == 0 or p == 1:
        return 1.0

    return 1 + p * math.log2(p) + (1 - p) * math.log2(1 - p)


def code_rate(r):
    """Return k/n for a binary Hamming code with r parity bits."""
    _validate_r(r)
    n = 2**r - 1
    k = n - r
    return k / n


def solve_for_p(r):
    """Find p* in (0, 0.5) such that BSC capacity C(p*) equals code rate R.

    This is the theoretical Shannon-capacity reference used in the plot.
    """
    rate = code_rate(r)

    def equation(p):
        return channel_capacity(p) - rate

    p_star = brentq(equation, 1e-12, 0.5 - 1e-12)
    return p_star, rate


def _validate_r(r):
    if not isinstance(r, int) or isinstance(r, bool) or r < 2:
        raise ValueError("r must be an integer greater than or equal to 2.")


# ---------------------------------------------------------------------------
# Matrix utilities over GF(2)
# ---------------------------------------------------------------------------

def swapCols(matrix, c1, c2):
    """Swap two columns of a matrix in place and return the matrix."""
    if not matrix:
        return matrix
    for row in matrix:
        row[c1], row[c2] = row[c2], row[c1]
    return matrix


def Tran(matrix):
    """Return the transpose of a non-empty rectangular matrix."""
    if not matrix or not matrix[0]:
        return []
    return [list(column) for column in zip(*matrix)]


def standarMatrix(G):
    """Put a full-row-rank binary matrix into reduced row-echelon form.

    Only row swaps and row additions are used. All arithmetic is modulo 2.
    Row operations preserve the row space (and therefore the linear code).
    This helper is retained from the original project; the Hamming generator
    matrix below is constructed directly in systematic form.
    """
    if not G or not G[0]:
        raise ValueError("The matrix must not be empty.")

    result = [row[:] for row in G]
    rows, cols = len(result), len(result[0])

    if any(len(row) != cols for row in result):
        raise ValueError("The matrix must be rectangular.")

    pivot_col = 0
    for pivot_row in range(rows):
        while pivot_col < cols:
            selected = next(
                (r for r in range(pivot_row, rows)
                 if result[r][pivot_col] % 2 == 1),
                None,
            )
            if selected is not None:
                break
            pivot_col += 1

        if pivot_col == cols:
            raise ValueError("The matrix does not have full row rank.")

        result[pivot_row], result[selected] = result[selected], result[pivot_row]

        for row_index in range(rows):
            if row_index != pivot_row and result[row_index][pivot_col] % 2 == 1:
                result[row_index] = [
                    (a + b) % 2
                    for a, b in zip(result[row_index], result[pivot_row])
                ]

        pivot_col += 1

    return result


def make_H(r):
    """Construct a binary Hamming parity-check matrix.

    Original_H has columns equal to the binary representations of 1,...,2^r-1.
    H is a column-permuted version with the r power-of-two columns at the end,
    so it has the systematic form H = [A | I_r].
    """
    _validate_r(r)
    n = 2**r - 1

    original_H = [
        [((number >> bit_position) & 1) for number in range(1, n + 1)]
        for bit_position in range(r)
    ]
    H = [row[:] for row in original_H]

    # Move columns 1, 2, 4, ..., 2^(r-1) (zero-based positions) to the end.
    for bit_position in range(r - 1, -1, -1):
        swapCols(H, (2**bit_position) - 1, n - r + bit_position)

    return H, original_H


def make_G(H, row):
    """Construct the systematic generator matrix G = [I_k | A^T].

    The input parity-check matrix must have the form H = [A | I_r].
    """
    _validate_r(row)
    n = 2**row - 1
    k = n - row

    if len(H) != row or any(len(matrix_row) != n for matrix_row in H):
        raise ValueError("H has dimensions inconsistent with r.")

    identity_part = [H[i][k:] for i in range(row)]
    expected_identity = [
        [1 if i == j else 0 for j in range(row)]
        for i in range(row)
    ]
    if identity_part != expected_identity:
        raise ValueError("The last r columns of H must form the identity matrix.")

    A = [matrix_row[:k] for matrix_row in H]
    A_transpose = Tran(A)
    identity_k = [
        [1 if i == j else 0 for j in range(k)]
        for i in range(k)
    ]

    return [identity_k[i] + A_transpose[i] for i in range(k)], list(range(k))


def printMatrix(M):
    """Print a binary matrix in a compact form."""
    for row in M:
        print(" ".join(map(str, row)))


def VxM(V, M):
    """Multiply two matrices over GF(2)."""
    if not V or not M or not M[0]:
        raise ValueError("Matrices must not be empty.")
    if len(V[0]) != len(M):
        raise ValueError("The number of columns in V must equal rows in M.")
    if any(len(row) != len(V[0]) for row in V):
        raise ValueError("V must be rectangular.")
    if any(len(row) != len(M[0]) for row in M):
        raise ValueError("M must be rectangular.")

    return [
        [
            sum(V[i][t] * M[t][j] for t in range(len(M))) % 2
            for j in range(len(M[0]))
        ]
        for i in range(len(V))
    ]


# ---------------------------------------------------------------------------
# Huffman source encoding and block preparation
# ---------------------------------------------------------------------------

def MakeText(source, symbols, probabilities, textSize, r, rng=None):
    """Generate and Huffman-encode a random message, then pad it into k-bit blocks.

    Returns:
        text: generated source symbols
        HcodeMatrix: list of k-bit information blocks
        HcodedInput: complete padded Huffman bitstream as a list of integers
    """
    _validate_r(r)
    if textSize < 0:
        raise ValueError("textSize must be non-negative.")
    if len(symbols) != len(probabilities) or not symbols:
        raise ValueError("symbols and probabilities must have the same non-zero length.")
    if any(symbol not in source for symbol in symbols):
        raise ValueError("Every symbol must have a codeword in source.")
    if any(probability < 0 for probability in probabilities):
        raise ValueError("Probabilities cannot be negative.")
    if not math.isclose(sum(probabilities), 1.0, rel_tol=1e-9, abs_tol=1e-9):
        raise ValueError("Symbol probabilities must sum to 1.")

    rng = rng or random
    text = rng.choices(symbols, weights=probabilities, k=textSize)
    encoded_bits = "".join(source[symbol][1] for symbol in text)

    k = 2**r - r - 1
    padding_length = (-len(encoded_bits)) % k
    encoded_bits += "0" * padding_length

    coded_input = [int(bit) for bit in encoded_bits]
    blocks = [
        coded_input[index:index + k]
        for index in range(0, len(coded_input), k)
    ]

    return text, blocks, coded_input


# ---------------------------------------------------------------------------
# BSC transmission and syndrome decoding
# ---------------------------------------------------------------------------

def channel(p, codeWords, rng=None):
    """Transmit codewords through a BSC with independent bit-flip probability p.

    Returns the received bitstream and the original transmitted bitstream.
    """
    if not 0 <= p <= 1:
        raise ValueError("The crossover probability p must be between 0 and 1.")
    if not codeWords or not codeWords[0]:
        raise ValueError("codeWords must contain at least one non-empty codeword.")

    rng = rng or random
    transmitted = [bit for word in codeWords for bit in word]
    received = [
        bit ^ (1 if rng.random() < p else 0)
        for bit in transmitted
    ]
    return received, transmitted


def correct_block(H, block):
    """Correct a single-bit error in one Hamming codeword using its syndrome.

    The syndrome is H * block^T over GF(2). Its matching column in H identifies
    the error position. A nonzero syndrome in a Hamming code always matches
    exactly one column. Two or more errors may be miscorrected.
    """
    if not H or len(block) != len(H[0]):
        raise ValueError("The received block length must equal the number of columns in H.")

    syndrome = [
        sum(H[row][col] * block[col] for col in range(len(block))) % 2
        for row in range(len(H))
    ]

    if not any(syndrome):
        return block[:]

    error_position = next(
        (
            col for col in range(len(block))
            if [H[row][col] for row in range(len(H))] == syndrome
        ),
        None,
    )

    if error_position is None:
        # This should not occur for a standard binary Hamming parity-check matrix.
        raise ValueError("The syndrome does not match any column of H.")

    corrected = block[:]
    corrected[error_position] ^= 1
    return corrected


def decode(changedInput, H, input_bits, r, place_of_I=None):
    """Correct received blocks and recover their systematic information bits.

    The optional place_of_I parameter is retained for compatibility with the
    original function signature; it is no longer needed for systematic G.
    """
    _validate_r(r)
    n = 2**r - 1
    k = n - r

    if len(changedInput) % n != 0:
        raise ValueError("The received bitstream length must be a multiple of n.")
    if len(input_bits) % k != 0:
        raise ValueError("The original information bitstream must contain full k-bit blocks.")

    corrected_blocks = [
        correct_block(H, changedInput[index:index + n])
        for index in range(0, len(changedInput), n)
    ]

    recovered_bits = [
        bit
        for block in corrected_blocks
        for bit in block[:k]
    ]

    if len(recovered_bits) != len(input_bits):
        raise ValueError("Recovered and original information streams have different lengths.")

    bit_errors = sum(
        received != original
        for received, original in zip(recovered_bits, input_bits)
    )
    error_rate = bit_errors / len(input_bits) if input_bits else 0.0

    return recovered_bits, error_rate


# ---------------------------------------------------------------------------
# Experiment, plotting, and tests
# ---------------------------------------------------------------------------

def run_experiment(r, text_size, probabilities, seed=None):
    """Run one source-generation/transmission experiment across BSC probabilities."""
    rng = random.Random(seed)
    H, _ = make_H(r)
    G, _ = make_G(H, r)

    text, information_blocks, original_bits = MakeText(
        SOURCE, SYMBOLS, SYMBOL_PROBABILITIES, text_size, r, rng
    )
    code_words = VxM(information_blocks, G)

    results = []
    for p in probabilities:
        received, _ = channel(p, code_words, rng)
        _, bit_error_rate = decode(received, H, original_bits, r)
        results.append((p, (1 - p) / p if p > 0 else math.inf, bit_error_rate))

    return text, original_bits, results


def plot_results(results, r, title="Huffman and Hamming coding over a Binary Symmetric Channel"):
    """Plot simulated information-bit error rate against (1-p)/p."""
    p_star, rate = solve_for_p(r)
    x_star = (1 - p_star) / p_star

    x_values = [item[1] for item in results]
    y_values = [item[2] for item in results]

    plt.figure()
    plt.scatter(x_values, y_values, label="Simulated bit error rate")
    plt.xlabel("(1-p)/p")
    plt.ylabel("Information-bit error rate")
    plt.title(title)
    plt.yscale("symlog", linthresh=1e-5)
    plt.xscale("log")
    plt.axvline(
        x=x_star,
        color="red",
        linestyle="--",
        label=f"Capacity threshold: p*={p_star:.4f}",
    )
    plt.legend()
    plt.grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.show()

    print(f"Hamming code parameters: n={2**r - 1}, k={2**r - r - 1}")
    print(f"Code rate R = {rate:.6f}")
    print(f"Shannon-capacity threshold p* = {p_star:.8f}")
    print(f"Threshold on the plotted x-axis, (1-p*)/p* = {x_star:.4f}")


def test_project(show_plot=True):
    """Run detailed verification tests and, by default, show a test simulation plot.

    The plot uses a fixed random seed so that the test demonstration is
    reproducible. Set show_plot=False when running the tests from main(),
    because main() displays the user's full interactive experiment later.
    """
    print("\n" + "=" * 68)
    print("HUFFMAN + HAMMING PROJECT: VERIFICATION TESTS")
    print("=" * 68)

    r = 3
    n = 2**r - 1
    k = n - r
    print("\nTest configuration")
    print(f"  Parity-check bits (r):       {r}")
    print(f"  Codeword length (n):         {n}")
    print(f"  Information bits (k):        {k}")
    print(f"  Hamming code rate (R):       {code_rate(r):.6f}")

    # 1. Check the Huffman code is prefix-free and its probabilities sum to 1.
    codewords = [SOURCE[symbol][1] for symbol in SYMBOLS]
    for first in codewords:
        for second in codewords:
            if first != second:
                assert not second.startswith(first), "The source code is not prefix-free."
    assert math.isclose(sum(SYMBOL_PROBABILITIES), 1.0, abs_tol=1e-12)
    print("\n[PASS] Huffman source code")
    print(f"       {len(SOURCE)} symbols; probabilities sum to 1.000000.")
    print("       No codeword is a prefix of another.")

    # 2. Check H and G dimensions and systematic form.
    H, original_H = make_H(r)
    G, place_of_I = make_G(H, r)
    assert len(H) == r and all(len(row) == n for row in H)
    assert len(original_H) == r and all(len(row) == n for row in original_H)
    assert len(G) == k and all(len(row) == n for row in G)
    assert all(G[i][j] == (1 if i == j else 0) for i in range(k) for j in range(k))
    print("\n[PASS] Parity-check and generator matrix construction")
    print(f"       H and Original_H dimensions: {r} x {n}")
    print(f"       G dimensions:                {k} x {n}")
    print(f"       G is systematic; information-coordinate map: {place_of_I}")

    # 3. Verify that an encoded message satisfies all parity checks.
    test_message = [[1, 0, 1, 1]]
    encoded = VxM(test_message, G)
    syndrome = VxM(encoded, Tran(H))
    assert syndrome == [[0] * r], "A generated codeword failed the parity checks."
    print("\n[PASS] Codeword validity")
    print(f"       Test information block: {test_message[0]}")
    print(f"       Encoded codeword:       {encoded[0]}")
    print(f"       Syndrome H*c^T:         {syndrome[0]} (all zeros)")

    # 4. Verify correction of every possible single-bit error.
    valid_codeword = encoded[0]
    for error_position in range(n):
        corrupted = valid_codeword[:]
        corrupted[error_position] ^= 1
        corrected = correct_block(H, corrupted)
        assert corrected == valid_codeword, (
            f"Single-bit error at position {error_position + 1} was not corrected."
        )
    print("\n[PASS] Single-bit error correction")
    print(f"       Injected and corrected errors at all {n} codeword positions.")
    print("       Every corrected codeword matches the original encoded block.")

    # 5. Verify error-free BSC transmission and exact information recovery.
    received, transmitted = channel(0.0, [valid_codeword], random.Random(17))
    assert received == transmitted == valid_codeword
    recovered, error_rate = decode(received, H, test_message[0], r)
    assert recovered == test_message[0] and error_rate == 0
    print("\n[PASS] Error-free BSC transmission and decoding")
    print(f"       Received codeword:     {received}")
    print(f"       Recovered information: {recovered}")
    print(f"       Information-bit error rate: {error_rate:.6f}")

    # 6. Verify the BSC capacity edge cases and threshold equation.
    assert channel_capacity(0) == 1.0
    assert channel_capacity(1) == 1.0
    p_star, rate = solve_for_p(r)
    capacity_at_threshold = channel_capacity(p_star)
    assert abs(capacity_at_threshold - rate) < 1e-9
    print("\n[PASS] BSC capacity and Shannon threshold")
    print(f"       C(0) = {channel_capacity(0):.6f}; C(1) = {channel_capacity(1):.6f}")
    print(f"       Threshold p*: {p_star:.8f}")
    print(f"       C(p*):         {capacity_at_threshold:.8f}")
    print(f"       Code rate R:   {rate:.8f}")

    print("\n" + "=" * 68)
    print("ALL VERIFICATION TESTS PASSED")
    print("=" * 68)

    if show_plot:
        print("\nGenerating a reproducible test simulation plot...")
        test_probabilities = np.linspace(0.001, 0.46, 16)
        test_text, test_bits, test_results = run_experiment(
            r=r,
            text_size=1500,
            probabilities=test_probabilities,
            seed=2026,
        )
        print(f"  Test message length: {len(test_text)} source symbols")
        print(f"  Padded Huffman stream: {len(test_bits)} bits")
        print(f"  Channel probabilities tested: {len(test_results)}")
        print("  Opening the test plot now.")
        plot_results(
            test_results,
            r,
            title="Reproducible test run: Hamming decoding over a BSC",
        )



def main():
    """Run the interactive simulation and display the error-rate plot."""
    test_project(show_plot=False)

    try:
        experiment_count = int(input("Enter the number of channel experiments (p values): "))
        r = int(input("Enter the number of parity-check bits r: "))
        text_size = int(input("Enter the number of source symbols: "))
    except ValueError:
        raise SystemExit("Please enter integer values.")

    if experiment_count < 2:
        raise SystemExit("The number of experiments must be at least 2.")
    _validate_r(r)
    if text_size < 1:
        raise SystemExit("The number of source symbols must be positive.")

    probabilities = np.linspace(0.001, 0.46, experiment_count)
    text, original_bits, results = run_experiment(
        r, text_size, probabilities, seed=None
    )

    print(f"\nGenerated source message ({len(text)} symbols):")
    print("".join(text))
    print(f"Length of padded Huffman bitstream: {len(original_bits)} bits")
    print("\nBSC probability and measured information-bit error rate:")
    for p, x_value, error_rate in results:
        print(f"p={p:.4f} | (1-p)/p={x_value:.4f} | bit error rate={error_rate:.6f}")

    plot_results(results, r)


if __name__ == "__main__":
    main()
