# A lower bound for percolation on the randomly oriented square lattice

Yitzchak Shmalo

Orient the square lattice independently, to the right or up with probability p and in the opposite direction otherwise.
The probability of an infinite oriented path starting at the origin exceeds **1/3** whenever
max(p, 1 − p) ≥ 5169/8192 = 0.6309814453125. At p = 0.631 neither the right-and-up nor the left-and-down subgraph percolates on its own.

This partially answers [Grimmett’s Question 5.1](https://arxiv.org/abs/2205.07318).
The proof compares directed runs between consecutive levels. It uses four finite block calculations and a quantitative survival estimate for a discrete-time growth model. The interval between 1/2 and 5169/8192 remains outside the bound. The argument does not establish monotonicity of the percolation probability.

- [Paper](main.pdf) and [LaTeX source](main.tex)
- [Exact checks](code/verify.py) for the certificates, comparison and starting calculation
- [Integer recursion](code/block.cs) and [four outputs](certificates/)
- [Small exact enumeration](code/brute.py) and [independent simulation](check/simulate.cs)

## Check the numerical implications

Run the following command from this directory with Python 3.10 or later. It uses the standard library.

    python -I -B code/verify.py

The script checks the inequalities from the integer lines of the four certificates. It also compares the one-level laws at width three by exhaustive arc enumeration and by independent runs. It tests 13,122 ordered parameter comparisons against all 20 increasing events. These finite checks supplement the proofs. To recompute the large integer bounds, run the C# program below.

## Reproduce the four certificates

From a Windows command prompt with the .NET Framework C# compiler on the path, run

    csc /optimize /unsafe /platform:x64 /out:code\block.exe code\block.cs
    code\block.exe lattice 20676 11993 26 180 12 9 3 0 99
    code\block.exe lattice 20840 11862 26 120 12 10 2 0 99
    code\block.exe lattice 20938 11730 26 120 12 10 2 0 99
    code\block.exe lattice 21037 10922 26 120 12 10 2 0 99

Each row needs about 800 MB of memory and took roughly 15–21 minutes on one core. Compare the first two output lines with the corresponding file in `certificates/`. The filenames identify the original sample biases in row order. The second line gives rigorous lower bounds in units of 2^−30. The last line gives rounded decimals and elapsed time.

## Small checks

Keep `block.exe` next to `code/brute.py`. The following commands check every input on four small blocks by exact rational enumeration. The results are in [enumeration.txt](check/enumeration.txt).

    python -I -B code/brute.py lattice 20938 11730 4 4 2 1 1 0 99
    python -I -B code/brute.py lattice 20676 11993 4 4 2 1 1 0 99
    python -I -B code/brute.py lattice 21037 10922 4 6 2 2 1 1 99
    python -I -B code/brute.py lattice 9000 30000 4 6 2 1 2 0 99

The optional simulation uses a fixed seed and three specific inputs per row. Its estimates have no role in the proof.

    csc /optimize /platform:x64 /out:check\simulate.exe check\simulate.cs
    check\simulate.exe 20676 11993 180 9 3 30000
    check\simulate.exe 20840 11862 120 10 2 30000
    check\simulate.exe 20938 11730 120 10 2 30000
    check\simulate.exe 21037 10922 120 10 2 30000

Build the paper with `tectonic main.tex`. This is an AI-assisted preprint. The paper gives details of the contributions. No human or proof-assistant verification is claimed.
