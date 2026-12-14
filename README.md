# Weighted signed factorizations for a prescribed Erdős–Straus denominator

**Research note · 14 December 2026 · The full conjecture remains open.**

[Read the 13-page paper](note.pdf) · [LaTeX source](note.tex) · [Python solver](weighted.py) · [Results](primes.csv)

For a prime $p\equiv1\pmod{24}$, can we find positive integers $x,y,z$ with

$$
\frac4p=\frac1x+\frac1y+\frac1z\ ?
$$

A positive answer for every prime in this class would settle the full conjecture. Page 2 gives the reduction. The work here treats a prescribed first denominator, proves sufficient conditions and constructs infinite prime families. It leaves the universal choice of a shift unresolved.

## A concrete example

Take $p=80929$ and choose the shift $c=11$. Then $x=(p+c)/4=20235=3\cdot19\cdot5\cdot71$. The product of 19 and the inverse of $5\cdot71$ modulo 11 equals $-1$ because $19+355=374$. Thus

$$
\frac4{80929}=\frac1{20235}+\frac1{156840402}+\frac1{2930439090}.
$$

Those three selected primes are all essential within that selection. Other factors of the same input may give a shorter solution. The paper studies this precise notion of minimality.

## What the note proves

For a positive shift $c\equiv3\pmod4$ coprime to $p$, put $x=(p+c)/4$ and $N=px$. A classical criterion asks whether some divisor of $N^2$ is $-N$ modulo $c$. Equivalently, sign the prime copies of $N$ with exponents $-1,0,1$ and try to obtain $-1$ modulo $c$. This equivalence is prior work.

The main arguments treat $c=\ell^{2e+1}$ for a prime $\ell\equiv3\pmod4$, with $m=\varphi(c)/2$.

| Result | Statement and scope |
| --- | --- |
| Theorem 1, pp. 3–4 | If the shift fails in the presence of nonsquares, a quotient of the square subgroup of order $k>1$ must satisfy $r+2b_k\le k-1$. Here $r$ counts nonsquare factors and $b_k$ counts square factors visible in that quotient. Equality forces two aligned pairs of residues. |
| Theorem 2, p. 4 | For an inclusion-minimal successful sublist, $r+2b\le m$, using counts on that sublist. Equality is characterized. The proof applies to any finite abelian group of odd order for the second coordinate. |
| Theorem 3, p. 5 | Any finite list of these shifts admits simultaneously arbitrarily many disjoint extremal selections for a relative Dirichlet density-one set of primes in each fixed compatible progression. One can also force every witness to use a prime larger than a given cutoff by choosing the progression. |
| Local examples, p. 6 | A single argument classifies both residual-denominator branches together at shifts 11 and 23. Earlier filters at these shifts are credited in the paper. |
| Theorem 4, pp. 11–13 | An exact binomial formula for squarefree extremal selections yields a leading term for the number of minimal unordered completions at a fixed shift. The exceptional primes have a convergent reciprocal sum. |

For fixed $m>1$ that leading term is

$$
M_c(p)\sim\frac{\varphi(m)}{2m!}\left(\frac{\log\log p}{m}\right)^m.
$$

Here $M_c$ counts only completions minimal under deletion of prime copies from the reduced ratio $y/z$. This is a different statistic from the total number of Egyptian fraction decompositions. The result gives no uniform estimate for growing $c$.

## Reproduce the calculations

Use Python 3.10 or later. All scripts use the standard library. Run them in the repository root. Each sweep replaces its own CSV files.

```bash
python weighted.py 457 23
python weighted.py 97 23
python -m unittest -v
python experiment.py
python support.py
python profiles.py
```

The solver returns three sufficient-test flags followed by an exact answer for the specified shift. A false flag is inconclusive. For example, the first two flags at $(457,23)$ are false, but the equality test succeeds. At $(97,23)$ no completion exists with $x=30$. This is a local obstruction only. The command-line solver accepts the prime-power shifts above, while `witness` also accepts other coprime shifts given a complete prime factorization.

| File | Check |
| --- | --- |
| [primes.csv](primes.csv) | 9,732 primes up to $10^6$ at ten shifts. Exact integer arithmetic verifies each returned triple. |
| [groups.csv](groups.csv) | 150,656 signed multisets in cyclic groups, including nontrivial stabilizers. |
| [support.csv](support.csv) | 64,542 candidate lists checked for minimality and equality. |
| [profiles.csv](profiles.csv) | 7,086 prime–shift pairs checked by independently enumerating reduced ratios and comparing with formula (8). Each row repeats the total for its shift. |

The weighted test with rigidity certifies 29,455 of 97,320 pairs. The deliberately weaker unweighted comparison certifies 21,362. The exact solver finds 52,327 successful pairs. The ten shifts together miss three primes in the sample.

| Prime | First successful positive shift | First denominator |
| ---: | ---: | ---: |
| 496609 | 51 | 124165 |
| 532249 | 55 | 133076 |
| 940801 | 15 | 235204 |

`support.py` prints all three decompositions. No finite experiment establishes the infinite statements. In particular, the small samples test the exact combinatorial formula, not the asymptotic growth rate.

To rebuild the paper, run `pdflatex -no-shell-escape note.tex` with Latin Modern, AMS math and symbols, geometry, booktabs, xcolor and fancyhdr installed.

## Literature and status

The paper distinguishes classical reductions and related prior work from the arguments derived in this project. The closest material reviewed includes [Elsholtz–Tao](https://arxiv.org/abs/1107.1010), [Dahan on fixed shifts and search depth](https://arxiv.org/abs/2608.24035), the CENTL [signed-box](https://github.com/chasebryan/centl/blob/main/research/erdos-straus/ES-TWO-TARGET-SIGNED-BOX-EQUIVALENCE.md) and [Kneser defect](https://github.com/chasebryan/centl/blob/main/research/erdos-straus/BINARY-R-KNESER-DEFECT.md) notes, and [Jiang on Type I and Type II counts](https://arxiv.org/abs/2609.09204). Pages 8 and 13 give further references and comparisons. Preprints and repository notes are treated as leads and prior formulations. No claim of first discovery is made.

This AI-assisted research note has not been independently refereed. The key remaining question is how to prove that every prime in the target class admits at least one successful shift.
