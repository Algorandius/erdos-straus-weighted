# Weighted signed factorizations for a prescribed Erdős–Straus denominator

**Research notes · Updated 19 December 2026 · The full conjecture remains open.**

## Note IV · Pairwise coprime first denominators

[12-page proof](packing.pdf) · [LaTeX source](packing.tex) · [Python search](packing.py) · [Tests](test_packing.py) · [Counts](packing.csv) · [Certificates](packing_examples.csv)

For a prime $p\equiv1\pmod{24}$ write $x_c=(p+c)/4$ for $0<c<p$, $c\equiv3\pmod4$. A shift succeeds when $4/p=1/x_c+1/y+1/z$ has a completion in positive integers.

### When keeping a prime factor fails

Take $p=5431561$. Shift 3 fails and $x_3=139\cdot9769$. All 138 larger shifts retaining 9769 fail. Three other shifts give the following first denominators.

| Shift | First denominator |
| --- | --- |
| 236155 | 1416929 |
| 17467 | 1362257 |
| 8395 | 1359989 |

They are pairwise coprime. Each is also coprime to all six old candidates $x_3,x_7,x_{11},x_{15},x_{19},x_{23}$. For example,

$$
\frac4{5431561}=\frac1{1416929}+\frac1{32589366}+\frac1{46176817777014}.
$$

Pages 2–4 give the certificates and prove an infinite extension with $x_3=139Q$, allowing $Q$ to be composite. For all sufficiently large inputs in that family, no larger shift retaining the whole of $Q$ can work. The three constructions avoid every prime factor of $Q$.

### A growing collection of solutions

Put $F=(\log X)^{2/3}/\log\log X$. For some absolute constants $\eta,\gamma>0$, take $H=\lfloor\eta F\rfloor$. **Theorem 1** supplies $H$ successful first denominators which are pairwise coprime and each coprime to all the first $H$ candidate denominators, apart from $O(X\exp(-\gamma F))$ target primes up to $X$. All prime factors of the new first denominators exceed $(\log X)/1000$. Page 1 gives the more general version for a list chosen before seeing the input.

The proof combines [Dahan's Type II formula](https://arxiv.org/pdf/2608.24035#page=13) with a sieve that keeps track of primes already used. Page 10 shows why summing over their exact sets works. The exceptional set can still contain individual primes. This is an AI-assisted research draft without independent peer review or a priority claim.

### Replication

Run `python packing.py 5431561` to verify the three solutions. Run `python packing.py --sweep` to regenerate the tables for all 82,887 target primes up to ten million. Run `python -m unittest -v` to execute all tests. The finite search takes prime moduli through 5,000 and greedily accepts compatible certificates. A zero count is inconclusive. Rebuild with `pdflatex -no-shell-escape packing.tex`.

## Note III · Transferring a divisor between shifts

[17-page proof](inheritance.pdf) · [LaTeX source](inheritance.tex) · [Independent checks](test_inheritance.py) · [Audit table](audit.csv)

Fix a prime $p\equiv1\pmod{24}$. Write $x_c=(p+c)/4$ for a positive shift $c\equiv3\pmod4$ below $p$. A failure at $c$ means there is no completion of $4/p=1/x_c+1/y+1/z$ in positive integers. If $A$ divides $x_c$, then every larger shift $d<p$ sharing $A$ is of the form $d=c+4hA$, and $x_d=A(x_c/A+h)$.

### An exact result for a large prime factor

Suppose **shift 3 fails**, $x_3=qu$ with $q$ prime, and $1\le h<u$. Theorem 3 proves that success at $d=3+4hq$ always requires

$$
176q\le 9(u+4)^2+671.
$$

Equality occurs. In the range $q>3u^2/64+2u$, the table gives all successful possibilities. Each row is sufficient under these assumptions.

| $h$ | Required equality | $u$ | $q$ | Example prime $p$ | Successful $d$ |
| --- | --- | --- | --- | --- | --- |
| 1 | $176q=9(u+1)^2+44$ | 1033 | 54673 | 225908833 | 218695 |
| 4 | $176q=9(u+4)^2+671$ | 3241 | 538471 | 6980738041 | 8615539 |

For example, $p=5569$ has $x_3=199\cdot7$. All six larger shifts sharing 199 fail. Shift 7 drops 199 and gives denominators $(1394,1109029,506446965082)$. This shows why a strategy that insists on keeping one specific factor can get stuck.

### A threshold for growing shifts

For any fixed source $c$, take its actual failures up to $X$. Fix $B>0$ and assign at most one $h=h_X(A)$ per divisor value before seeing $p$, with $4h>c$ and $d\le(\log X)^B$. Theorem 4 gives simultaneous conclusions for all assigned $A\mid x_c$ with $d<p$, outside a vanishing fraction of the source failures. For every fixed $\varepsilon>0$ the two ranges are

- $d\le(\log X)^{\log 3-\varepsilon}$. A solution at $d$ uses all copies of $A$ and distinct new primes. No proper sublist can succeed under any choice of signs.
- $d\ge(\log X)^{\log 3+\varepsilon}$. No solution exists at this prescribed $d$, even using the distinguished prime $p$.

The sharper statement on page 6 compares $d$ with $3^{\Omega(x_d/A)}$ up to powers of $\log\log X$. Here $\Omega$ counts prime factors with multiplicity. Pages 15–16 give simultaneous transfers for many actual divisors. The exceptional set can depend on the assignment. The results leave open how to choose a successful shift for every individual input.

### Replication and status

Run `python -m unittest -v` and `python test_inheritance.py`. The tests check every admissible $h$ for the two examples above. The table compares full factor allocations with the divisor criterion for 31,872 cases over five source shifts, and checks minimality against explicit deletion and sign enumeration in 6,669 cases. Run `python transfer_scan.py` for the separate [finite transfer scan](inherit.csv) through $10^7$. Rebuild the PDF with `pdflatex -no-shell-escape inheritance.tex`.

The analytic proof relies on [Fuchs et al., Theorem 1.1](https://arxiv.org/pdf/2504.20289v1) for its lower bound on genuine failures. The fixed-shift order is already [Theorem 1.1 of Hexagon 2612.00589v2](https://hexagonmath.org/pdf/2612.00589v2). See page 17 for comparisons including Dahan, Math Discoveries, linsen69 and CENTL. This is an AI-assisted draft without independent peer review. There is no claim of priority.

## Checkpoint · Transferring a failure at 67

[Proof and exact scope](SHIFT_67.md) · [13-row enumeration](classification67.csv) · [Reproduce the classification](classify67.py)

For primes on the progression $p=2041+26040m$, the note classifies two restricted fixed-shift tests. Three useful sufficient divisors of $(p+67)/4$ are 53, 313 and $28453=37\cdot769$. Each has an example missing shifts 31, 59 and 67. The note compares [linsen69's affine classification](https://github.com/linsen69/erdos-straus-cross-shift/blob/988ce4e1df43a880c86da108c748172ec165fb52/MASTER_PROOF.md#L292-L296). The same archive's [Theorem 2](https://github.com/linsen69/erdos-straus-cross-shift/blob/988ce4e1df43a880c86da108c748172ec165fb52/MASTER_PROOF.md#L42-L54) anticipates the prime-shift case of Note II, Proposition 2.

Run `python transfer.py 1350889` for a worked example from shift 3, or `python transfer_scan.py` to regenerate the exploratory tables. These finite checks are separate from the classification. The next two notes supply background.

[Note II · Composite shifts and finite search barriers](sequel.pdf) · [Note I · Weighted signed factorizations](note.pdf)

For a prime $p\equiv1\pmod{24}$, can we find positive integers $x,y,z$ with

$$
\frac4p=\frac1x+\frac1y+\frac1z\ ?
$$

A positive answer for every prime in this class would settle the full conjecture. Page 2 of Note I gives the reduction. The work here treats a prescribed first denominator, proves sufficient conditions and constructs infinite prime families. It leaves the universal choice of a shift unresolved.

## Note II · Composite shifts and finite search barriers

[Read the 15-page follow-up](sequel.pdf) · [LaTeX source](sequel.tex) · [First successful shifts](first_shift.csv) · [Test suite](test_sequel.py)

**A search can miss a prime even when a single shift has many solutions.** Fix $c=3,7,11,\ldots$ below $p$ and take $x_c=(p+c)/4$. Look for coprime positive integers $A,B$ satisfying

$$
AB\mid px_c,\qquad c\mid A+B.
$$

Then take $y=(px_c/B)((A+B)/c)$ and $z=(px_c/A)((A+B)/c)$. Conversely, some such shift and pair exist for every soluble input in our class. The prime factors of $AB$ are those used in the reduced ratio $y/z$. A restricted search allows only factors at most $Y$ together with $p$, and only shifts at most $C$. It places no direct size bound on $y$ or $z$.

### A calculation by hand

Take $k=3t+2$ for an integer $t\ge0$. Whenever $p=7752t+5113$ is prime, it is $1\bmod24$. Take $c=55$, $A=17$ and $B=38$. Since $17+38=55$ and $17\cdot38=646$, the standard construction gives

$$
\frac4p=\frac1{646k}+\frac1{17kp}+\frac1{38kp}.
$$

Multiply through by $646kp$ to get $2584k=p+55$. Dirichlet's theorem supplies infinitely many primes in this progression.

### Main results and limits

| Pages in Note II | Result |
| --- | --- |
| 2–3 | At $c=15$ the shift fails exactly when every prime factor of $x_c$ is in one of the classes $1,2,4,8\bmod15$. A factor and its complement give two ways to construct a solution. |
| 4–6 | If at least two distinct primes divide $c$, every minimal successful selection uses at most $\varphi(c)/4+1$ copies. Equality is attainable exactly when the unit group modulo $c$ divided by the subgroup generated by $-1$ is cyclic. |
| 7 | A conditional upper bound for simultaneous failure in finite searches requires control of shared congruences. Two small examples give opposite inequalities when the conditioning changes. |
| 8–10 | For every sufficiently large fixed prime $q$ and any fixed $C,Y\ge q$, infinitely many soluble target primes with least quadratic nonresidue $q$ escape the restricted search. |
| 11–12 | For every $0<\eta<1$ there exists $\delta>0$ such that for large $X$, at least $X^{1-\eta}$ such primes in $(X/2,X]$ escape with $C=Y=\lfloor\delta\log X\rfloor$. One may simultaneously prescribe many larger prime factors in chosen residue classes. The proof uses [Thorner–Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878). |
| 13 | For every fixed shift, the maximum growth order of the number of minimal unordered completions is $(\log p/\log\log p)^{m(c)}$, attained up to constant factors even among primes missed by the restricted search. The usual order is $(\log\log p)^{m(c)}$ with the coefficient in formula (10). |
| 14–15 | Two primality certificates, an exact scan through $10^7$, structural tests, related literature and the unresolved step. |

Here $m(c)$ is the longest possible list of units modulo $c$ that can multiply to $-1$ using signs on the exponents, with no proper sublist able to do so under any choice of signs. Minimality concerns deletion from a specific selection. The input may have other solutions. For example, at $c=15$ we get $m=3$ and a usual leading term $(\log\log p)^3/64$ outside a set of primes with convergent reciprocal sum. These claims count only minimal completions at the chosen shift.

The two cutoffs are essential. Theorems 6–8 do not rule out a proof using freely chosen prime factors at small shifts. [Dahan, Theorem 9.7(a)](https://arxiv.org/pdf/2611.08717) already uses arithmetic progressions for a logarithmic lower bound on Type II witness sizes. [Murakami](https://hexagonmath.org/pdf/2612.00878v1) studies larger Type II witness moduli under GRH. Note II compares the parameters on pages 12 and 15. No claim of publication priority is made.

### Reproduce Note II

Use Python 3.10 or later. No third-party packages are required. Run these commands in the repository root.

```bash
python cutoff.py
python -m unittest -v
python composite.py
python lengths.py
```

- [cutoff.py](cutoff.py) verifies the [342-digit](cutoff.json) and [357-digit](planted.json) primes by modular arithmetic. Both have least quadratic nonresidue 19 and miss all 100 shifts through 400 with the allowed factors through 400 plus $p$. Allowing 401 succeeds at shift 3. The second example has at least 24 distinct minimal unordered completions at shift 15. This verifies two inputs only. The threshold for $q$ in Theorem 6 is unspecified. Use `python cutoff.py --build` to reconstruct both certificates.
- [composite.py](composite.py) regenerates [threshold.csv](threshold.csv), [coupling.csv](coupling.csv) and [first_shift.csv](first_shift.csv). The scan found solutions for 82,887 target primes up to $10^7$. For 1,082 the first successful shift was composite. The last survivor, $p=8803369$, first succeeded at 107.
- [lengths.py](lengths.py) regenerates [lengths.csv](lengths.csv). An empty field marks a count outside the relevant case or the exhaustive range. It does not assert zero.
- Rebuild the PDF with `pdflatex -no-shell-escape sequel.tex` using the same packages as Note I.

---

## Note I · Weighted signed factorizations

[Read the 13-page paper](note.pdf) · [LaTeX source](note.tex) · [Python solver](weighted.py) · [Results](primes.csv)

### A concrete example

Take $p=80929$ and choose the shift $c=11$. Then $x=(p+c)/4=20235=3\cdot19\cdot5\cdot71$. The product of 19 and the inverse of $5\cdot71$ modulo 11 equals $-1$ because $19+355=374$. Thus

$$
\frac4{80929}=\frac1{20235}+\frac1{156840402}+\frac1{2930439090}.
$$

Those three selected primes are all essential within that selection. Other factors of the same input may give a shorter solution. The paper studies this precise notion of minimality.

### What Note I proves

For a positive shift $c\equiv3\pmod4$ coprime to $p$, put $x=(p+c)/4$ and $N=px$. A classical criterion asks whether some divisor of $N^2$ is $-N$ modulo $c$. Equivalently, sign the prime copies of $N$ with exponents $-1,0,1$ and try to obtain $-1$ modulo $c$. This equivalence is prior work.

The main arguments treat $c=\ell^{2e+1}$ for a prime $\ell\equiv3\pmod4$, with $m=\varphi(c)/2$.

| Result | Statement and scope |
| --- | --- |
| Theorem 1, pp. 3–4 | If the shift fails in the presence of nonsquares, a quotient of the square subgroup of order $k>1$ must satisfy $r+2b_k\le k-1$. Here $r$ counts nonsquare factors and $b_k$ counts square factors visible in that quotient. Equality forces two aligned pairs of residues. |
| Theorem 2, p. 4 | For an inclusion-minimal successful sublist, $r+2b\le m$, using counts on that sublist. Equality is characterized. The proof applies to any finite abelian group of odd order for the second coordinate. |
| Theorem 3, p. 5 | Any finite list of these shifts admits simultaneously arbitrarily many disjoint extremal selections for a relative Dirichlet density-one set of primes in each fixed compatible progression. The cutoff assertion uses a separately chosen progression congruent to 1 modulo a larger modulus. |
| Local examples, p. 6 | A single argument classifies both residual-denominator branches together at shifts 11 and 23. Earlier filters at these shifts are credited in the paper. |
| Theorem 4, pp. 11–13 | An exact binomial formula for squarefree extremal selections yields a leading term for the number of minimal unordered completions at a fixed shift. The exceptional primes have a convergent reciprocal sum. |

For fixed $m>1$ that leading term is

$$
M_c(p)\sim\frac{\varphi(m)}{2m!}\left(\frac{\log\log p}{m}\right)^m.
$$

Here $M_c$ counts only completions minimal under deletion of prime copies from the reduced ratio $y/z$. This is a different statistic from the total number of Egyptian fraction decompositions. The result gives no uniform estimate for growing $c$.

### Reproduce Note I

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

These AI-assisted research notes have not been independently refereed. The key remaining question is how to prove that every prime in the target class admits at least one successful shift.
