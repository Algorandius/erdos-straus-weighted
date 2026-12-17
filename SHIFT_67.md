# When factors at shift 67 guarantee a different shift

**Research checkpoint · 17 December 2026.** This is a computer-assisted classification of two restricted tests. It leaves the Erdős–Straus conjecture and unrestricted transfer open. No independent refereeing or priority claim.

## Result

Let $p=2041+26040m$ be prime, $m\ge0$. Write

$$
n=x_{67}=(p+67)/4=31(17+210m),\qquad x_d=(p+d)/4.
$$

For $0<d<p$, $d\equiv3\bmod4$, $d\ne67$, set $S_d=\gcd(x_d,210n)$. Consider the following two tests only.

- Type I asks for a positive $e\mid S_d^2$ with $d\mid4e+1$.
- Type II asks for positive coprime $A,B$ with $AB\mid S_d$ and $d\mid A+B$.

**Theorem.** At least one test passes at some such $d$ if and only if $n$ is divisible by at least one of

$$
11,\quad13,\quad53,\quad313,\quad1591=37\cdot43,\quad28453=37\cdot769.
$$

This holds whether 67 succeeds or fails. It is especially useful following a failure there. Three sufficient conditions absent from the seven-prime list in [linsen69, Theorem 17](https://github.com/linsen69/erdos-straus-cross-shift/blob/988ce4e1df43a880c86da108c748172ec165fb52/MASTER_PROOF.md#L292-L296) are as follows.

| Divisor of $n$ | Forced $d$ | Type I $e$ | $(4e+1)/d$ | Example prime with misses at 31, 59 and 67 |
|---:|---:|---:|---:|---:|
| 53 | 279 | 1325 | 19 | 855207721 |
| 313 | 1319 | 98595 | 299 | 54686041 |
| 28453 | 113879 | 773779335 | 27179 | 456930027481 |

The three examples avoid all seven earlier factors. In the third condition the product matters. Neither 37 nor 769 alone is on the list. The earlier Theorem 17 classifies **nonconstant affine** Type II shifts. Its [Classification 23](https://github.com/linsen69/erdos-straus-cross-shift/blob/988ce4e1df43a880c86da108c748172ec165fb52/MASTER_PROOF.md#L421-L425) uses only factors forced on the entire unrefined progression. Here we use fixed shifts with extra divisibility information from $n$. These conclusions are compatible.

## Proof that a passing test gives a solution

For Type I put $z_0=\gcd(e,x_d)$, $A=pe/z_0$ and $B=x_d/z_0$. Since $e\mid x_d^2$, at each prime the exponent in $ex_d/z_0^2$ is the absolute difference of the exponents in $e,x_d$, hence at most the exponent in $x_d$. Thus $AB\mid px_d$. Also

$$
4z_0(A+B)=p(4e+1)+d.
$$

As $\gcd(x_d,d)=1$, this implies $d\mid A+B$. In both tests put $N=px_d$, $w=(A+B)/d$. Then $y=Nw/B$ and $z=Nw/A$ are positive integers, and $1/y+1/z=d/N=4/p-1/x_d$.

For instance, if $53\mid n$, then $x_{279}=n+53$ is divisible by 53 and by 5 since $p\equiv1\bmod5$. Take $e=25\cdot53$. This one implication can be checked directly with $4e+1=19\cdot279$. For the other two rows $x_d=n+g$ with $g=313$ or $28453$. In both cases $105\mid x_d$ since $105\mid527+g$ and $n=527+6510m$. The displayed $e$ divides $(105g)^2$ and the stated multipliers verify the congruence. Each row holds for infinitely many primes by Dirichlet's theorem. Indeed $p\equiv-67\bmod g$ is a unit class, $\gcd(g,26040)=1$, and the original progression is reduced. This does not prove infinitely many simultaneous misses.

## Why the finite search is exhaustive

Write $d=67+4h$. Since $n$ is coprime to 210 and 67,

$$
S_d=\gcd(n,h)\gcd(210,527+h).
$$

The first factor is shared with the source. Set $g=\gcd(n,h)$, $j=h/g$, $F=\gcd(210,527+jg)$. It also suffices to consider smaller $g\mid n$ with $h=jg$, since then $gF\mid S_d$. For $h<0$ only $-16\le h\le-1$ is possible. Directly test all $g\mid |h|$ prime to $210\cdot67$, enumerating the divisors of $(gF)^2$ and the coprime pairs with product dividing $gF$.

### Type I with positive $h$

Put $e=E g^2/D$ with $E\mid F^2$ and $D\mid g^2$. This separates the prime factors of 210 from the rest. Let $4e+1=t(67+4jg)$, so $t\equiv3\bmod4$. Rearrangement gives

$$
w=Eg-jtD,\qquad 4gw=D(67t-1)>0,
$$

and multiplying the second equality by $E$ and replacing $Eg$ gives

$$
D\,[t(67E-4jw)-E]=4w^2.
$$

Thus $4jw<67E$ and $D\mid w^2$ since $D$ is odd. Moreover $\gcd(jw,E)=1$. For any prime $r\mid E$, one has $r\mid527+jg$ and $r\nmid527$, hence $r\nmid j$. Also $r\nmid tD$ from $t d=4e+1$ and $D\mid g^2$. Thus $r\nmid w$.

Enumerate all $E\mid210^2$, positive $w,j$ with $4jw<67E$, and $D\mid w^2$ prime to $210\cdot67$. The largest possible $w$ is 738674. Compute

$$
t=\frac{4w^2/D+E}{67E-4jw},\qquad g=\frac{jtD+w}{E}.
$$

Keep integers satisfying the preceding divisibility and coprimality conditions, including $D\mid g^2$ and $\operatorname{rad}(E)\mid527+jg$. Here the radical is the product of distinct prime factors. The program checks the original equalities for every retained row. There is no imposed upper cutoff on $d$.

### Type II with positive $h$

Write $A=aG$, $B=bH$, with $ab\mid F$ and $GH\mid g$. We can shrink $g$ to $GH$ and adjust $j$ so $jg=h$. If $A+B=td$, expansion gives

$$
(4jtG-b)(4jtH-a)=ab-268jt^2<0
$$

because $ab\le210$. Exchange sides to have $4jtH<a$. This bounds all three positive integers $j,t,H$. For every ordered pair $a,b$ with $ab\mid210$ take

$$
G=\frac{67t-bH}{a-4jtH}.
$$

Test positivity, integrality, coprimality and $ab\mid527+jGH$. These are exactly the loops in [classify67.py](classify67.py).

### Enumeration certificate

The [complete table](classification67.csv) has four rows below 67, eight Type I rows above 67 and one Type II row above 67. The distinct $g$ values above 67 are

$$
53,313,299,1111,1573,1591,28453,58903,494989.
$$

Below 67 they are 11 and 13. Removing multiples of already listed divisors gives the six numbers in the theorem. Conversely, for each row $g\mid n$ implies $gF\mid S_d$. Every listed $g$ is coprime to 31. The program checks $d<2041+26040m_0$ for the least nonnegative $m_0\equiv-17/210\bmod g$, so all target shifts are admissible. This finishes the computer-assisted proof.

## Limits and independent checks

For the [earlier terminal example](https://github.com/linsen69/erdos-straus-cross-shift/blob/988ce4e1df43a880c86da108c748172ec165fb52/MASTER_PROOF.md#L371-L390), $p=4742209557133801$ misses at 31, 59 and 67 and avoids the six divisors. A different mechanism gives $d=315$ with $A=31$, $B=6850589$. Indeed $x_{315}=31\cdot5582531\cdot6850589$ and $A+B=21748\cdot315$. The factor $B$ lies outside $S_{315}$. The original archive already gives a solution at 3. Conversely $p=326856121$ misses 31, 59, 67 and 315. Here $x_{315}=31\cdot2635939$ has both primes equal to 1 modulo 3, as is $p$, precluding a signed ratio equal to $-1$ modulo 315.

A small sharp restriction explains the need for a multiplier. Suppose 31 fails, $31B\mid x_d$ and $31+B=jd$. If $j=1$, write $x_d=31Bt$. Then $p+31=B(124t-1)$ and $4\mid B$ because $d\equiv3\bmod4$. Hence $124t-1$ divides $x_{31}$ and is $-1$ modulo 31, a contradiction. At $p=1224142441$ shift 31 fails and $d=315$, $B=599$ gives $j=2$.

Run the following commands with standard Python 3.10 or later.

~~~bash
python classify67.py
python branch67.py
python github_checks.py
~~~

The second program checks the two prime triggers above 67 separately by writing $4Eq^i+1=t(67+4hq)$ with $E\mid6510^2$, $q$ prime outside 6510 and $i=0,1,2$. The third compares direct divisor enumeration with residue dynamic programming on selected examples. It verifies the inputs by trial division. The numerical checks supplement the proof. They do not establish that all failing inputs transfer.
