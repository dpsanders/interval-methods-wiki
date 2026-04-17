# Concavity / non-convexity test

## Informal overview

An interior local minimiser of a $C^2$ function must have a positive
semidefinite Hessian. The *concavity test* — or, more precisely,
Hansen's *non-convexity test* [1] — inverts this: if an interval
enclosure $H(\mathbf{X})$ of the Hessian cannot contain a PSD matrix,
then no interior local minimum lies in $\mathbf{X}$ and the box can be
split along boundary directions or discarded outright. The cheapest
such check is the diagonal test: if $\sup H_{ii}(\mathbf{X}) < 0$ for
any $i$, $f$ is concave in $x_i$ over $\mathbf{X}$ and the interior
has no minimum in that direction [1, 2]. A stronger test checks
Gerschgorin-style whether any symmetric matrix in $H(\mathbf{X})$ can
be PSD [3]; stronger still is verifying $\min \{ \lambda_{\min}(M) : M
\in H(\mathbf{X}) \} > 0$ (proving a unique local minimum) [4]. The
test is quadratic in $n$ per box because it evaluates an interval
Hessian, so it is usually skipped for $n \gtrsim 50$ [2]. Its main
value is as a "negative gatekeeper" — it never improves an upper
bound or locates a minimum, but it eliminates whole regions of
saddle-point territory that interval Newton would waste time
contracting [5].

## Detailed treatment

### Setup

Let $f \in C^2$ and $H : \mathbb{IR}^n \to \mathbb{IR}^{n \times n}$
an interval enclosure of $\nabla^2 f$ on the current box $\mathbf{X}$.
Write $H(\mathbf{X})$ with elementwise intervals $H_{ij}(\mathbf{X}) =
[h_{ij}^{-}, h_{ij}^{+}]$.

### Levels of test, from cheap to strong

**Level 1 — diagonal concavity** [1].

If there exists $i$ such that $\sup H_{ii}(\mathbf{X}) < 0$, then $f$
is concave in $x_i$ on $\mathbf{X}$, hence no interior minimum (in
that direction). Collapse $X_i$ to its face endpoints or simply
discard the interior. Cost: $n$ interval evaluations (one per
diagonal entry).

**Level 2 — Gerschgorin PSD exclusion** [3].

A symmetric matrix $M$ is PSD only if every Gerschgorin disc of $M$
has non-negative lower limit, i.e. for every row $i$,

$$
M_{ii} - \sum_{j \neq i} |M_{ij}| \geq 0.
$$

For the interval Hessian, PSD is *possible* only if for every $i$

$$
\sup H_{ii}(\mathbf{X}) \geq \sum_{j \neq i} \operatorname{mag}(H_{ij}(\mathbf{X})),
$$

where $\operatorname{mag}(I) = \max(|\inf I|, |\sup I|)$. If the test
fails for some $i$, no $M \in H(\mathbf{X})$ is PSD; discard or split
$\mathbf{X}$.

**Level 3 — Rump's regularity / $L D L^\top$ with intervals** [4].

Compute a floating-point $L D L^\top$ on $\operatorname{mid}
H(\mathbf{X})$; then interval-evaluate $L D L^\top$ with interval
arithmetic using the computed $L, D$ to obtain a rigorous enclosure
of the eigenvalues. If all eigenvalues are provably $> 0$, $f$ has a
unique local minimum if a critical point is verified in $\mathbf{X}$.
If any is provably $< 0$, no interior minimum exists. If mixed,
inconclusive. See `../interval-newton/existence-uniqueness.md` for
Rump's rigorous PD-test.

**Level 4 — block/Cholesky with Taylor slopes** [7, 8].

For very tight boxes, compute a slope-based Hessian enclosure
(Neumaier 1990) [7] instead of a naive interval
gradient-of-gradient. This is essential on problems like Rosenbrock
where the interval Hessian is very pessimistic near the long valley.

### Hansen's original non-convexity test

Hansen (1980) [1] and Hansen (1992, §8.2; Hansen–Walster 2003,
§12.4.3) [2] use Level 1 + Level 2 combined. The slightly stronger
variant, *"non-convex restriction"*, does not discard $\mathbf{X}$
outright but *restricts* it to the sub-box in which the diagonal test
fails, by splitting off slabs where $H_{ii}(\mathbf{X}) < 0$. This is
more conservative than pure discard and occasionally useful when $f$
is convex in some coordinates but not others.

### Outcomes

For an interior box $\mathbf{X}$ (no coordinate on a face of
$\mathbf{X}_0$):

```
if diagonal test fails:        discard X
elif Gerschgorin PSD fails:    discard X
elif Rump-PD holds:            mark X as "potential unique minimum",
                               hand to verified interval Newton.
else:                          inconclusive; keep and bisect.
```

For a boundary box (some face $x_i = \inf X_{0,i}$ active), the
reduced Hessian on the tangent space is what matters; Level 1 must be
restricted to free coordinates [6].

### Mid-Hessian issues

A recurring wart: Level 3 and Level 4 both rely on a numerically
computed factorisation of $\operatorname{mid} H(\mathbf{X})$, but at
the *true* minimum the midpoint Hessian can be nearly singular
(degenerate minima), and at saddle points it is indefinite. When
$\operatorname{mid} H(\mathbf{X})$ has a condition number above a
threshold, GlobSol and Hansen–Walster fall back to the cheaper Level
1 / 2 tests [2, 6]. An $\varepsilon$-inflation of $\mathbf{X}$ (Rump
1983) [9] sometimes restores regularity of $\operatorname{mid} H$,
but not reliably.

### Interaction with interval Newton

Concavity and interval Newton are complementary: Newton narrows the
box *assuming* a critical point is present; the concavity test
*verifies* the nature of that critical point once Newton has proved
uniqueness. The standard sequence [2, 6] is:

1. Monotonicity test (`monotonicity-test.md`) — eliminate boxes
   without stationary points.
2. Interval Newton on $\nabla f = 0$ — contract surviving boxes and
   detect uniqueness.
3. Concavity test — on uniqueness-verified boxes, prove positive
   definiteness via Level 3/4 to confirm a local minimum; on
   pre-Newton boxes, use Level 1/2 to eliminate saddle regions.

### Implementation in the user's code

In `moore_skelboe_krawczyk` (see
`/Users/davidsanders/Dropbox/code/intervals/interval_optimization.jl`)
the PSD test on $\operatorname{mid} H(\mathbf{X}_k)$ is *not
rigorous*: it uses `isposdef(Symmetric(mid.(H)))`, which certifies
positive-definiteness at the midpoint only. To obtain a rigorous
verified-minimum classification, replace this line with a Level-3
interval PD test (the simplest form is a rigorous Cholesky of
$H(\mathbf{X}_k)$ via interval Gauss elimination; the more efficient
one is Rump's algorithm `isspd` from JuliaIntervals's verified linear
algebra layer [4, 9]).

### Sharp edges

- **Dependency in the Hessian.** $H(\mathbf{X})$ built by generic
  interval AD suffers worse dependency than the gradient, because it
  involves products of Jacobians. Use a one-shot interval Hessian
  (e.g. `ForwardDiff.hessian` on interval-valued inputs) and, where
  possible, slopes [7].

- **Saddle vs. interior-min distinction.** The concavity test alone
  cannot distinguish a saddle from a shallow minimum if the Hessian
  has mixed signs; that is what the tangent-space reduced Hessian is
  for [6].

- **Degenerate minima.** At a minimum with a zero eigenvalue, no
  Level 3 PD test can succeed; the minimum is unverifiable by
  Hessian methods alone. Kearfott (1996, §5.5) [6] discusses this
  limit.

## References

1. **Hansen, E. R. (1980)**. "Global optimization using interval
   analysis — the multi-dimensional case." *Numerische Mathematik*
   **34**, 247–270. Introduces the non-convexity test (Levels 1 and
   2). DOI: https://doi.org/10.1007/BF01396702

2. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   §12.4.3. Definitive exposition including boundary variant.
   ISBN 978-0-8247-4059-7.

3. **Varga, R. S. (2004)**. *Geršgorin and His Circles*. Springer
   Series in Computational Mathematics 36. Reference for Gerschgorin
   disc estimates used in Level 2.

4. **Rump, S. M. (2006)**. "Verification of positive definiteness."
   *BIT Numerical Mathematics* **46**, 433–452. Rigorous PD test via
   floating-point Cholesky + interval residual.
   DOI: https://doi.org/10.1007/s10543-006-0056-1

5. **Csendes, T., and Pintér, J. (1993)**. "The impact of accelerating
   tools on the interval subdivision algorithm for global
   optimization." *European Journal of Operational Research*
   **65**(3), 314–320. Ablation: concavity alone gives 1.5–3x
   speedup. DOI: https://doi.org/10.1016/0377-2217(93)90071-T

6. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer. §5.5 covers the PD test combined with interval
   Newton. DOI: https://doi.org/10.1007/978-1-4757-2495-0

7. **Neumaier, A. (1990)**. *Interval Methods for Systems of
   Equations*. Cambridge University Press. §§5.5–5.6 for slope-based
   Hessian enclosures.

8. **Berz, M., and Makino, K. (1998)**. "Verified integration of ODEs
   and flows using differential algebraic methods on high-order
   Taylor models." *Reliable Computing* **4**(4), 361–369.

9. **Rump, S. M. (1983)**. "Solving algebraic problems with high
   accuracy." In *A New Approach to Scientific Computation*, Academic
   Press, 51–120. $\varepsilon$-inflation and verified PD tests.

10. **Kreinovich, V., and Kearfott, R. B. (eds.) (1996)**.
    *Applications of Interval Computations*. Kluwer. Contains several
    papers on rigorous PD tests.

### Cross-references

- `hansen.md` — concavity as step 4 of Hansen's pipeline.
- `../interval-newton/existence-uniqueness.md` — Rump's rigorous PD
  test and $\varepsilon$-inflation.
- `../inclusion-forms/slopes.md` — slope-based Hessian enclosures.
