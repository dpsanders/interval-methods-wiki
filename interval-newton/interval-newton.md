# Interval Newton operator

## Informal overview

The interval Newton operator is what you get if you hand the classical
Newton iterate to interval arithmetic and ask it to produce a set that
must contain every root inside a starting box. Pick a point $c$ in the
box $\mathbf{X}$, take an interval enclosure $\mathbf{F}'(\mathbf{X})$
of the derivative on the whole box, and form

$$N(\mathbf{X}, c) = c - \frac{f(c)}{\mathbf{F}'(\mathbf{X})}.$$

Because $\mathbf{F}'(\mathbf{X})$ is guaranteed to contain every value
of $f'$ on $\mathbf{X}$, the mean-value theorem forces every root of
$f$ in $\mathbf{X}$ to lie in $N(\mathbf{X}, c)$ [1, 6]. The operator
is a *contractor*: we keep $\mathbf{X} \cap N(\mathbf{X}, c)$ and
iterate. The geometry is exactly the classical Newton tangent-line
intersection, but the tangent is fattened into a wedge of all possible
slopes, so the intersection with the $x$-axis is an interval instead
of a point.

Two things can go wrong. If $\mathbf{F}'(\mathbf{X})$ straddles zero
the division is either empty (no root in $\mathbf{X}$, a certificate
of non-existence), the whole real line, or an "extended-interval"
union of two half-lines that forces a split of $\mathbf{X}$ [3, 5].
And on thin or zero-width problems with an enclosure that is not a
point, the naive form cannot give quadratic convergence on its own ---
that is what Krawczyk, Hansen--Sengupta and Gauss--Seidel are for.
This page covers the pure form and its fault lines; the preconditioned
operators live on their own pages.

## Detailed treatment

### 1. Univariate operator

Let $f : \mathbb{R} \to \mathbb{R}$ be $C^1$, $\mathbf{X} =
[\underline{x}, \overline{x}]$ an interval, and $c \in \mathbf{X}$
(usually the midpoint $\mathrm{mid}(\mathbf{X})$). Let
$\mathbf{F}'$ be an inclusion function for $f'$, so that
$\mathbf{F}'(\mathbf{X}) \supseteq \{ f'(x) : x \in \mathbf{X} \}$.
The **Moore--Newton operator** [1] is

$$N(\mathbf{X}, c) = c - \frac{f(c)}{\mathbf{F}'(\mathbf{X})}.$$

The division is interval division; when $0 \in \mathbf{F}'(\mathbf{X})$
it is **extended** (Kahan) division [3, 5], producing one of
$\mathbb{R}$, $(-\infty, a] \cup [b, \infty)$ (two disjoint
half-lines), a half-line, or $\emptyset$.

**Key properties** [1, 6, 7]:

* **Containment (root enclosure).** If $x^* \in \mathbf{X}$ and
  $f(x^*) = 0$ then $x^* \in N(\mathbf{X}, c)$. Hence every root in
  $\mathbf{X}$ is in $\mathbf{X} \cap N(\mathbf{X}, c)$ [1].
* **Non-existence certificate.** If $\mathbf{X} \cap N(\mathbf{X}, c)
  = \emptyset$ then $f$ has no root in $\mathbf{X}$ [7].
* **Existence + uniqueness certificate.** If $N(\mathbf{X}, c)
  \subset \mathrm{int}(\mathbf{X})$ (strict interior inclusion)
  and $0 \notin \mathbf{F}'(\mathbf{X})$, then $f$ has *exactly one*
  root in $\mathbf{X}$, and hence in $N(\mathbf{X}, c)$ [2, 7]. This
  is Moore's test; see [existence-uniqueness](existence-uniqueness.md).

**Quadratic convergence (univariate, thin-data case).** If the
inclusion $\mathbf{F}'$ has isotonicity and excess
$\mathrm{rad}(\mathbf{F}'(\mathbf{X})) =
O(\mathrm{rad}(\mathbf{X}))$, and if $0 \notin
\mathbf{F}'(\mathbf{X})$, then the sequence $\mathbf{X}_{k+1} =
\mathbf{X}_k \cap N(\mathbf{X}_k, c_k)$ with $c_k =
\mathrm{mid}(\mathbf{X}_k)$ satisfies
$\mathrm{rad}(\mathbf{X}_{k+1}) =
O(\mathrm{rad}(\mathbf{X}_k)^2)$ once $\mathbf{X}_k$ is small
enough (Neumaier 1990, Thm 5.1.7) [7]. This is the direct interval
analogue of the classical Newton quadratic convergence, and it
requires the midpoint evaluation $f(c_k)$ to be done in interval
arithmetic as well (otherwise the operator is no longer an enclosure).

### 2. Classical multivariate form (why it is a bad idea)

For $\mathbf{f} : \mathbb{R}^n \to \mathbb{R}^n$, the naive extension is

$$N(\mathbf{X}, \mathbf{c}) = \mathbf{c} - \mathbf{F}'(\mathbf{X})^{-1}\, \mathbf{f}(\mathbf{c}),$$

where $\mathbf{F}'(\mathbf{X})$ is now an **interval matrix** enclosure
of the Jacobian. Two problems [7, 9]:

1. **Inverting an interval matrix is hard.** The set $\{ A^{-1} : A
   \in \mathbf{F}'(\mathbf{X}) \}$ is generally not representable as an
   interval matrix; any computable hull is a (usually severe)
   overestimate. Computing a verified enclosure of
   $\mathbf{F}'(\mathbf{X})^{-1}$ --- e.g. via Rump's method --- is
   itself about as expensive as solving the linear system rigorously
   [9].
2. **Wrapping effect.** Even if one could compute
   $\mathbf{F}'(\mathbf{X})^{-1}$, the product
   $\mathbf{F}'(\mathbf{X})^{-1}\, \mathbf{f}(\mathbf{c})$ wraps
   aggressively, because the matrix entries are treated as independent
   intervals when they are in fact functionally dependent [7].

This is why the textbook multivariate interval Newton operator is
almost never used directly. The practical operators replace the
explicit inversion with

* a **constant numerical preconditioner** $\mathbf{C} \approx
  \mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}$ (Krawczyk:
  $\mathbf{C}\, \mathbf{f}(\mathbf{c}) - (I - \mathbf{C}\,
  \mathbf{F}'(\mathbf{X}))(\mathbf{X} - \mathbf{c})$) [4, 9],
* **interval Gauss elimination** inside an interval Gauss--Seidel sweep
  (Hansen--Sengupta; Kearfott) [8, 10],
* or a **row-wise preconditioned** interval Gauss--Seidel (Kearfott
  1990) [10].

All three avoid computing any enclosure of
$\mathbf{F}'(\mathbf{X})^{-1}$, and all three reduce to the Moore form
in $n = 1$.

### 3. Extended division and splitting

When $0 \in \mathbf{F}'(\mathbf{X})$, the naive division is not a
single interval. Kahan's extended interval division [3, 5]: for
$a \in \mathbb{R}$, $\mathbf{B} = [\underline{b}, \overline{b}]$ with
$0 \in \mathbf{B}$,

$$\frac{a}{\mathbf{B}} = \begin{cases}
(-\infty, a/\underline{b}] \cup [a/\overline{b}, \infty) & a > 0,\ \underline{b} < 0 < \overline{b} \\
[a/\overline{b}, \infty) & a > 0,\ \underline{b} = 0 \\
(-\infty, a/\underline{b}] & a > 0,\ \overline{b} = 0 \\
(-\infty, \infty) & a = 0,\ 0 \in \mathbf{B},\ \mathbf{B} \neq \{0\} \\
\emptyset & a \neq 0,\ \mathbf{B} = \{0\} \\
\end{cases}$$

and symmetrically for $a < 0$. The operator then returns a union of at
most two intervals. In the branch-and-bound loop this is a natural
**splitting point**: if

$$N(\mathbf{X}, c) = c - f(c)/\mathbf{F}'(\mathbf{X}) = \mathbf{L} \cup \mathbf{R},$$

we push $\mathbf{X} \cap \mathbf{L}$ and $\mathbf{X} \cap \mathbf{R}$
onto the work stack. The split point $c$ is forced by the operator
rather than by a heuristic bisection, which is one of the
distinguishing features of interval Newton inside branch-and-bound
[5, 8].

### 4. Pseudocode (univariate; the form used inside B&B)

```
function InnewtonStep(f, F', X, tol)
    c = mid(X)                        # midpoint, rounded inward
    fc = F({c})                       # interval evaluation of f at a point interval
    D  = F'(X)                        # interval derivative enclosure
    Q  = c - fc / D                   # extended interval division
    if Q is empty:
        return NO_ROOT
    if Q is a union L ∪ R:
        return SPLIT, [X ∩ L, X ∩ R]
    N = Q
    Xnew = X ∩ N
    if Xnew ⊂ int(X) and 0 ∉ D:
        status = UNIQUE               # Moore's existence + uniqueness test
    else:
        status = UNKNOWN
    return status, Xnew
end
```

The branch-and-bound driver loops `InnewtonStep` until either the
status is `UNIQUE` (certified), the radius is below tolerance, or the
operator fails to contract ("stall",
$\mathrm{rad}(\mathbf{X}_{\mathrm{new}}) \geq \alpha \cdot
\mathrm{rad}(\mathbf{X})$ with $\alpha$ typically around $0.75$),
at which point one bisects $\mathbf{X}$ [8].

### 5. Thin intervals, zero-width data, and why naive Newton stalls

If the inclusion $\mathbf{F}'(\mathbf{X})$ is too wide --- e.g. the
natural extension on a wide box with sign-changing derivative --- then
$0 \in \mathbf{F}'(\mathbf{X})$ on every subbox, every step produces a
split, and the branch-and-bound tree explodes. Two common remedies
[7, 9]:

* **Tighten $\mathbf{F}'$** using a mean-value / slope form for $f'$ on
  $\mathbf{X}$ (see
  [inclusion-forms/mean-value-form](../inclusion-forms/mean-value-form.md)
  and [inclusion-forms/slopes](../inclusion-forms/slopes.md)). Slopes
  due to Krawczyk--Neumaier and Rump give a genuinely tighter
  enclosure of the divided difference $(f(\mathbf{X}) -
  f(c))/(\mathbf{X} - c)$, and using that in place of
  $\mathbf{F}'(\mathbf{X})$ still preserves the root-enclosure property
  while often removing zeros from the enclosure [9].
* **Precondition.** Krawczyk's operator (next page) replaces the
  direct division by a fixed-point map whose contraction does *not*
  require $0 \notin \mathbf{F}'(\mathbf{X})$ --- although it still
  needs $\rho(|I - \mathbf{C}\, \mathbf{F}'(\mathbf{X})|) < 1$ for
  contraction [4, 7].

On zero-width problems (point intervals, i.e. when $c \in \mathbf{X}$
is the only point of $\mathbf{X}$) the operator is exact up to the
wrapping of $\mathbf{F}'(\mathbf{X})$.

### 6. Where the operator sits in a branch-and-bound driver

Interval Newton is not a standalone solver for the
branch-and-bound setting; it is a **contractor-with-certificate** [8]:

* **Filter.** It removes parts of $\mathbf{X}$ that provably contain
  no root.
* **Certify.** $N(\mathbf{X}, c) \subset \mathrm{int}(\mathbf{X})$
  certifies a unique root and can trigger a switch to a fast inner
  iteration (Rump-style $\varepsilon$-inflation + interval Newton, see
  [existence-uniqueness](existence-uniqueness.md)) [9].
* **Split.** Extended division produces a forced split point --- often
  much better than midpoint bisection when the root is near a corner
  of $\mathbf{X}$ [5, 8].

## References

1. Moore, R. E. (1966). *Interval Analysis*. Prentice-Hall. Original
   definition of the interval Newton operator (Ch. 7).
2. Moore, R. E. (1977). A test for existence of solutions to nonlinear
   systems. *SIAM J. Numer. Anal.* 14, 611--615.
   [doi:10.1137/0714040](https://doi.org/10.1137/0714040)
3. Kahan, W. M. (1968). A more complete interval arithmetic. Lecture
   notes, U. Michigan. Extended division.
4. Krawczyk, R. (1969). Newton-Algorithmen zur Bestimmung von
   Nullstellen mit Fehlerschranken. *Computing* 4, 187--201.
   [doi:10.1007/BF02234767](https://doi.org/10.1007/BF02234767)
5. Hansen, E. R. (1978). A globally convergent interval method for
   computing and bounding real roots. *BIT Numerical Mathematics* 18,
   415--424. Extended-division splitting.
   [doi:10.1007/BF01932020](https://doi.org/10.1007/BF01932020)
6. Moore, R. E. (1979). *Methods and Applications of Interval
   Analysis*. SIAM Studies in Applied Mathematics 2. Extended
   discussion of univariate and multivariate interval Newton.
   [doi:10.1137/1.9781611970906](https://doi.org/10.1137/1.9781611970906)
7. Neumaier, A. (1990). *Interval Methods for Systems of Equations*.
   Cambridge University Press. Chapter 5 is the canonical reference
   --- Thm 5.1.7 (quadratic convergence), §5.3 (extended division and
   splitting).
8. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous
   Problems*. Kluwer. Chapter 1 situates the operator inside
   branch-and-bound; Chapter 6 gives the pseudocode used in GlobSol.
   [doi:10.1007/978-1-4757-2495-0](https://doi.org/10.1007/978-1-4757-2495-0)
9. Rump, S. M. (2010). Verification methods: rigorous results using
   floating-point arithmetic. *Acta Numerica* 19, 287--449. §13
   (nonlinear problems) contains Thm 13.2 (interval Newton) and
   Thm 13.3 (Krawczyk-form verification).
   [doi:10.1017/S096249291000005X](https://doi.org/10.1017/S096249291000005X) [[preprint]](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
10. Alefeld, G. and Herzberger, J. (1983). *Introduction to Interval
    Computations*. Academic Press. Chapter 19 on interval Newton.

Local PDFs:

* [rump-2010-acta-numerica.pdf](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
  --- reference [9].
* [kearfott-1996-interval-newton-survey.pdf](https://interval.louisiana.edu/preprints/survey.pdf)
  --- reference [8] (Kearfott's 1996 survey "Interval Computations:
  Introduction, Uses, and Resources"; companion to the Kluwer book).
