# Krawczyk operator

## Informal overview

Krawczyk's 1969 trick [1] is to replace the offending interval-matrix
inversion in multivariate interval Newton with a *point* matrix
$\mathbf{C}$, typically a midpoint-Jacobian inverse computed in
ordinary floating point. Starting from the fixed-point form $x = x -
\mathbf{C} f(x)$ of Newton's method, interval-evaluating the mean-value
expansion about $\mathbf{c} \in \mathbf{X}$ gives

$$K(\mathbf{X}, \mathbf{c}, \mathbf{C}) = \mathbf{c} - \mathbf{C}\, \mathbf{f}(\mathbf{c}) + \bigl(I - \mathbf{C}\, \mathbf{F}'(\mathbf{X})\bigr)(\mathbf{X} - \mathbf{c}).$$

No interval system is ever solved. The operator is a pure
matrix--vector evaluation in interval arithmetic. Every zero of
$\mathbf{f}$ in $\mathbf{X}$ lies in $K(\mathbf{X}, \mathbf{c},
\mathbf{C}) \cap \mathbf{X}$; and if $K$ is strictly inside
$\mathbf{X}$ together with $\|I - \mathbf{C}\, \mathbf{F}'(\mathbf{X})\|
< 1$ in a suitable norm, there is a unique zero in $\mathbf{X}$ [2, 5, 9].
Convergence is quadratic once $\mathbf{X}$ is small enough, matching
Moore's form [5]. The operator is cheap, parallelisable, and the
natural "first thing to try" before reaching for Hansen--Sengupta or
preconditioned Gauss--Seidel --- which dominate it in terms of
contraction, but at the cost of an inner linear solve.

## Detailed treatment

### 1. Derivation

Consider the Newton fixed-point map $g(\mathbf{x}) = \mathbf{x} -
\mathbf{C}\, \mathbf{f}(\mathbf{x})$ for a non-singular real matrix
$\mathbf{C}$. Its Jacobian is $\mathbf{g}'(\mathbf{x}) = I -
\mathbf{C}\, \mathbf{f}'(\mathbf{x})$. Fix $\mathbf{c} \in \mathbf{X}$
and apply the mean-value form to $g$:

$$g(\mathbf{x}) \in g(\mathbf{c}) + \mathbf{G}'(\mathbf{X})(\mathbf{X} - \mathbf{c}), \qquad \mathbf{G}'(\mathbf{X}) = I - \mathbf{C}\, \mathbf{F}'(\mathbf{X}),$$

valid for any $\mathbf{x} \in \mathbf{X}$. Any zero $\mathbf{x}^*$ of
$\mathbf{f}$ in $\mathbf{X}$ is a fixed point of $g$, so $\mathbf{x}^*
\in g(\mathbf{c}) + \mathbf{G}'(\mathbf{X})(\mathbf{X} - \mathbf{c})$
[1, 5]. Writing this out,

$$K(\mathbf{X}, \mathbf{c}, \mathbf{C}) = \mathbf{c} - \mathbf{C}\, \mathbf{f}(\mathbf{c}) + (I - \mathbf{C}\, \mathbf{F}'(\mathbf{X}))(\mathbf{X} - \mathbf{c}).$$

Three design choices are free: the **center** $\mathbf{c}$, usually
$\mathrm{mid}(\mathbf{X})$; the **preconditioner** $\mathbf{C}$,
usually $\mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}$ from a
floating-point LU solve (the so-called *inverse-midpoint
preconditioner*); and the **enclosure** $\mathbf{F}'(\mathbf{X})$ of
the Jacobian --- natural extension, mean value, or slopes [5, 9].

### 2. Geometry

Compared with the naive interval Newton $\mathbf{c} -
\mathbf{F}'(\mathbf{X})^{-1}\, \mathbf{f}(\mathbf{c})$, Krawczyk
replaces the interval-matrix inverse by the point-matrix $\mathbf{C}$
and pays by keeping an explicit $(\mathbf{X} - \mathbf{c})$ fattening
term. Geometrically:

* With $\mathbf{C} = \mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}$,
  the midpoint $\mathbf{c} - \mathbf{C}\, \mathbf{f}(\mathbf{c})$ is
  *exactly* a floating-point Newton step --- Krawczyk's operator is
  "Newton step plus an interval error bar" [9].
* The fattening $(I - \mathbf{C}\, \mathbf{F}'(\mathbf{X}))(\mathbf{X}
  - \mathbf{c})$ vanishes as $\mathbf{X}$ contracts to a point, whence
  the operator becomes exact; this is the source of quadratic
  convergence [5].
* In $n = 1$, Krawczyk with $\mathbf{C} =
  1/\mathrm{mid}(\mathbf{F}'(\mathbf{X}))$ is **not** the same
  interval as the Moore operator $c - f(c)/\mathbf{F}'(\mathbf{X})$;
  Moore's form is strictly tighter whenever $0 \notin
  \mathbf{F}'(\mathbf{X})$ [3, 5]. Krawczyk is favoured in
  multivariate settings because the Moore form is impractical there.

### 3. Existence, uniqueness, and convergence

**Theorem** (Krawczyk 1969 [1]; Moore 1977 [2]; see also Rump 2010,
Thm 13.3 [9]). Let $\mathbf{C}$ be non-singular, $\mathbf{c} \in
\mathbf{X}$, and suppose

$$K(\mathbf{X}, \mathbf{c}, \mathbf{C}) \subset \mathrm{int}(\mathbf{X}).$$

Then

1. $\mathbf{f}$ has at least one zero in $\mathbf{X}$ (by Brouwer's
   fixed-point theorem applied to $g$) [2, 9];
2. if in addition the interval matrix $I - \mathbf{C}\,
   \mathbf{F}'(\mathbf{X})$ has spectral radius strictly less than $1$
   (equivalently, its comparison matrix is an $H$-matrix), then that
   zero is **unique** in $\mathbf{X}$ and $g$ is a contraction there
   [5, 9];
3. the iteration $\mathbf{X}_{k+1} = \mathbf{X}_k \cap K(\mathbf{X}_k,
   \mathbf{c}_k, \mathbf{C}_k)$ with $\mathbf{c}_k =
   \mathrm{mid}(\mathbf{X}_k)$ and $\mathbf{C}_k =
   \mathrm{mid}(\mathbf{F}'(\mathbf{X}_k))^{-1}$ converges
   *quadratically* to that zero once $\mathbf{X}_k$ is small enough
   [5].

The uniqueness statement is the heart of Rump's verification
framework: computing $K(\mathbf{X}, \mathbf{c}, \mathbf{C})$ in
outward-rounded floating-point intervals and checking $K \subset
\mathrm{int}(\mathbf{X})$ is a rigorous, machine-checkable
existence-and-uniqueness test [9]. See
[existence-uniqueness.md](existence-uniqueness.md).

### 4. Pseudocode

```
function KrawczykStep(f, F', X)
    c   = mid(X)
    Jm  = mid(F'(X))                  # point Jacobian at midpoint, computed in fp
    C   = inv(Jm)                     # fp LU; not verified
    fc  = F({c})                      # interval evaluation at c
    J   = F'(X)                       # interval Jacobian enclosure
    K   = c - C*fc + (I - C*J)*(X - c)
    Xnew = X ∩ K
    if Xnew == ∅:                    return NO_ROOT
    if K ⊂ int(X):
        if ρ(|I - C*J|) < 1:         return UNIQUE, Xnew
        else:                         return EXISTS, Xnew
    end
    return UNKNOWN, Xnew
end
```

$\rho$ denotes spectral radius of the magnitude matrix; in practice
one checks the cheaper sufficient condition $\|I - \mathbf{C}\,
\mathbf{F}'(\mathbf{X})\|_\infty < 1$ or the $H$-matrix property of
the comparison matrix [5].

### 5. Comparison with Moore's form

Let $N$ denote Moore's univariate operator and $K$ Krawczyk's. Then

$$N(\mathbf{X}, c) \subseteq K(\mathbf{X}, c, 1/\mathrm{mid}(\mathbf{F}'(\mathbf{X}))) \qquad (n = 1,\ 0 \notin \mathbf{F}'(\mathbf{X})).$$

This strict containment is why Moore's form --- when it is computable
--- is preferred in one dimension [3, 5]. In $n > 1$, Moore's form
would require a verified enclosure of $\mathbf{F}'(\mathbf{X})^{-1}$,
which costs about the same as a full Rump linear-system solve [9], so
Krawczyk (or Hansen--Sengupta, or Gauss--Seidel) wins in practice. The
Shearer--Wolfe variant [4] replaces $\mathbf{F}'(\mathbf{X})(\mathbf{X}
- \mathbf{c})$ by the tighter slope enclosure of $\mathbf{f}(\mathbf{X})
- \mathbf{f}(\mathbf{c})$, giving a strictly sharper operator:

$$K_{SW}(\mathbf{X}, \mathbf{c}, \mathbf{C}) = \mathbf{c} - \mathbf{C}\, \mathbf{f}(\mathbf{c}) + (I - \mathbf{C}\, \mathbf{S}(\mathbf{X}, \mathbf{c}))(\mathbf{X} - \mathbf{c}),$$

where $\mathbf{S}(\mathbf{X}, \mathbf{c})$ is a slope matrix with
$\mathbf{f}(\mathbf{x}) - \mathbf{f}(\mathbf{c}) = S\, (\mathbf{x} -
\mathbf{c})$ for some $S \in \mathbf{S}(\mathbf{X}, \mathbf{c})$ ---
Krawczyk--Neumaier or Rump slopes; see
[inclusion-forms/slopes.md](../inclusion-forms/slopes.md).

### 6. Preconditioner choice

The *inverse-midpoint* preconditioner $\mathbf{C} =
\mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}$ is the canonical
choice and is asymptotically optimal when $\mathbf{F}'(\mathbf{X})$ is
near-scalar (small radius) [5]. It fails when
$\mathrm{mid}(\mathbf{F}'(\mathbf{X}))$ is (numerically)
singular --- typical at turning points, bifurcations, or
under-determined systems. In branch-and-bound, a near-singular
midpoint Jacobian is a strong signal to **split** $\mathbf{X}$ [6, 8].

Kearfott [6, 7] showed that for the related Gauss--Seidel operator,
row-wise *width-optimal* preconditioners --- solving a small LP per
row --- are strictly superior on widened boxes where the inverse
midpoint is ill-conditioned. The same construction applies to
Krawczyk (replace the scalar $\mathbf{C}$ by a different preconditioner
per row of the operator) but is less commonly used in practice,
because by the time the preconditioner is non-trivial one usually
prefers Gauss--Seidel.

### 7. Role inside branch-and-bound

* Krawczyk plays two roles: **contractor** ($\mathbf{X} \gets
  \mathbf{X} \cap K$) and **existence/uniqueness test** ($K \subset
  \mathrm{int}(\mathbf{X})$ with the spectral condition) [8, 9].
* Because Krawczyk does not produce an extended-division split, its
  output is always a single interval box. When the contraction stalls,
  branch-and-bound falls back to midpoint bisection, or switches to
  Hansen--Sengupta / preconditioned Gauss--Seidel, both of which *can*
  produce splits in individual components [8].
* The operator is embarrassingly parallel: the product $(I -
  \mathbf{C}\, \mathbf{F}'(\mathbf{X}))(\mathbf{X} - \mathbf{c})$ is a
  BLAS2 interval matrix--vector, and $K(\mathbf{X}, \mathbf{c},
  \mathbf{C})$ for many different candidate boxes can be batched.

### 8. Sharp edges

* **Rounding of $\mathbf{c}$ and $\mathbf{C}$.** The centre
  $\mathbf{c}$ and preconditioner $\mathbf{C}$ do not have to be exact
  --- they are only part of the similarity transform defining the
  fixed-point map. But they do have to be **representable**: if
  $\mathbf{c} \in \mathbf{X}$ is not a machine number, convert to a
  thin interval $[\mathbf{c}, \mathbf{c}]$ and let the outward
  rounding absorb it [9].
* **Overflow on wide boxes.** $\mathbf{F}'(\mathbf{X})$ on a very wide
  box can produce entries $[-\infty, \infty]$; the product $(I -
  \mathbf{C}\, \mathbf{F}'(\mathbf{X}))(\mathbf{X} - \mathbf{c})$ is
  then $[-\infty, \infty]^n$ and the operator gives no information.
  Pre-split.
* **Effect of reordering.** Unlike Gauss--Seidel, the operator is
  insensitive to variable or equation ordering --- the symmetry is
  baked in.

## References

1. Krawczyk, R. (1969). Newton-Algorithmen zur Bestimmung von
   Nullstellen mit Fehlerschranken. *Computing* 4, 187--201. Original
   paper. [doi:10.1007/BF02234767](https://doi.org/10.1007/BF02234767)
2. Moore, R. E. (1977). A test for existence of solutions to nonlinear
   systems. *SIAM J. Numer. Anal.* 14, 611--615.
   [doi:10.1137/0714040](https://doi.org/10.1137/0714040)
3. Rall, L. B. (1981). A comparison of the existence theorems of
   Kantorovich and Moore. *SIAM J. Numer. Anal.* 18, 494--505.
   [doi:10.1137/0718032](https://doi.org/10.1137/0718032)
4. Shearer, J. M. and Wolfe, M. A. (1985). An improved form of the
   Krawczyk--Moore algorithm. *Appl. Math. Comput.* 17, 229--239.
   [doi:10.1016/0096-3003(85)90029-7](https://doi.org/10.1016/0096-3003(85)90029-7)
5. Neumaier, A. (1990). *Interval Methods for Systems of Equations*.
   Cambridge University Press. §5.4 on Krawczyk; Thm 5.4.8 on
   convergence; §5.5 on preconditioners.
6. Kearfott, R. B. (1990). Preconditioners for the interval
   Gauss--Seidel method. *SIAM J. Numer. Anal.* 27, 804--822.
   [doi:10.1137/0727047](https://doi.org/10.1137/0727047) [[preprint]](https://interval.louisiana.edu/preprints/1988-or-1989-preconditioner-technical-report.pdf)
7. Kearfott, R. B., Hu, C., and Novoa III, M. (1991). A review of
   preconditioners for the interval Gauss--Seidel method. *Interval
   Computations* 1, 59--85.
8. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous
   Problems*. Kluwer. Uses Krawczyk as a fallback when preconditioned
   Gauss--Seidel is too expensive.
   [doi:10.1007/978-1-4757-2495-0](https://doi.org/10.1007/978-1-4757-2495-0)
9. Rump, S. M. (2010). Verification methods: rigorous results using
   floating-point arithmetic. *Acta Numerica* 19, 287--449. §13.
   Theorem 13.3 states Krawczyk verification; INTLAB `verifynlss` uses
   Krawczyk with $\varepsilon$-inflation.
   [doi:10.1017/S096249291000005X](https://doi.org/10.1017/S096249291000005X) [[preprint]](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)

Local PDFs:

* [rump-2010-acta-numerica.pdf](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
  --- reference [9]; Thm 13.3 and Algorithm 13.4 cover the Krawczyk
  verification pattern.
* [kearfott-preconditioner-technical-report.pdf](https://interval.louisiana.edu/preprints/1988-or-1989-preconditioner-technical-report.pdf)
  --- related technical report on preconditioners, reference [6, 7].
* [kearfott-1996-interval-newton-survey.pdf](https://interval.louisiana.edu/preprints/survey.pdf)
  --- reference [8]; Kearfott 1996 interval-computations survey.
