# Hansen--Sengupta operator

## Informal overview

Krawczyk contracts $\mathbf{X}$ by one big matrix--vector product.
Hansen and Sengupta (1981) [1] observed that if, instead of multiplying
$(I - \mathbf{C}\, \mathbf{F}'(\mathbf{X}))$ by $(\mathbf{X} -
\mathbf{c})$ all at once, you solve the *preconditioned* interval
linear system

$$(\mathbf{C}\, \mathbf{F}'(\mathbf{X}))\, (\mathbf{X} - \mathbf{c}) = -\, \mathbf{C}\, \mathbf{f}(\mathbf{c})$$

by a **componentwise interval Gauss--Seidel sweep**, then each
component of the new box can use the freshly contracted components of
the other variables in place of the raw intervals from $\mathbf{X} -
\mathbf{c}$. This is a strict tightening: Hansen--Sengupta is always
at least as sharp as Krawczyk on the same box with the same
preconditioner, and usually strictly sharper [3], at the cost of one
triangular solve per sweep instead of one matrix product.

The operator retains all the good properties of Krawczyk ---
existence via strict inclusion, quadratic convergence, $H$-matrix
uniqueness condition --- and gains two: per-component
extended-division splitting (each diagonal can produce a gap) and the
ability to contract even when the full comparison matrix fails the
$H$-condition, as long as enough diagonal entries stay away from zero
[3, 4]. This is the operator used inside GlobSol and was for many
years the standard interval-Newton step in rigorous global
optimisation [5].

## Detailed treatment

### 1. Derivation

Start from the preconditioned system that appears inside Krawczyk:

$$\mathbf{M}\, \mathbf{y} = -\, \mathbf{r}, \qquad \mathbf{M} = \mathbf{C}\, \mathbf{F}'(\mathbf{X}), \quad \mathbf{y} = \mathbf{X} - \mathbf{c}, \quad \mathbf{r} = \mathbf{C}\, \mathbf{f}(\mathbf{c}).$$

If we could solve this interval linear system, every root $\mathbf{x}^*
\in \mathbf{X}$ of $\mathbf{f}$ would satisfy $\mathbf{x}^* -
\mathbf{c} = \mathbf{y}$ for some $\mathbf{y}$ in the solution set,
hence $\mathbf{x}^* \in \mathbf{c} + \mathbf{y}$ [1, 3]. Instead of
trying to compute a verified enclosure of the solution set (which
requires something like Rump's method [7]), perform **one sweep** of
the interval Gauss--Seidel iteration on the system, using the current
box $\mathbf{Y} = \mathbf{X} - \mathbf{c}$ as initial guess:

$$\mathbf{Y}_i^{\mathrm{new}} = \frac{1}{\mathbf{M}_{ii}} \!\left( -\, \mathbf{r}_i - \sum_{j < i} \mathbf{M}_{ij}\, \mathbf{Y}_j^{\mathrm{new}} - \sum_{j > i} \mathbf{M}_{ij}\, \mathbf{Y}_j \right),$$

and set $\mathbf{X}_i^{\mathrm{new}} = \mathbf{X}_i \cap (\mathbf{c}_i
+ \mathbf{Y}_i^{\mathrm{new}})$, applied in order $i = 1, \dots, n$.
The full operator is the composition of these $n$ one-dimensional
updates; this is the **Hansen--Sengupta operator** $H(\mathbf{X},
\mathbf{c}, \mathbf{C})$ [1, 3].

### 2. Why it dominates Krawczyk on the same data

Fix $\mathbf{C}$ and $\mathbf{c}$. Hansen--Sengupta differs from
Krawczyk in two ways [3]:

1. **Diagonal extraction.** The $1/\mathbf{M}_{ii}$ division is the
   same extended interval division used in the univariate Moore
   operator. Whenever $0 \notin \mathbf{M}_{ii}$, this gives a
   **tighter** enclosure of $\mathbf{Y}_i$ than Krawczyk's term $(1 -
   \mathbf{M}_{ii})\, \mathbf{Y}_i + \dots$ can produce, because
   Krawczyk keeps $\mathbf{Y}_i$ on both sides of the equation, while
   Gauss--Seidel isolates it on the left before dividing.
2. **Gauss--Seidel reuse.** Each $\mathbf{Y}_i^{\mathrm{new}}$ is used
   immediately in the updates for $i+1, \dots, n$, whereas Krawczyk
   uses only the original $\mathbf{Y}$.

A clean statement (Neumaier 1990, §5.5 [3]): with the same
preconditioner $\mathbf{C}$ and evaluation point $\mathbf{c}$,

$$H(\mathbf{X}, \mathbf{c}, \mathbf{C}) \subseteq K(\mathbf{X}, \mathbf{c}, \mathbf{C}),$$

and the inclusion is usually strict. Hansen--Sengupta has quadratic
convergence under the same assumptions as Krawczyk (Hansen & Sengupta
1981, Thm 2 [1]; Neumaier 1990 Thm 5.5.3 [3]).

### 3. Existence and uniqueness

The same Brouwer/contraction argument applies: if $H(\mathbf{X},
\mathbf{c}, \mathbf{C}) \subset \mathrm{int}(\mathbf{X})$ and
the preconditioned interval matrix $\mathbf{M} = \mathbf{C}\,
\mathbf{F}'(\mathbf{X})$ is an $H$-matrix (equivalently, its
comparison matrix is an $M$-matrix, equivalently strictly diagonally
dominant in a scaled sense), then $\mathbf{f}$ has a unique zero in
$\mathbf{X}$ [1, 3]. The $H$-matrix condition is checkable in $O(n^3)$
and in fact is exactly what guarantees that the interval Gauss--Seidel
sweep converges and does not encounter zero pivots [3].

### 4. Extended division per component

A distinguishing feature: the diagonal division $1/\mathbf{M}_{ii}$ is
evaluated with extended arithmetic [2]. So if $0 \in \mathbf{M}_{ii}$,
the $i$-th update produces either $\emptyset$ (that variable cannot be
extended to a root; return no-root certificate if this happens for
any $i$), the whole line (no information on $\mathbf{Y}_i$), or a
**union of two half-lines**. In the last case the box splits along
the $i$-th axis at a precise point dictated by the operator --- a far
more informative split than blind midpoint bisection [2, 4].

This is the property Kearfott [4, 5] emphasises: interval Gauss--Seidel
inside branch-and-bound is really *three* things fused --- contractor,
existence test, and split-point chooser.

### 5. Preconditioner choice

* **Inverse midpoint.** $\mathbf{C} =
  \mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}$. Standard, free
  from a floating-point LU, produces $\mathbf{M}$ close to the identity
  on small boxes, $\mathbf{M}_{ii} \approx 1$. This makes the
  $H$-matrix test automatically satisfied near a simple root [3].
* **Width-optimal preconditioner.** Kearfott (1990) [4] computes, for
  each row $i$ separately, a preconditioner $\mathbf{y}_i$ that
  minimises the width of the resulting
  $\mathbf{Y}_i^{\mathrm{new}}$ --- one small LP per row. Covered in
  full on the [gauss-seidel](gauss-seidel.md) page; it applies verbatim
  to the Hansen--Sengupta operator.
* **Pivoting.** Hansen--Sengupta is not invariant under row/column
  swaps. On widened boxes, pivoting for **maximum $|\mathbf{M}_{ii}| -
  \mathrm{rad}(\mathbf{M}_{ii})|$** (minimum likelihood of
  containing zero) dominates the usual Gaussian-elimination pivot
  rules [4].

### 6. Pseudocode

```
function HansenSenguptaStep(f, F', X)
    c   = mid(X)
    Jm  = mid(F'(X))
    C   = inv(Jm)                      # fp LU preconditioner
    r   = C * F({c})
    M   = C * F'(X)                    # interval matrix; I-like when C≈Jm^{-1}
    Y   = X - c                        # interval vector
    for i = 1:n
        s = -r[i]
        for j = 1:i-1;  s -= M[i,j] * Y[j]; end   # uses updated Y
        for j = i+1:n;  s -= M[i,j] * Y[j]; end
        if 0 ∈ M[i,i]:
            q = extended_div(s, M[i,i])           # half-line union or R
        else:
            q = s / M[i,i]
        end
        Xi_new = X[i] ∩ (c[i] + q)
        if Xi_new == ∅:
            return NO_ROOT
        elif Xi_new is a union:
            return SPLIT, i, [two components]
        end
        X[i] = Xi_new
        Y[i] = X[i] - c[i]
    end
    if updated X ⊂ int(original X) and M is H-matrix:
        return UNIQUE, X
    end
    return UNKNOWN, X
end
```

A common refinement: run two sweeps per call (forward then backward
through $i$) before returning; this is still $O(n^2)$ interval work
per sweep and often halves the number of outer iterations [5].

### 7. Relationship to interval Gauss elimination

The sweep is equivalent to one iteration of interval Gauss--Seidel on
the *preconditioned* interval system $(\mathbf{C}\,
\mathbf{F}'(\mathbf{X}))\, \mathbf{y} = -\mathbf{C}\,
\mathbf{f}(\mathbf{c})$. Hansen and Sengupta [1] in fact describe the
operator in terms of interval Gaussian elimination with
back-substitution ("IGE"), which is the same algebra, organised by
columns instead of rows, on an upper-triangularised system. Kearfott
(1990) [4] showed that for a *single* sweep starting from the full
box, Gauss--Seidel and IGE produce the same result, but Gauss--Seidel
is cheaper and more natural to iterate.

The name "Hansen--Sengupta operator" stuck for the rowwise
Gauss--Seidel formulation with diagonal extended division; the paper
itself covers both.

### 8. Where Hansen--Sengupta is dominated

* By **preconditioned Gauss--Seidel with a Kearfott preconditioner**
  [4] on wide boxes with mildly singular midpoint Jacobians --- the
  inverse-midpoint preconditioner inside Hansen--Sengupta breaks down
  there, while the width-optimal preconditioner does not.
* By **Rump's verified linear solve** [7] when the aim is not
  contraction but solving a single well-conditioned problem to high
  accuracy --- but Rump's method is not a contractor in the
  branch-and-bound sense.

## References

1. Hansen, E. and Sengupta, S. (1981). Bounding solutions of systems
   of equations using interval analysis. *BIT Numerical Mathematics*
   21, 203--211. Original paper.
   [doi:10.1007/BF01933165](https://doi.org/10.1007/BF01933165)
2. Hansen, E. R. (1978). A globally convergent interval method for
   computing and bounding real roots. *BIT* 18, 415--424. Precursor
   with extended division. [doi:10.1007/BF01932020](https://doi.org/10.1007/BF01932020)
3. Neumaier, A. (1990). *Interval Methods for Systems of Equations*.
   Cambridge University Press. §5.5 --- definitive modern account.
4. Kearfott, R. B. (1990). Preconditioners for the interval
   Gauss--Seidel method. *SIAM J. Numer. Anal.* 27, 804--822.
   [doi:10.1137/0727047](https://doi.org/10.1137/0727047) [[preprint]](https://interval.louisiana.edu/preprints/1988-or-1989-preconditioner-technical-report.pdf)
5. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous
   Problems*. Kluwer. Ch. 6; GlobSol uses a
   Hansen--Sengupta/Gauss--Seidel hybrid.
   [doi:10.1007/978-1-4757-2495-0](https://doi.org/10.1007/978-1-4757-2495-0)
6. Hansen, E. and Walster, G. W. (2003). *Global Optimization Using
   Interval Analysis*, 2nd ed. Marcel Dekker. Extensive coverage of
   Hansen's operator inside global optimisation.
7. Rump, S. M. (2010). Verification methods: rigorous results using
   floating-point arithmetic. *Acta Numerica* 19, 287--449. §10 on
   verified linear solves; §13 on nonlinear systems.
   [doi:10.1017/S096249291000005X](https://doi.org/10.1017/S096249291000005X) [[preprint]](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)

Local PDFs:

* [rump-2010-acta-numerica.pdf](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
  --- reference [7].
* [kearfott-preconditioner-technical-report.pdf](https://interval.louisiana.edu/preprints/1988-or-1989-preconditioner-technical-report.pdf)
  --- reference [4] companion technical report.
* [kearfott-1996-interval-newton-survey.pdf](https://interval.louisiana.edu/preprints/survey.pdf)
  --- reference [5] (Kearfott 1996 survey).
