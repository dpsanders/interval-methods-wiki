# Preconditioned interval Gauss--Seidel

## Informal overview

This is Hansen--Sengupta with one dial turned all the way up: instead
of using a single, global preconditioner $\mathbf{C} =
\mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}$, use **a different
preconditioner for each row** of the interval linear system, and pick
each row's preconditioner to minimise the width of the resulting
component update. Kearfott (1990) [1] observed that when
$\mathbf{F}'(\mathbf{X})$ is wide --- the regime that branch-and-bound
actually spends most of its time in --- the inverse-midpoint
preconditioner is close to pathological: it tries to make $\mathbf{C}\,
\mathbf{F}'(\mathbf{X}) \approx I$, but the wide intervals blow up the
off-diagonal entries, and the whole Gauss--Seidel sweep becomes a
no-op. Width-optimal preconditioners, chosen by one linear programme
per row, produce strictly tighter enclosures on wide boxes and reduce
to inverse-midpoint on thin ones [1, 2].

The operator is now three operations per outer step: (i) build a
preconditioned row $\mathbf{e}_i^\top\, \mathbf{C}_i\,
\mathbf{F}'(\mathbf{X})$ and right-hand side $\mathbf{e}_i^\top\,
\mathbf{C}_i\, \mathbf{f}(\mathbf{c})$ for each $i$; (ii) do one
Gauss--Seidel sweep with extended diagonal division and per-component
splitting; (iii) test strict inclusion for certification. In the
ranges where Krawczyk gives no contraction, preconditioned
Gauss--Seidel often contracts substantially and may split [1, 3].

## Detailed treatment

### 1. Setting

We want to contract $\mathbf{X}$ using the linearised system

$$\mathbf{F}'(\mathbf{X})\, (\mathbf{x} - \mathbf{c}) \ni -\, \mathbf{f}(\mathbf{c}).$$

A row-wise preconditioner is a matrix $\mathbf{Y} \in \mathbb{R}^{n
\times n}$ (one row $\mathbf{y}_i^\top$ per equation) applied from the
left:

$$\underbrace{\mathbf{y}_i^\top \mathbf{F}'(\mathbf{X})}_{=:\ \mathbf{A}_i^\top \in \mathbb{IR}^n}\, (\mathbf{x} - \mathbf{c}) \ni -\, \mathbf{y}_i^\top \mathbf{f}(\mathbf{c}) =: \mathbf{b}_i \in \mathbb{IR}.$$

One Gauss--Seidel update for the $k$-th coordinate ($k = 1, \dots, n$),
with current interval box $\mathbf{V}$ for $\mathbf{x} - \mathbf{c}$,
sweeps the $n$ rows in order and for row $i = k$ solves for
$\mathbf{V}_k$:

$$\mathbf{V}_k^{\mathrm{new}} = \frac{1}{\mathbf{A}_{i,k}} \!\left( \mathbf{b}_i - \sum_{j \neq k} \mathbf{A}_{i,j}\, \mathbf{V}_j \right), \qquad \mathbf{X}_k^{\mathrm{new}} = \mathbf{X}_k \cap (\mathbf{c}_k + \mathbf{V}_k^{\mathrm{new}}).$$

The whole operator $GS(\mathbf{X}; \{\mathbf{y}_i\})$ is one sweep
through $i = 1, \dots, n$ of these updates. Kearfott's insight [1] is
that $\mathbf{y}_i$ can be chosen *independently per row* --- the
operator is still a valid contractor as long as each $\mathbf{y}_i$ is
a real vector.

### 2. Width-optimal preconditioner (Kearfott 1990)

For a fixed row $i$ and coordinate $k$, view the update
$\mathbf{V}_k^{\mathrm{new}}$ as a function of the preconditioner
vector $\mathbf{y}_i$. Two features compete [1, 2]:

* $\mathbf{A}_{i,k}(\mathbf{y}) = \mathbf{y}^\top
  \mathbf{F}'(\mathbf{X})_{\cdot, k}$ --- we want this *not to contain
  zero* and to be as "thin and far from zero" as possible, so that the
  division is meaningful and tight.
* The numerator $\mathbf{b}_i(\mathbf{y}) - \sum_{j \neq k}
  \mathbf{A}_{i,j}(\mathbf{y})\, \mathbf{V}_j$ --- we want this as
  narrow as possible, which means the off-diagonal entries
  $\mathbf{A}_{i,j}(\mathbf{y})$ should be narrow.

The **width-optimal preconditioner for $(i, k)$** is the $\mathbf{y}$
that minimises the width of $\mathbf{V}_k^{\mathrm{new}}(\mathbf{y})$
subject to $0 \notin \mathbf{A}_{i,k}(\mathbf{y})$. Kearfott (1990) [1]
shows this is a small **linear programme** in $2n - 1$ variables (the
$y_j$ plus slacks for the width of $\mathbf{A}_{i,j}(\mathbf{y})\,
\mathbf{V}_j$), solvable in $O(n^3)$ per row and therefore $O(n^4)$
per full sweep. On problems of realistic size ($n \leq 50$) this is
not the bottleneck --- the interval matrix--vector products dominate
[3].

A cheaper relative is the **C-preconditioner** (*center
preconditioner* or *S-preconditioner*, different names in different
papers), solving only for $\mathbf{y}$ that minimises the width of
$\mathbf{A}_{i,k}(\mathbf{y})$ itself, ignoring the off-diagonal
interaction. This is a mini-LP in $n$ variables and reduces to
inverse-midpoint when $\mathbf{F}'(\mathbf{X})$ is thin [2, 4].

Kearfott, Hu, and Novoa (1991) [2] document a family:

| preconditioner | what it minimises | per-row cost |
|---|---|---|
| inverse-midpoint | nothing; $\mathbf{y}_i^\top = \mathbf{e}_i^\top \mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}$ | one fp LU total |
| C (pivotal) | width of $\mathbf{A}_{i,k}$ | $O(n^2)$ LP |
| S | width of $\mathbf{A}_{i,k}$, with sign constraints | $O(n^2)$ LP |
| width-optimal | width of $\mathbf{V}_k^{\mathrm{new}}$ | $O(n^3)$ LP |
| linear-programming-based (LP) | width of the hull after one sweep | $O(n^3)$ LP |

A rule of thumb inside GlobSol [3]: use inverse-midpoint on thin boxes
(say $\mathrm{rad}(\mathbf{X}) < 10^{-2}$), switch to
width-optimal on wide boxes where the inverse-midpoint sweep fails to
contract by at least a factor $0.75$.

### 3. Pivoting

Because each Gauss--Seidel update divides by $\mathbf{A}_{i,k}$, we
want to choose, *for each coordinate $k$*, an equation index $i$ such
that $\mathbf{A}_{i,k}$ is well away from zero. Kearfott's pivoting
rule [1]:

1. For each unassigned coordinate $k$, compute a **"mignitude score"**
   $\mathrm{mig}(\mathbf{A}_{i,k}) = \min\{|a| : a \in
   \mathbf{A}_{i,k}\}$ for each remaining $i$.
2. Pair $k$ with the $i$ that maximises the score, remove both from
   the pools, repeat.

Equivalently, find a maximum-weight matching in the bipartite graph of
(equation, coordinate) with edge weights
$\mathrm{mig}(\mathbf{A}_{i,k})$. For $H$-matrix
$\mathbf{F}'(\mathbf{X})$ the identity pairing is optimal, which is
why the default is to enumerate $i = k$ [3]. Pivoting matters on
near-singular-midpoint boxes --- precisely the ones where
inverse-midpoint preconditioning has already failed.

### 4. Extended-division splits

Same as in Hansen--Sengupta (and for the same reason) [5, 6]: if $0
\in \mathbf{A}_{i,k}$ after preconditioning, extended division
produces either $\emptyset$ (no-root), the full line (no information),
or a union of two intervals. Unions are **stored** as split candidates
and pushed onto the B&B stack; the current box is replaced by the
smaller of the two components for the rest of the sweep.

### 5. When does preconditioned Gauss--Seidel dominate Krawczyk?

Let $W(T)$ denote some scalar width measure of operator $T$'s output.

* On **thin** boxes ($\mathrm{rad}(\mathbf{X})$ small,
  $\mathbf{F}'(\mathbf{X})$ nearly a point matrix): all three
  operators --- Krawczyk with inverse-midpoint, Hansen--Sengupta with
  inverse-midpoint, preconditioned Gauss--Seidel with width-optimal
  --- agree to leading order, and $W(K) = W(H) = W(GS) +
  O(\mathrm{rad}(\mathbf{X})^2)$ [6]. Use Krawczyk: it is the
  cheapest.
* On **medium** boxes: Hansen--Sengupta strictly dominates Krawczyk
  (see [hansen-sengupta.md](hansen-sengupta.md) §2). GS with
  inverse-midpoint equals Hansen--Sengupta here [6].
* On **wide** boxes near a root, with moderately conditioned midpoint
  Jacobian: preconditioned GS with width-optimal preconditioner can
  contract where inverse-midpoint-based Hansen--Sengupta cannot,
  because width-optimal preconditioners can deliver $0 \notin
  \mathbf{A}_{i,k}(\mathbf{y})$ even when $0 \in
  (\mathrm{mid}(\mathbf{F}'(\mathbf{X}))^{-1}\,
  \mathbf{F}'(\mathbf{X}))_{i,k}$. This is the regime Kearfott 1990
  [1] was built for.
* On **wide** boxes with near-singular
  $\mathrm{mid}(\mathbf{F}'(\mathbf{X}))$: all operators fail;
  split [3].

### 6. Pseudocode

```
function PrecondGSStep(f, F', X, precond_mode)
    c     = mid(X)
    J     = F'(X)                                   # interval Jacobian enclosure
    fc    = F({c})                                  # interval at point
    pivot = mignitude_matching(J)                   # assigns eq i to coord k
    V     = X - c
    for k in 1:n
        i = pivot(k)
        y = choose_preconditioner(J, i, k, precond_mode)   # fp LP or LU row
        A = y' * J                                  # interval row, length n
        b = y' * fc                                 # interval scalar
        if 0 ∈ A[k]:
            q = extended_div( (-b - Σ_{j≠k} A[j] V[j]),  A[k] )
        else:
            q = (-b - Σ_{j≠k} A[j] V[j]) / A[k]
        end
        Xk_new = X[k] ∩ (c[k] + q)
        if Xk_new == ∅:            return NO_ROOT
        elif Xk_new is a union:    return SPLIT, k, components
        X[k] = Xk_new
        V[k] = X[k] - c[k]
    end
    return UNKNOWN_or_UNIQUE, X
end
```

### 7. Interaction with branch-and-bound

A representative `solve(f, X0)` loop using preconditioned Gauss--Seidel
[3]:

```
stack = [X0]
certified = []
while stack not empty
    X = pop!(stack)
    # cheap filter: evaluate f on X; if 0 ∉ F(X), continue
    repeat
        status, X_new = PrecondGSStep(f, F', X, inverse_midpoint)
        match status:
            NO_ROOT:   discard; break
            UNIQUE:    push!(certified, X_new); break
            SPLIT:     push components onto stack; break
            UNKNOWN:
                if rad(X_new) < tol:
                    push!(certified_or_unknown, X_new); break
                if rad(X_new) / rad(X) > 0.75:
                    # stall; switch preconditioner or bisect
                    if preconditioner was inverse-midpoint:
                        retry with width-optimal
                    else:
                        bisect X_new, push both halves
                    break
                X = X_new
    end
end
```

Two things worth noting:

* **Certification inside the loop.** Once $N(\mathbf{X}) \subset
  \mathrm{int}(\mathbf{X})$ is detected (with appropriate
  $H$-matrix condition), the box can be moved off the stack and
  refined *outside* the branch-and-bound driver using ordinary Rump
  $\varepsilon$-inflation + interval Newton --- this is much faster
  than continuing to split [7].
* **Preconditioner reuse.** On a node of the B&B tree, the
  preconditioner can be reused from the parent at negligible cost,
  which is another reason to prefer Gauss--Seidel with a reasonable
  preconditioner over recomputing Krawczyk from scratch [3].

### 8. Sharp edges

* **Floating-point LP.** The preconditioner LPs are solved in ordinary
  floating point; the preconditioner does not need to be verified,
  only the Gauss--Seidel sweep itself needs outward rounding [1, 3].
  If the LP returns a numerically near-zero $\mathbf{A}_{i,k}$, fall
  back to inverse-midpoint or bisect.
* **Degenerate objective.** If $\mathbf{F}'(\mathbf{X})$ contains a
  matrix with a zero $k$-th column then $\mathbf{A}_{i,k}$ is $[0, 0]$
  for every preconditioner; the coordinate cannot be contracted by
  Gauss--Seidel and must be bisected.
* **Variable ordering.** Unlike Krawczyk, GS is order-dependent; with
  pivoting the dependence is usually mild, but forward+backward double
  sweeps are a cheap hedge.

## References

1. Kearfott, R. B. (1990). Preconditioners for the interval
   Gauss--Seidel method. *SIAM J. Numer. Anal.* 27(4), 804--822.
   Foundational. [doi:10.1137/0727047](https://doi.org/10.1137/0727047) [[preprint]](https://interval.louisiana.edu/preprints/1988-or-1989-preconditioner-technical-report.pdf)
2. Kearfott, R. B., Hu, C., and Novoa III, M. (1991). A review of
   preconditioners for the interval Gauss--Seidel method. *Interval
   Computations* 1, 59--85. Family of preconditioners and comparison.
3. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous
   Problems*. Kluwer Academic Publishers. GlobSol chapter uses the
   width-optimal preconditioner as its default.
   [doi:10.1007/978-1-4757-2495-0](https://doi.org/10.1007/978-1-4757-2495-0)
4. Kearfott, R. B. (2005). A new, pivotal, preconditioner for the
   interval Gauss--Seidel method. *Reliable Computing* (S-preconditioner
   variant). [[preprint]](https://interval.louisiana.edu/preprints/2005_new_S_preconditioner.as_submitted.pdf)
5. Hansen, E. and Sengupta, S. (1981). Bounding solutions of systems
   of equations using interval analysis. *BIT Numerical Mathematics*
   21, 203--211. [doi:10.1007/BF01933165](https://doi.org/10.1007/BF01933165)
6. Neumaier, A. (1990). *Interval Methods for Systems of Equations*.
   Cambridge University Press. §5.5 and §5.6 cover Gauss--Seidel and
   general row-preconditioned operators.
7. Rump, S. M. (2010). Verification methods: rigorous results using
   floating-point arithmetic. *Acta Numerica* 19, 287--449.
   $\varepsilon$-inflation and verified linear solves.
   [doi:10.1017/S096249291000005X](https://doi.org/10.1017/S096249291000005X) [[preprint]](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
8. Gau, C. Y. and Stadtherr, M. A. (2002). New interval methodologies
   for reliable chemical process modeling. *Comput. Chem. Eng.* 26(6),
   827--840. Practical LP-based preconditioners for wide boxes.
   [doi:10.1016/S0098-1354(02)00006-1](https://doi.org/10.1016/S0098-1354(02)00006-1)
9. Hansen, E. R. and Walster, G. W. (2003). *Global Optimization Using
   Interval Analysis*, 2nd ed. Marcel Dekker. Ch. 9 on linear systems.

Local PDFs:

* [kearfott-preconditioner-technical-report.pdf](https://interval.louisiana.edu/preprints/1988-or-1989-preconditioner-technical-report.pdf)
  --- reference [1, 2] technical report on preconditioners.
* [kearfott-2005-new-S-preconditioner.pdf](https://interval.louisiana.edu/preprints/2005_new_S_preconditioner.as_submitted.pdf)
  --- reference [4] (S-preconditioner).
* [kearfott-shi-scan-preconditioner.pdf](https://interval.louisiana.edu/preprints/shi-scan-preconditioner.pdf)
  --- follow-up preconditioner comparison.
* [kearfott-1996-interval-newton-survey.pdf](https://interval.louisiana.edu/preprints/survey.pdf)
  --- reference [3] (Kearfott 1996 survey companion).
* [rump-2010-acta-numerica.pdf](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
  --- reference [7].
