# GlobSol (Fortran 95)

## Informal overview

GlobSol is R. Baker Kearfott's reference implementation of the
interval-Newton / generalised-bisection global optimiser that his 1996
monograph *Rigorous Global Search: Continuous Problems* [1] describes.
It is written in Fortran 95 on top of INTLIB (Kearfott's own Fortran 77
interval library [3], later superseded by INTLIB_90 and by Kearfott's
Fortran interval support packages). The tool solves both unconstrained
and constrained global minimisation and verified equation-solving [4].
Most of what the later literature calls "Kearfott's algorithm" is what
GlobSol does in the constrained case: an interval Fritz-John or KKT
system is assembled, and interval-Newton is applied to the KKT system
as a set of equations, producing *verified* existence and uniqueness
certificates [1, 4].

GlobSol's notability is historical — it is the canonical Kearfott B&B
framework — and practical: the published descriptions [1, 4] give a
remarkably complete account of the data structures, which is what this
page summarises. We do **not** read the Fortran source here, so the
description below is distilled from the 1996 monograph and Kearfott's
user guide [4].

## Architecture (as described in the monograph and the user guide)

### Problem representation

GlobSol expects the problem in a CSP-like form: an objective $\varphi$
and inequality / equality constraints given as a Fortran 95 program
using a restricted operator-overloaded algebra [4]. The Fortran input
file is compiled and executed to *construct* — not evaluate — an
**internal code list**: a straight-line program of three-address
instructions over floating-point and interval temporaries [4, §5].
Variables are declared with special types `CDLVAR` (decision variable),
`CDLLHS` (objective), `CDLEQ` (equality constraint), `CDLINEQ`
(inequality constraint), `TYPE(INTERVAL)` (imprecise constant). For
example, the problem

$$\min \varphi(x) = -2 x_1^2 - x_2^2 \quad \text{s.t.} \quad x_1^2 - x_2^2 = 0,\; x_1^2 + x_2^2 - 1 \le 0,\; x_1^2 - x_2 \le 0$$

is written as a short Fortran 95 routine that calls `INITIALIZE_CODELIST`,
assigns to `PHI`, `C(1)`, `G(1)`, `G(2)`, and calls `FINISH_CODELIST`
[4, §3.1].

Kearfott's user guide notes that this code list is "very similar to the
DAG produced in the COCONUT environment" [4, §5] and that Schichl's
group actually built a translator from the COCONUT DAG format [7] into
the GlobSol code-list format so that GlobSol could read AMPL/GAMS
problems through the COCONUT pipeline [4, §9]. The code list is the
single shared representation used by

- the natural-extension evaluator (for interval bounds on $f$, $g$, $h$),
- the automatic differentiation pass (for gradients and Jacobians —
  forward mode, exact partials in interval arithmetic),
- the Taylor-coefficient evaluator (for higher-order mean-value forms
  and interval slopes),
- the symbolic substitution used in preconditioning.

The code list is built once at the start of the run and executed many
times per box; its design means that every method — evaluation,
differentiation, slope, symbolic preconditioning — is a different
interpreter over the same linearised IR [4, §5].

### Variables, expressions, constraints

Each variable carries an initial search interval and optionally integer
type information; integer variables participate in the same code list
but are rounded at specific points. Each constraint carries a tag
(`equality`, `inequality`, `slack`, `active`, `bound`), a pointer into
the code list, and a status field updated at each node of the search
tree [1, Ch. 5]. There is no separate "expression tree" the way IBEX
has: in GlobSol the code list *is* the DAG, flattened.

### Rejection tests

A box is either bisected or rejected. Rejection tests, in order, are
[1, Ch. 5]:

1. **Range test (feasibility).** The natural extension — plus a
   mean-value form at the box midpoint — of each inequality must
   straddle feasibility.
2. **Monotonicity test (unconstrained or on active constraints).** If
   every component of the interval gradient has a fixed sign on
   $\mathbf{X}$, the minimum is attained on a face — the interior is
   discarded and the appropriate face is pushed back.
3. **Midpoint test (cutoff).** If the natural lower bound on
   $f(\mathbf{X})$ exceeds the best known upper bound plus tolerance,
   discard.
4. **Nonconvexity test.** If any diagonal of the interval Hessian is
   negative on $\mathbf{X}$, there is no interior minimiser; combined
   with the monotonicity test this eliminates many boxes.
5. **Interval Newton on KKT.** On square active sets, the Fritz-John
   equations are formed and preconditioned interval Gauss-Seidel is run
   [2]. Existence-and-uniqueness succeeds ⇒ the box is proven to contain
   exactly one critical point and is moved to the verified list;
   emptiness succeeds ⇒ reject; otherwise the Newton step returns a
   contracted subbox for further bisection.

### Upper-bounding

GlobSol maintains a floating-point incumbent $f_{\mathrm{up}}$. Feasible
points are produced by a local optimiser (a damped Newton on the KKT
system, using midpoints of the current box as starting point; in the
experimental version, IPOPT [4, §10]) and every accepted improvement is
*certified*: an $\varepsilon$-inflated box around the candidate is
tested by interval Newton for the existence of a feasible point with
$f \le \tilde f + \varepsilon$. Only certified incumbents are allowed to
tighten $f_{\mathrm{up}}$ [1, Ch. 5].

### Branch-and-bound driver

A single priority queue (ordered by lower bound on $f(\mathbf{X})$, the
Moore-Skelboe rule [1]) holds pending boxes. The main driver is the
subroutine `FIND_GLOBAL_MIN` in `f90intbi/rigorous_global_search.f90`
[4, §7]:

```
while queue not empty:
    pop box X with smallest lb(f)
    apply contraction (constraint propagation, interval Newton)
    if not discarded: apply rejection tests
    if not discarded and not verified: bisect (on the coordinate
        selected by a smear-based heuristic) and push children
```

The verified-solution list accumulates boxes for which existence and
uniqueness have been proven. Termination produces a list of verified
boxes plus a list of "unreduced" boxes smaller than the user's tolerance
(which may contain solutions the algorithm could not verify — e.g.
non-isolated feasible sets) [4, §3.2].

### Integer variables

Integer variables are handled by branching: at bisection, if the chosen
coordinate is integer, the box is split on integer values rather than
on the midpoint. The rest of the pipeline (contraction, rejection
tests) is unchanged, which is what makes the framework MINLP-capable in
principle [1, Ch. 5].

### Package organisation

From the user guide [4, §7] the top of the tree is:

- `f90intbi/` — the branch-and-bound driver (`FIND_GLOBAL_MIN` and
  initialisation/completion routines).
- `intlib.alt/` — modified INTLIB [3] interval arithmetic.
- `linpack.alt/` and `minpack.alt/` — dense linear algebra [5] and local
  optimisation [6] for the inner preconditioning and upper-bounding
  steps.
- `overload/` — the `CODELIST_CREATION` module (operator overloading
  that constructs the code list), the `optimize_codelist` pass (redundant
  operation removal), and the driver `makegrad` that produces a
  differentiated code list.
- `function/` — functions that *interpret* the code list to evaluate
  objective, constraints, gradients, Hessian diagonals, and Fritz-John
  matrices.
- `symbolic/` — the `cdllatex.f90` / `make_tex.f90` module that prints a
  code list as LaTeX.

The driver script `globsol <filename> ?` [4, §6] chains: compile the
`.f90`, run it to produce `<filename>.CDL`, call `makegrad` to get a
differentiated list `<filename>G.CDL`, call `optimize_codelist` to
prune redundant ops, then run `find_global_min` against `GlobSol.CFG`
and the box-data file `<filename>.DT?`, producing `<filename>.OT?`,
`<filename>_verified_list.TXT`, and `<filename>_unverified_list.TXT`.

### Extensibility

GlobSol is not modular in the IBEX sense. Users extend it by editing
the Fortran source to add a new rejection test, a new preconditioner,
or a new bisection heuristic [1, Ch. 6]. The "experimental" version
[4, §10] incorporated linear relaxations [8], Taylor arithmetic through
COSY [9], and IPOPT [10] for the local step; these were absorbed by
re-compiling against modified modules rather than by a plugin
mechanism.

## Licence

**Boost Software License** [4, §1]. GlobSol is open-source and free for
commercial and academic use. The distribution also ships with
dependencies under their own licences (INTLIB, LINPACK, MINPACK-1).
This wiki's policy treats the source as non-MIT (Boost is permissive
but distinct), so we describe architecture from the user guide rather
than from source reading. The package was historically distributed
from [interval.louisiana.edu/GlobSol/download_GlobSol.html](https://interval.louisiana.edu/GlobSol/download_GlobSol.html).

## References

1. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous
   Problems*. Kluwer Academic, Dordrecht.
   [doi:10.1007/978-1-4757-2495-0](https://doi.org/10.1007/978-1-4757-2495-0)
2. Kearfott, R. B. (1997). Empirical evaluation of innovations in
   interval branch and bound algorithms for nonlinear systems.
   *SIAM J. Sci. Comput.* 18(2), 574–594.
   [doi:10.1137/S1064827594266131](https://doi.org/10.1137/S1064827594266131)
3. Kearfott, R. B., Dawande, M., Du, K. and Hu, C. (1994). Algorithm
   737: INTLIB — a portable Fortran 77 elementary function library.
   *ACM Trans. Math. Software* 20(4), 447–459.
   [doi:10.1145/198429.198433](https://doi.org/10.1145/198429.198433) [[preprint]](https://interval.louisiana.edu/preprints/multcluster.pdf)
4. Kearfott, R. B. (2007). *GlobSol User Guide*. Department of
   Mathematics, University of Louisiana at Lafayette. Local copy:
   `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`.
5. Dongarra, J. J., Bunch, J. R., Moler, C. B. and Stewart, G. W.
   (1979). *LINPACK Users' Guide*. SIAM.
6. Moré, J. J., Garbow, B. S. and Hillstrom, K. E. (1980). *User guide
   for MINPACK-1*. Tech. Rep. ANL-80-74, Argonne National Laboratory.
7. Schichl, H. and Neumaier, A. (2005). Interval analysis on directed
   acyclic graphs for global optimization. *J. Global Optim.* 33(4),
   541–562. [doi:10.1007/s10898-004-0937-z](https://doi.org/10.1007/s10898-004-0937-z)
8. Kearfott, R. B. and Hongthong, S. (2005). Validated linear
   relaxations and preprocessing: some experiments. *SIAM J. Optim.*
   16, 418–433. [doi:10.1137/030602186](https://doi.org/10.1137/030602186)
9. Berz, M. et al. (1996). COSY INFINITY and its applications to
   nonlinear dynamics. In *Computational Differentiation*, SIAM,
   363–365.
10. Wächter, A. and Biegler, L. T. IPOPT, [projects.coin-or.org/Ipopt](https://projects.coin-or.org/Ipopt).

Local PDFs: `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`,
`https://interval.louisiana.edu/preprints/interval-methods-in-mathematical-programming.pdf`,
`https://interval.louisiana.edu/preprints/1988-or-1989-preconditioner-technical-report.pdf`,
`https://interval.louisiana.edu/preprints/survey.pdf`.
