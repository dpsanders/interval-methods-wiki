# HC4-Revise: forward–backward evaluation on the expression DAG

*The workhorse contractor. One pass forward to evaluate, one pass backward to
project each operation's output interval onto its inputs.*

## Informal overview

Given a numerical constraint like $x^2 + y = z$, HC4-Revise treats the
arithmetic expression as a directed acyclic graph (DAG) whose leaves are
variables and whose internal nodes are arithmetic operators [1, 2]. To
contract a box:

1. **Forward sweep.** Evaluate the expression using interval arithmetic from
   leaves to root. At every node you now know the interval of values that
   node can take, given the current variable boxes [1].

2. **Impose the constraint at the root.** For an equation $\mathrm{expr} = 0$
   you intersect the root's forward value with $[0,0]$; for an inequality
   $\mathrm{expr} \le 0$ with $[-\infty, 0]$ [1].

3. **Backward sweep.** Walk the DAG from root to leaves. At every node
   $w = f(u, v)$, you already have a forward interval for $w$, but now you
   also have a *tighter* interval for $w$ coming from the constraint. Project
   this tighter interval onto $u$ and $v$ using the inverse of the arithmetic
   operation. Intersect the result with the existing interval at $u$ and $v$.
   Continue down [1, 2].

The leaves are the variables, and the backward sweep gives you the contracted
variable intervals directly. That is the whole algorithm.

HC4-Revise is cheap (linear in the number of DAG nodes, like one evaluation
of the function), general (works on any arithmetic expression), and sound [1].
Its limitation is the *dependency problem*: if a variable occurs more than
once in the expression, the contractor treats each occurrence as an
independent interval during the backward pass, and so it enforces only *hull
consistency* (also called 2B-consistency) rather than the optimal
contractor [1, 3]. See the pitfalls section below.

The algorithm is due to Benhamou, Goualard, Granvilliers and Puget [1]. The
name "HC4" denotes the fourth-generation hull-consistency algorithm: HC1
through HC3 relied on decomposing constraints into ternary primitives,
whereas HC4 operates directly on the full expression tree [1].

## Detailed treatment

### Expression DAG

Let the constraint $c : f(x_1, \ldots, x_n) = 0$ be represented by a DAG whose
nodes carry (i) an operator label ($+$, $\times$, $\sin$, $\mathrm{sqr}$, a
variable, or a constant) and (ii) an interval attribute [2]. Variables appear
as leaves; if a variable occurs $k$ times in the expression, it appears as
$k$ distinct leaf nodes in the tree representation (DAG sharing is a
refinement we address below). Let the set of variable leaves be $L$, with
each $\ell \in L$ carrying a current interval $\mathbf{X}_\ell$. Let
$\mathrm{root}(c)$ be the root node.

### HC4-Revise for a single constraint

HC4-Revise takes the current variable box
$\mathbf{X} = (\mathbf{X}_1, \ldots, \mathbf{X}_n)$ and the constraint DAG,
and returns a contracted box. Pseudocode ($[v]$ denotes the interval
attribute on DAG node $v$):

    procedure HC4Revise(c, X):
        # --- Forward sweep: bottom-up evaluation.
        for node v in topological order (leaves to root):
            if v is a variable leaf ℓ:
                [v] := X_ℓ
            elif v is a constant k:
                [v] := [k, k]
            else:                                   # v = op(v1, ..., vk)
                [v] := natural_extension(op, [v1], ..., [vk])

        # --- Impose the constraint at the root.
        [root(c)] := [root(c)] ∩ target_interval(c)
        if [root(c)] = ∅: return ∅

        # --- Backward sweep: top-down projection.
        for node v in reverse topological order (root to leaves):
            if v has children v1, ..., vk with v = op(v1,...,vk):
                for i = 1..k:
                    [v_i] := [v_i] ∩ bwd_op_i(op, [v], [v1], ..., [vk])
                    if [v_i] = ∅: return ∅

        # --- Collect variable intervals.
        for each variable x_i:
            X_i' := ⋂ { [ℓ] : ℓ is a leaf for x_i }
        return X'

Here $\mathrm{target\_interval}(c)$ is $[0,0]$ for equalities, $[-\infty, 0]$
for $\le 0$, etc., and $\mathrm{bwd\_op}_i$ is the **backward projection** of
operator $\mathrm{op}$ onto its $i$-th argument, given the (now tightened)
interval of its output [1]. For the elementary operations these backward
projections are standard [4, 5]:

$$
\begin{aligned}
\mathrm{bwd\_plus}_1([w], [u], [v]) &= ([w] - [v]) \cap [u], \\
\mathrm{bwd\_plus}_2([w], [u], [v]) &= ([w] - [u]) \cap [v], \\
\mathrm{bwd\_mul}_1([w], [u], [v]) &= ([w] / [v]) \cap [u] \quad \text{(extended division)}, \\
\mathrm{bwd\_mul}_2([w], [u], [v]) &= ([w] / [u]) \cap [v], \\
\mathrm{bwd\_sqr}([w], [u]) &= \bigl(\sqrt{[w]} \cup -\sqrt{[w]}\bigr) \cap [u], \\
\mathrm{bwd\_exp}([w], [u]) &= \log([w]) \cap [u], \\
\mathrm{bwd\_log}([w], [u]) &= \exp([w]) \cap [u], \\
\mathrm{bwd\_sin}([w], [u]) &= \{\,u \in [u] : \sin(u) \in [w]\,\}.
\end{aligned}
$$

The tricky cases are non-monotonic operators (the square, $\sin$, $\cos$) and
division by an interval containing zero, which requires **extended interval
division** returning a pair of intervals; for HC4 the resulting hull is
taken [1, 4].

Complexity: a single pass over the DAG, each node doing $O(1)$ interval work.
Total $O(|E|)$ where $|E|$ is the number of DAG edges. Memory: one interval
attribute per node plus the output [1, 2].

### Running to a fixed point on one constraint

HC4-Revise is not idempotent: running it twice on the same constraint can
tighten further, because the second forward sweep uses the newly tightened
leaf intervals produced by the first backward sweep [1]. Iterating to a
quasi-fixed point on a single constraint gives the *hull consistency* closure
for that constraint.

Termination is guaranteed in exact arithmetic because the boxes form a
well-founded order under inclusion [6, §14]; in floating-point one uses a
stopping criterion based on relative width,
$\max_i |w(\mathbf{X}_i^{k+1}) - w(\mathbf{X}_i^k)| < \varepsilon$. The usual
practice in HC4 implementations is to **not** iterate HC4-Revise inside a
single constraint, and instead to rely on the outer AC3-style queue across
all constraints (see below and the separate fixed-point page) [1, 7].

### Multi-constraint propagation queue

Given a CSP with constraints $c_1, \ldots, c_m$, HC4 uses an AC3-style [7]
propagation loop:

    procedure HC4(C = {c_1,...,c_m}, X):
        Q := {c_1, ..., c_m}
        while Q ≠ ∅:
            pick and remove some c from Q
            X_old := X
            X := HC4Revise(c, X)
            if X = ∅: return ∅
            for each variable x_i with X_i strictly tighter than (X_old)_i:
                for each constraint c' that mentions x_i, c' ≠ c:
                    Q := Q ∪ {c'}
        return X

The tight bookkeeping is the "revise only when needed" rule: a constraint is
re-enqueued iff some variable it mentions has been contracted since it was
last processed. This turns a naive $O(m \times k)$ loop into an amortised
one [7].

Queue discipline matters. Sorting by expected contraction (hardest constraint
first) can accelerate convergence; LIFO vs FIFO differ in practice [6, §14].
IBEX exposes this as the contractor `CtcHC4` with tunable ratio
parameters [8].

### Variables occurring multiple times: the dependency problem

HC4-Revise enforces **hull consistency** only when every variable occurs at
most once in the constraint [1, 3]. If $x$ appears multiple times, the
forward sweep treats each occurrence as an independent interval, and the
backward sweep produces a contraction that is safe (no real solution is lost)
but weaker than the hull. Classic example:

$$
c :\quad x - x = 0.
$$

HC4-Revise on $\mathbf{X} = [-1, 1]$:

- Forward: two leaves $[-1,1]$, subtraction node $[-2, 2]$.
- Impose: root intersected with $\{0\}$ gives $[0, 0]$.
- Backward at the subtraction node $w = u - v$:
  $$
  \begin{aligned}
  u &\leftarrow ([w] + [v]) \cap [u] = ([0,0] + [-1,1]) \cap [-1,1] = [-1,1], \\
  v &\leftarrow ([u] - [w]) \cap [v] = ([-1,1] - [0,0]) \cap [-1,1] = [-1,1].
  \end{aligned}
  $$
- Result: $\mathbf{X}' = [-1, 1]$. No contraction at all.

The true solution set is, of course, every $x \in \mathbb{R}$, so no
contraction is correct here; but on a constraint like $x^2 - x = 0$ the hull
consistency answer is $[0, 1]$ whereas HC4-Revise (which writes $x^2$ as
$x \cdot x$ and so sees two occurrences of $x$) gives a strictly weaker
contraction [1, 3].

Mitigations:

- **Symbolic factoring.** Write $x^2$ as a $\mathrm{sqr}$ primitive, not
  $x \cdot x$. The $\mathrm{sqr}$ node has only one child, so no dependency
  is introduced. IBEX does this for integer powers [8].
- **DAG sharing.** Represent the expression as a true DAG, not a tree, so
  repeated subterms share a single interval attribute [2]. The forward sweep
  is unchanged, but the backward sweep must now gather and intersect
  contributions from multiple parents before recursing. This is sometimes
  called "HC4 on DAG" and is nontrivial to implement correctly [2].
- **Box consistency.** For constraints where the dependency problem is
  severe, use a univariate Newton on a single variable at a time — this is
  *BoxNarrow* and enforces *box consistency*, which is strictly stronger than
  hull consistency for multi-occurrence constraints [9]. See
  [box-consistency.md](box-consistency.md).
- **Monotonic forward–backward (Mohc).** Detect monotonicity of
  subexpressions with respect to a variable, and use that to tighten the
  backward projection [10]. See [mohc.md](mohc.md).
- **Shaving (3B, ACID).** Outer-loop contractors that apply HC4 to slices of
  a variable and discard infeasible slices [11, 12]. See
  [shaving-consistency.md](shaving-consistency.md) and
  [acid-cid.md](acid-cid.md).

### Other pitfalls

- **Infinite intervals.** Backward projection through division, $\log$, or
  extended arithmetic can legitimately produce unbounded intervals [4]. The
  implementation must support $[-\infty, \infty]$ as an ordinary value, not
  a flag.
- **Empty intersection mid-sweep.** Any $[v_i] \leftarrow [v_i] \cap \bigl(\ldots\bigr)$
  can yield $\varnothing$. The implementation must short-circuit and return
  infeasibility immediately, unwinding the DAG cleanly [1].
- **Non-monotone primitives.** $\sin$, $\cos$, $\sqrt{x}$ (the two-branched
  inverse of $\mathrm{sqr}$): their backward projections produce hulls, not
  exact preimages [4, 5]. This is where further refinements (Mohc, 3B)
  pay [10, 11].
- **Multiple roots / discontinuities.** Extended division $[a,b] / [c,d]$
  where $0 \in [c,d]$ yields up to two disjoint intervals [4]. HC4 hulls
  them. A more aggressive contractor would split, at the cost of branching.
- **Floating-point rounding.** Every interval primitive must round outward
  so that the interval after rounding still contains the real-valued
  answer [5]. This is non-negotiable for soundness; the inclusion is lost
  otherwise.

## References

1. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F. (1999).
   *Revising hull and box consistency.* In *Proc. International Conference on
   Logic Programming (ICLP)*, pp. 230–244, MIT Press.
2. Schichl, H. and Neumaier, A. (2005). *Interval analysis on directed
   acyclic graphs for global optimization.* Journal of Global Optimization
   33(4):541–562.
   **Local PDF:** `http://arnold-neumaier.at/ms/dag.pdf`.
3. Collavizza, H., Delobel, F. and Rueher, M. (1999). *Comparing partial
   consistencies.* Reliable Computing 5(3):213–228.
4. Hickey, T., Ju, Q. and van Emden, M. H. (2001). *Interval arithmetic:
   from principles to implementation.* Journal of the ACM 48(5):1038–1068.
5. Moore, R. E., Kearfott, R. B. and Cloud, M. J. (2009). *Introduction to
   Interval Analysis.* SIAM.
6. Neumaier, A. (2004). *Complete search in continuous global optimization
   and constraint satisfaction.* Acta Numerica 13:271–369. Cambridge
   University Press.
   **Local PDF:** `http://arnold-neumaier.at/ms/glopt03.pdf`.
7. Mackworth, A. K. (1977). *Consistency in networks of relations.*
   Artificial Intelligence 8(1):99–118. Introduces AC3.
8. IBEX user manual, *CtcHC4* section.
   http://www.ibex-lib.org/doc/contractor.html
9. Benhamou, F., McAllester, D. and Van Hentenryck, P. (1994).
   *CLP(Intervals) revisited.* In *Proc. International Logic Programming
   Symposium (ILPS)*, pp. 124–138, MIT Press.
10. Araya, I., Trombettoni, G. and Neveu, B. (2010). *Exploiting monotonicity
    in interval constraint propagation.* In *Proc. AAAI 2010*, pp. 9–14.
11. Lhomme, O. (1993). *Consistency techniques for numeric CSPs.* In *Proc.
    IJCAI*, pp. 232–238. Morgan Kaufmann.
12. Trombettoni, G. and Chabert, G. (2007). *Constructive interval
    disjunction.* In *Proc. CP 2007*, LNCS 4741, pp. 635–650, Springer.
13. Chabert, G. and Jaulin, L. (2009). *Contractor programming.* Artificial
    Intelligence 173(11):1079–1100. Puts HC4-Revise in the contractor
    algebra.
14. Messine, F. (1997). *Méthodes d'optimisation globale basées sur
    l'analyse d'intervalle pour la résolution de problèmes avec
    contraintes.* PhD thesis, INP Toulouse.
