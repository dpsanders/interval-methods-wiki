# Mohc: monotonic HC4

*HC4 augmented with the observation that if a subexpression is monotone in
some variable, you can replace its natural-extension evaluation with the
tightest endpoint-based evaluation, and propagate more information backward.*

## Informal overview

The dependency problem in HC4-Revise is that a variable appearing multiple
times in an expression is treated as multiple independent intervals [1, 2].
This makes the forward interval evaluation wider than the true range, which
means the backward projection contracts less than it could.

**Monotonicity** often lets us escape this trap. If a subexpression $g(x)$ is
monotone non-decreasing in $x$ on $\mathbf{X}$, then the range of $g$ over
$\mathbf{X}$ is exactly $[g(\underline{x}), g(\overline{x})]$ — no dependency
problem at all [3]. Using this exact range (rather than the
natural-extension enclosure) in the forward sweep tightens every downstream
interval, and the backward sweep consequently tightens further [1].

**Mohc** — *Monotonic HC4* — detects monotonicity of subexpressions with
respect to individual variables using (interval) gradient information, and
applies the monotonicity-enhanced forward-and-backward projections at each
node of the expression DAG. It was introduced by Araya, Trombettoni and
Neveu in *Exploiting monotonicity in interval constraint propagation*,
AAAI 2010 [1].

Mohc is a drop-in upgrade of HC4: same DAG structure, same forward/backward
sweep skeleton, but each node uses monotonicity tests and tighter
endpoint-based evaluations when possible [1]. On benchmark CSPs with many
multi-occurrence variables — notably polynomial systems from robotics and
chemistry — Mohc is often $2\times$ to $10\times$ tighter than HC4 at
comparable cost (one extra evaluation of the gradient per node in the worst
case) [1].

## Detailed treatment

### Monotonic forward evaluation

Let $f(x_1, \ldots, x_n)$ be an expression evaluated over a box $\mathbf{X}$.
Suppose we know the sign of $\partial f / \partial x_i$ on $\mathbf{X}$:
definitely non-negative, definitely non-positive, or unknown (contains zero).
Let

$$
\begin{aligned}
\Sigma^{+} &:= \{\,i : \partial f/\partial x_i \ge 0 \text{ on } \mathbf{X}\,\} \quad \text{(monotone non-decreasing in $x_i$)}, \\
\Sigma^{-} &:= \{\,i : \partial f/\partial x_i \le 0 \text{ on } \mathbf{X}\,\} \quad \text{(monotone non-increasing in $x_i$)}, \\
\Sigma^{0} &:= \{\,i : \text{sign unknown}\,\} \qquad\qquad\qquad\qquad \text{(non-monotonic in $x_i$)}.
\end{aligned}
$$

Define thin-substitution evaluations [1, 3]:

$$
\begin{aligned}
f_{\min} &:= f\bigl(\underline{x_i} \text{ for } i \in \Sigma^{+};\; \overline{x_i} \text{ for } i \in \Sigma^{-};\; \mathbf{X}_i \text{ for } i \in \Sigma^{0}\bigr), \\
f_{\max} &:= f\bigl(\overline{x_i} \text{ for } i \in \Sigma^{+};\; \underline{x_i} \text{ for } i \in \Sigma^{-};\; \mathbf{X}_i \text{ for } i \in \Sigma^{0}\bigr),
\end{aligned}
$$

with natural extension on $\Sigma^{0}$. The true range of $f$ over
$\mathbf{X}$ is enclosed by
$[\,\underline{f_{\min}},\, \overline{f_{\max}}\,]$, which is tighter than
the natural-extension $[f](\mathbf{X})$ whenever $\Sigma^{+} \cup \Sigma^{-}$
is non-empty [1, 3].

This is the **monotonic extension** trick, widely used in global
optimisation [3, 4]. Mohc's innovation is to apply it *at every node of the
expression DAG* during the HC4 forward sweep, using cheaply-computed
interval gradient information [1].

### Monotonic backward projection

For the backward sweep, suppose node $w = g(u)$ has monotone gradient
$\partial g / \partial u \ge 0$ on $\mathbf{U}$ (the current interval for
$u$). Then given a tightened $[w]$, we can project backward using

$$
\mathbf{U}' \;:=\; g^{-1}([w]) \cap \mathbf{U},
$$

with the *monotone* inverse, which is exact; no hull approximation is
needed [1]. Even when $g$ has a multi-valued inverse (e.g. $\mathrm{sqr}$),
monotonicity on $\mathbf{U}$ identifies the branch and yields a tighter
$\mathbf{U}'$ [1].

For composite nodes $w = f(u, v)$, if $f$ is monotonic in $u$ on the current
sub-box, the backward projection onto $u$ can be expressed as a solve of a
monotonic univariate equation at the boundary of $[v]$, which is tighter
than the generic $\mathrm{bwd\_op}$ used in HC4 [1].

### Mohc-Revise

The algorithm replaces HC4-Revise [2] as follows:

    procedure MohcRevise(c, X):
        # 0. Determine monotonicity of the expression (cheap pre-pass).
        compute interval gradients at each DAG node, get signs (Σ+, Σ-, Σ0).

        # 1. Forward sweep using monotonic range evaluation.
        for node v in topological order:
            if v is a leaf: [v] := X_ℓ
            elif v is a constant: [v] := [k, k]
            else:
                [v] := monotonic_extension(op, children, gradient_signs)

        # 2. Impose constraint at root.
        [root] := [root] ∩ target_interval(c)
        if [root] = ∅: return ∅

        # 3. Backward sweep using monotonic projection.
        for node v in reverse topological order:
            for each child v_i:
                [v_i] := [v_i] ∩ monotonic_bwd(op, i, [v], children, signs)
                if [v_i] = ∅: return ∅

        # 4. Collect variable intervals.
        ...

Complexity: one extra pass to compute sub-gradient signs, which is a single
interval forward-mode automatic differentiation — $O(|E|)$ — plus the usual
forward and backward sweeps [1, 5]. Memory: one gradient-sign attribute per
$(\text{node}, \text{variable})$ pair; in practice only the signs that
matter for some ancestor node are stored [1].

### OccurrenceGrouping

Araya et al. [1, 6] also introduce a refinement called
**OccurrenceGrouping**. When a variable $x_i$ occurs multiple times in a
subexpression $g$ and $g$ is *separately monotone* on some groups of
occurrences (for example $g(x) = x + x^2$ with $x \ge 0$ gives two
monotone-increasing occurrences), one can group the occurrences into
"monotonic blocks" and evaluate each block at its appropriate endpoint. This
further tightens the forward evaluation.

OccurrenceGrouping is presented in Araya, Trombettoni and Neveu, *A
contractor based on convex interval Taylor*, CPAIOR 2012 [6], and in the
2010 Mohc paper [1] as a refinement. It is a useful option but optional; a
minimal Mohc implementation omits it.

### Mohc-Newton: monotonicity-enhanced univariate Newton

The same monotonicity idea tightens the univariate Newton step that
BoxNarrow uses [7, 8]. If $c(x_i)$ (with other variables frozen to their
intervals) is monotone in $x_i$ on $\mathbf{X}_i$, then:

- the interval evaluation $[c](\mathbf{X}_i)$ reduces to a thin interval at
  the appropriate endpoint,
- the interval derivative $[c'](\mathbf{X}_i)$ has a known sign,
- the Newton step is *exact* (up to rounding) rather than interval-valued.

This is Mohc-BoxNarrow, combining the two improvements [1]. In IBEX it is
the contractor `CtcMohc` [9].

### Contractor-algebra status

Mohc is a contractor for the set of solutions of the constraint, in the
Chabert–Jaulin sense [10]. The contraction and correctness axioms are
preserved: nothing feasible is lost because monotonic extension is a valid
over-approximation bracket of the true range, and all the extra tightening
happens by exact arithmetic on the monotone branches [1]. It is monotone and
thin-preserving. Idempotence is not guaranteed — iteration can still
tighten [1].

In the algebra, Mohc composes cleanly with HC4, BoxNarrow, Newton and
shaving. A typical propagator stack is

$$
\mathrm{CtcMohc} \circ \mathrm{CtcHC4} \circ \mathrm{CtcBoxNarrow} \circ \mathrm{Ctc3BCid} \circ \mathrm{CtcNewton},
$$

with each stage catching patterns that the others miss [9]. The ordering is
heuristic; empirical tuning on benchmark suites (COCONUT [11]) is the usual
way to decide.

### Practical pitfalls

- **Gradient sign information must be cheap.** Computing a full interval
  Jacobian at every HC4-Revise call is not viable. Either cache sign
  information across revisions (invalidating on variable tightening), or
  compute sub-gradients lazily per-constraint. IBEX caches them [1, 9]. The
  DAG-based interval derivative framework of Schichl and Neumaier [5] shows
  how to compute these efficiently.

- **Floating-point signs.** An interval derivative that straddles zero by
  $\varepsilon$ is "unknown" in Mohc's sense, even though it may be monotone
  in reality [1]. This is a soundness-preserving pessimism; the main cost
  is a missed tightening opportunity, not a wrong answer.

- **Backward projection with non-monotone ops.** When the gradient sign is
  unknown for an intermediate node, Mohc falls back to plain HC4 behaviour
  for that node [1]. The improvement is opportunistic.

- **Interaction with shaving.** 3B with Mohc as the inner contractor
  (Mohc-3B) is often the best single propagator for hard polynomial
  systems [1, 12]; but the cost is high and should be deployed selectively.

## References

1. Araya, I., Trombettoni, G. and Neveu, B. (2010). *Exploiting monotonicity
   in interval constraint propagation.* In *Proc. AAAI 2010*, pp. 9–14.
2. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F. (1999).
   *Revising hull and box consistency.* In *Proc. ICLP*, pp. 230–244, MIT
   Press.
3. Hansen, E. and Walster, G. W. (2004). *Global Optimization Using Interval
   Analysis*, 2nd edn. Marcel Dekker. Chapter on monotonicity tests.
4. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous Problems.*
   Kluwer Academic. §5 discusses monotonicity-based range enclosure.
5. Schichl, H. and Neumaier, A. (2005). *Interval analysis on directed
   acyclic graphs for global optimization.* J. Global Optimization
   33(4):541–562.
   **Local PDF:** `http://arnold-neumaier.at/ms/dag.pdf`.
6. Araya, I., Trombettoni, G. and Neveu, B. (2012). *A contractor based on
   convex interval Taylor.* In *Proc. CPAIOR 2012*, LNCS 7298, pp. 1–16,
   Springer.
7. Benhamou, F., McAllester, D. and Van Hentenryck, P. (1994).
   *CLP(Intervals) revisited.* In *Proc. ILPS*, pp. 124–138, MIT Press.
8. Van Hentenryck, P., Michel, L. and Deville, Y. (1997). *Numerica: A
   Modeling Language for Global Optimization.* MIT Press.
9. IBEX user manual, *CtcMohc* section.
   http://www.ibex-lib.org/doc/contractor.html
10. Chabert, G. and Jaulin, L. (2009). *Contractor programming.* Artificial
    Intelligence 173(11):1079–1100. Framework in which Mohc is a specific
    contractor.
11. Shcherbina, O. et al. (2003). *Benchmarking global optimization and
    constraint satisfaction codes.* In *Global Optimization and Constraint
    Satisfaction*, LNCS 2861, pp. 211–222, Springer. The COCONUT benchmark
    library.
12. Araya, I. and Neveu, B. (2018). *lsmear: a variable selection strategy
    for interval branch and bound solvers.* J. Global Optimization
    71(3):483–500.
13. Neumaier, A. (2004). *Complete search in continuous global optimization
    and constraint satisfaction.* Acta Numerica 13:271–369, §14. Cambridge
    University Press.
    **Local PDF:** `http://arnold-neumaier.at/ms/glopt03.pdf`.
