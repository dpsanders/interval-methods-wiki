# Contractor algebra: semantics and composition

*Chabert and Jaulin's framework for treating interval constraint propagation as
an algebra of operators on boxes.*

## Informal overview

In classical constraint propagation, an algorithm such as HC4 reads a numerical
constraint (say, $x^2 + y^2 = 1$), looks at a current box
$\mathbf{X} \times \mathbf{Y}$, and returns a smaller box that still contains
every feasible point of the constraint inside the original [1]. That is the
*action* of constraint propagation.

The contractor framework, introduced by Gilles Chabert and Luc Jaulin in their
2009 paper *Contractor programming* [1], is the observation that this action is
the primary object — not the algorithm that produces it. A **contractor** is
any function

$$
C : \mathbb{IR}^n \to \mathbb{IR}^n
$$

that takes a box to a sub-box without losing any feasible point [1]. The
algorithm is just one way to build one; the *contractor* is the thing that
composes, unions, intersects, and iterates with other contractors exactly the
way real numbers add, multiply, and compose. Once you treat them that way, a
user can assemble sophisticated propagators the same way one assembles
arithmetic expressions. This is the payoff: the user writes
$C = C_1 \circ (C_2 \cup C_3)$ and *means it*, both as a mathematical
specification (what set of points survives) and as executable code (what the
machine will do to a box) [1].

For a Julia implementation, the lesson is that the library's public surface
should expose contractors as first-class values with a small, uniform set of
combinators — not as one hard-coded propagation loop buried inside a solver.
Algorithms like HC4 [2], BoxNarrow [3], Newton [4], 3B [5], Mohc [6], and
ACID [7] then all become *constructors* of contractors, and they interoperate
because every one returns an object of the same algebraic type.

## Detailed treatment

### The feasible set and the admissibility axioms

Let $S \subseteq \mathbb{R}^n$ be a set of interest — typically the solution
set of a numerical CSP such as
$\{\,\mathbf{x} \in \mathbb{R}^n : f_i(\mathbf{x}) = 0,\; g_j(\mathbf{x}) \le 0,\; \forall i, j\,\}$.
A contractor *for $S$* is a mapping

$$
C : \mathbb{IR}^n \to \mathbb{IR}^n
$$

on the lattice of $n$-dimensional boxes that satisfies two axioms. Chabert and
Jaulin [1] call these **contraction** and **correctness**:

1. **Contraction (reductivity).** For every box $\mathbf{X}$,
   $$
   C(\mathbf{X}) \subseteq \mathbf{X}.
   $$
   The operator only removes points; it never enlarges the box.

2. **Correctness (completeness w.r.t. $S$).** For every box $\mathbf{X}$,
   $$
   C(\mathbf{X}) \cap S \;=\; \mathbf{X} \cap S.
   $$
   No feasible point of $S$ inside $\mathbf{X}$ is discarded. Equivalently,
   $\mathbf{X} \cap S \subseteq C(\mathbf{X})$.

Together these two axioms are what make contractors *safe*: iterating one can
only shrink the current enclosure of $\mathbf{X} \cap S$, but whatever it
discards was definitely not in $S$ [1].

A contractor is not required to be **idempotent** ($C \circ C = C$),
**monotone** ($\mathbf{X} \subseteq \mathbf{Y} \Rightarrow C(\mathbf{X}) \subseteq C(\mathbf{Y})$),
or **continuous** in the Hausdorff sense — but in practice most useful
contractors are monotone, and the fixed-point iteration only makes sense when
contraction is combined with some form of termination criterion [1].
Idempotent contractors are special and correspond to *consistency operators*
in the CSP literature (2B-, 3B-, box-consistency enforcers) [5, 8].

### Pointwise lattice structure

The set of contractors for a fixed $S$ inherits a lattice structure pointwise
from the inclusion order on $\mathbb{IR}^n$ [1]:

- $C_1 \sqsubseteq C_2$ iff $C_1(\mathbf{X}) \subseteq C_2(\mathbf{X})$ for
  every $\mathbf{X}$. This means $C_1$ is **stronger** (more contracting) than
  $C_2$.

- The **minimum** (tightest) contractor that still satisfies the axioms is the
  *optimal* contractor $C_S^{\mathrm{opt}}$ defined by
  $$
  C_S^{\mathrm{opt}}(\mathbf{X}) \;=\; \square\,(\mathbf{X} \cap S),
  $$
  where $\square$ denotes the interval hull of $\mathbf{X} \cap S$. This is
  the tightest possible safe response; every other contractor for $S$ is above
  it in the order [1].

- The **maximum** contractor is the identity $C_{\mathrm{id}}(\mathbf{X}) = \mathbf{X}$,
  which trivially satisfies both axioms but contracts nothing.

### The algebra of contractors

Given two contractors $C_1, C_2$ for $S_1, S_2$ respectively (and often
$S = S_1 = S_2$), Chabert–Jaulin define four operations that are the "syntax"
of contractor programming [1]:

- **Intersection.**
  $$
  (C_1 \cap C_2)(\mathbf{X}) \;:=\; C_1(\mathbf{X}) \cap C_2(\mathbf{X}).
  $$
  Safe for $S_1 \cap S_2$ when the two component contractors are safe for
  $S_1$ and $S_2$. Useful for combining orthogonal propagators (e.g. an HC4
  for one constraint and a Newton contractor for another).

- **Union.**
  $$
  (C_1 \cup C_2)(\mathbf{X}) \;:=\; \square\bigl(C_1(\mathbf{X}) \cup C_2(\mathbf{X})\bigr).
  $$
  Safe for $S_1 \cup S_2$. This is the way to express disjunctive information
  ("either this inequality or that inequality holds") — the hull of the union
  of two contracted boxes.

- **Composition.**
  $$
  (C_1 \circ C_2)(\mathbf{X}) \;:=\; C_1\bigl(C_2(\mathbf{X})\bigr).
  $$
  If both components are safe for $S$, so is the composition; and it is at
  least as strong as either factor. Composition is *not* commutative in
  general.

- **Restriction.**
  $$
  (C \mid \mathbf{Y})(\mathbf{X}) \;:=\; C(\mathbf{X}) \cap \mathbf{Y},
  $$
  or, equivalently, apply $C$ only when $\mathbf{X} \subseteq \mathbf{Y}$.
  This is the logical "apply this contractor only in such and such region"
  switch, and is what lets one build contractors for sets defined by case
  analysis.

Each operation preserves the two admissibility axioms when given safe
inputs [1]. That closure under the algebra is what makes the framework useful
as a programming model: the user can build arbitrarily complex contractors
from simple ones without ever having to re-check correctness.

### The fixed-point operator $C^\ast$

Given a contractor $C$, its **fixed-point closure** is

$$
C^{\ast}(\mathbf{X}) \;:=\; \lim_{k \to \infty} C^{k}(\mathbf{X})
$$

where the limit is in the Hausdorff distance on boxes [1]. Because $C$ is
contracting ($C(\mathbf{X}) \subseteq \mathbf{X}$) and boxes form a complete
lattice under inclusion, the iterates form a nested decreasing sequence and
the limit exists; moreover the limit is a fixed point of $C$. Chabert–Jaulin
take this as a derived operator: $C^{\ast}$ is itself a contractor for $S$
whenever $C$ is [1].

In practice $C^\ast$ is implemented with a stopping criterion: either absolute
(the diameter has stopped shrinking by more than $\varepsilon$) or relative
(the ratio of successive diameters exceeds some threshold) [9, §14].
Idempotent contractors (e.g., HC4 run to a fixed point on one constraint) are
their own $C^\ast$. For non-idempotent contractors the iteration typically
matters, especially with **combined** contractors: applying $C_1 \circ C_2$
once is weaker than iterating $(C_1 \circ C_2)^{\ast}$ [1].

A useful invariant is
$$
(C_1 \cap C_2)^{\ast} \;=\; (C_1^{\ast} \circ C_2^{\ast})^{\ast},
$$
i.e., fixed-pointing commutes with intersection in the sense that it suffices
to fixpoint each component before fixpointing the composition [1]. This is
the theoretical justification for the AC3-style constraint propagation queue
used in HC4 implementations [10].

### Qualitative properties

Chabert–Jaulin tag contractors with qualitative attributes so that
higher-level algorithms (branch-and-contract, SIVIA, inversion) can reason
about them [1, 11]:

- **Convergent.** $w(\mathbf{X}_k) \to 0$ whenever $\bigcap_k \mathbf{X}_k$ is
  a single feasible point, where $w$ is the diameter. This is what you need
  for a contractor to be useful as a solver driver — it must eventually
  identify isolated solutions.

- **Thin-preserving.** $C(\{x\}) = \{x\}$ if $x \in S$, and $C(\{x\}) = \varnothing$
  otherwise. Thin-preservation is necessary for the contractor to be of any
  use on degenerate boxes.

- **Monotone.** $\mathbf{X} \subseteq \mathbf{Y} \Rightarrow C(\mathbf{X}) \subseteq C(\mathbf{Y})$.
  Almost every practical contractor is monotone; the property is needed when
  proving convergence of branch-and-contract.

- **Idempotent.** $C \circ C = C$. The "consistency enforcer" end of the
  spectrum.

Not every combination is achievable simultaneously: idempotent plus minimal
is the consistency operator for $S$, which is rarely computable in closed
form. Most real algorithms (HC4, Newton) give up idempotence for
tractability [1, 2].

### Why this matters for a Julia API

- **One abstract type.** `AbstractContractor` with a single method
  `contract(C, X)::IntervalBox`. Everything else is built on that.

- **Combinators as overloaded operators.** $\circ$, $\cup$, $\cap$, and a
  restriction operator fall out naturally; they return wrapper contractors
  that implement `contract` by delegating.

- **Separator = pair of contractors.** A separator is $(C_{\mathrm{in}}, C_{\mathrm{out}})$
  where $C_{\mathrm{in}}$ contracts w.r.t. the interior of $S$ and
  $C_{\mathrm{out}}$ w.r.t. its complement [11]. Set-inversion algorithms
  (SIVIA) need both. The algebra extends unchanged.

- **Fixed point as a higher-order combinator.** `fixpoint(C; atol, rtol)`
  wraps any contractor in a loop to its quasi-fixed-point. Do not hard-code
  iteration inside the individual contractors; expose it as a *decorator* [1].

- **Free choice of box representation.** The algebra is oblivious to whether
  boxes are stored as `Vector{Interval}`, `SVector{N,Interval}`, tagged union
  types, etc. — it only needs subset and hull.

## References

1. Chabert, G. and Jaulin, L. (2009). *Contractor programming.* Artificial
   Intelligence 173(11):1079–1100.
   https://doi.org/10.1016/j.artint.2009.03.002
2. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F. (1999).
   *Revising hull and box consistency.* In *Proc. International Conference on
   Logic Programming (ICLP)*, pp. 230–244, MIT Press.
3. Benhamou, F., McAllester, D. and Van Hentenryck, P. (1994).
   *CLP(Intervals) revisited.* In *Proc. International Logic Programming
   Symposium (ILPS)*, pp. 124–138, MIT Press.
4. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous Problems.*
   Kluwer Academic. Interval Newton as a contractor.
5. Lhomme, O. (1993). *Consistency techniques for numeric CSPs.* In *Proc.
   IJCAI*, pp. 232–238. Morgan Kaufmann.
6. Araya, I., Trombettoni, G. and Neveu, B. (2010). *Exploiting monotonicity
   in interval constraint propagation.* In *Proc. AAAI 2010*, pp. 9–14.
7. Neveu, B., Trombettoni, G. and Araya, I. (2015). *Adaptive constructive
   interval disjunction: algorithms and experiments.* Constraints
   20(4):452–467.
8. Collavizza, H., Delobel, F. and Rueher, M. (1999). *Comparing partial
   consistencies.* Reliable Computing 5(3):213–228.
9. Neumaier, A. (2004). *Complete search in continuous global optimization
   and constraint satisfaction.* Acta Numerica 13:271–369, §14 "Constraint
   propagation". Cambridge University Press.
   **Local PDF:** `http://arnold-neumaier.at/ms/glopt03.pdf`.
10. Mackworth, A. K. (1977). *Consistency in networks of relations.*
    Artificial Intelligence 8(1):99–118. Introduces AC3.
11. Jaulin, L., Kieffer, M., Didrit, O. and Walter, E. (2001). *Applied
    Interval Analysis.* Springer. Chapter on set-inversion / SIVIA is the
    precursor of the contractor idea.
12. Chabert, G. (2007). *Techniques d'intervalles pour la résolution de
    systèmes d'équations.* PhD thesis, Université de Nice-Sophia-Antipolis.
    The foundational thesis that led to the contractor abstraction.
13. IBEX user manual, *Contractor programming* section.
    http://www.ibex-lib.org/doc/contractor.html
