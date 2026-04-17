# ACID and CID: constructive interval disjunction

*Probe a variable by splitting it into disjoint sub-intervals, contract each,
take the hull. Pick the probe variable adaptively based on past success.*

## Informal overview

Shaving (3B-consistency) works by probing a *boundary* slice and shaving it
off if infeasible [1]. **Constructive interval disjunction** — CID,
introduced by Trombettoni and Chabert in *Constructive interval disjunction*,
CP 2007 [2] — generalises this: pick a variable $x_i$, split its interval
into $k$ consecutive sub-intervals, contract the whole box with each
sub-interval substituted in, and take the hull of the contracted results. No
slice is "discarded" by being at the boundary: every piece contributes to
the final hull [2].

CID is strictly stronger than 3B for most CSPs because it looks at the
*interior* of the variable's range, not just the boundary [2]. If an
interior slice is infeasible, its contracted result is empty and contributes
nothing to the hull; if a boundary slice is infeasible, same. But a boundary
slice that is *barely* feasible still survives 3B while an interior slice
that is infeasible is detected by CID.

**ACID** — *Adaptive CID* — addresses CID's main weakness, which is cost:
choosing which variable to probe and how finely to slice it is expensive to
tune by hand. ACID, introduced by Neveu, Trombettoni and Araya in a
conference paper *Improving the adaptive use of CID in branch-and-bound
interval solvers* and in the longer journal version *Adaptive constructive
interval disjunction: algorithms and experiments* (Constraints 2015) [3],
keeps running statistics on how much each variable has been contracted by
past CID probing, and probes only the top few. The adaptive choice is reset
per node of the branch-and-bound tree so the solver learns which variables
are currently most informative [3].

For a Julia API the key design insight is that CID is yet another contractor
combinator: given any contractor $C$ and a probing strategy $P$,
$\mathrm{cid}(C, P)$ returns a contractor [4].

## Detailed treatment

### CID, formally

Let $C$ be a contractor and $\mathbf{X}$ a box. For a variable index $i$ and
a partition count $k$, define the $k$ equal-width sub-intervals [2]:

$$
\begin{aligned}
\mathbf{X}_i &= [\underline{x_i}, \overline{x_i}], \\
\Delta &:= \frac{\overline{x_i} - \underline{x_i}}{k}, \\
\mathbf{S}_j &:= [\underline{x_i} + (j-1)\Delta,\; \underline{x_i} + j\Delta], \qquad j = 1, \ldots, k.
\end{aligned}
$$

Define the **CID contractor** for $(C, i, k)$ [2, 4]:

$$
\mathrm{CID}(C, i, k)(\mathbf{X}) \;:=\; \bigsqcup_{j=1}^{k} C\bigl(\mathbf{X}\text{ with } \mathbf{X}_i := \mathbf{S}_j\bigr),
$$

where $\sqcup$ is the box hull. That is: contract the box with each slice of
$x_i$ in turn, then hull-union the results.

Contraction: each $C(\mathbf{X}\text{ with } \mathbf{X}_i := \mathbf{S}_j) \subseteq \mathbf{X}$,
so the hull is $\subseteq \mathbf{X}$. Correctness: every feasible point of
$\mathbf{X}$ has $x_i$ in exactly one $\mathbf{S}_j$, so it is contained in
the corresponding contracted sub-box, hence in the hull [2]. Both axioms
hold automatically.

CID is monotone if $C$ is, and non-idempotent in general [2, 4].

### CID vs 3B

3B shaves only boundary slices [1]; CID processes *every* slice [2]. For a
variable split into $k = 3$ pieces (one left-boundary, one interior, one
right-boundary):

- 3B can shave the boundary slices if infeasible, but leaves the interior
  untouched.
- CID can drop the interior slice if infeasible (reducing the hull to the
  two survivors) *and* the boundary slices similarly.

On a constraint whose feasible set is non-convex in $x_i$ — e.g. two
disjoint intervals in a polynomial — 3B does nothing while CID cleanly
splits the hull. Of course, a box-hull of two disjoint pieces still contains
the gap; the true benefit is recursive: after CID has tightened other
variables, the next round of CID on $x_i$ will see a narrower hull [2].

### CID as a contractor combinator

Pseudocode:

    procedure CID(C, i, k, X):
        Δ := (upper(X_i) - lower(X_i)) / k
        H := ∅                        # running hull
        for j = 1..k:
            lo := lower(X_i) + (j-1)·Δ
            hi := lower(X_i) + j·Δ
            Xj := X with X_i := [lo, hi]
            Xj' := C(Xj)
            if Xj' ≠ ∅:
                H := H ⊔ Xj'
        return H

Cost: $k$ calls to $C$. A typical choice is $k = 3$ (the "3-CID"
pre-processor in IBEX [5]), sometimes $k = 2$ (2-CID, a branch pre-processor)
for speed.

Full-box CID iterates over every variable [2]:

    procedure CID_all(C, k, X):
        repeat:
            X_old := X
            for i = 1..n:
                X := CID(C, i, k, X)
                if X = ∅: return ∅
            if X = X_old: break
        return X

### ACID: adaptive choice of probe variable

ACID observes that (i) running CID on every variable in every node is
wasteful, and (ii) the *useful* variables change as the search descends [3].
ACID maintains a running score $g_i$ for each variable $i$, measuring how
much CID on $x_i$ has tightened the box in recent calls, and probes only the
top few.

The scoring heuristic follows Neveu–Trombettoni–Araya (2015) [3]:

- **Tightening gain.** $g_i := \log\bigl(w(\mathbf{X}) / w(\mathrm{CID}(C, i, k, \mathbf{X}))\bigr)$
  accumulated over a sliding window of recent applications; large gain means
  CID on $x_i$ recently paid off.
- **Budget.** Run CID only on the $n_{\mathrm{acid}}$ top-scoring variables
  per node, where $n_{\mathrm{acid}}$ is itself adaptive — start high
  (exploration), decrease if gains plateau, increase if gains jump.
- **Reset.** On a new branching decision, either keep the scores (slow
  adaptation) or reset them (fast adaptation, more exploration). ACID
  defaults to keeping them with exponential decay.

Pseudocode:

    procedure ACID(C, k, X, g, n_acid):
        # g is the running gain table.
        order := indices 1..n sorted by g_i descending
        for i in order[1..n_acid]:
            X_old := X
            X := CID(C, i, k, X)
            if X = ∅: return ∅
            update g_i with w(X_old)/w(X)
        adjust n_acid based on recent gains
        return X

IBEX implements ACID as `CtcAcid` [5]; it is one of the most-used contractors
in the COCONUT benchmark driver [6].

### Choosing $k$ and the probe width

- $k = 2$: equivalent to one step of variable bisection, followed by
  propagation on each half and hull. Cheap; often the default pre-branching
  step in branch-and-bound [2].
- $k = 3$: the standard CID (left-slice, middle, right-slice) [2].
- $k \ge 10$: fine probing; rarely pays, but on polynomials with many roots
  can pull out disjoint feasible components [2, 7].

An alternative to a regular partition is **varCID**: choose slice widths
adaptively so that the first few slices are narrow (catching the "almost
infeasible at boundary" case) and the middle is wider [3]. Empirically the
uniform $k = 3$ is the best default.

### Interaction with other contractors

ACID + HC4 is the standard IBEX "default pre-processor" [5]. Typical
ordering:

$$
\mathrm{HC4} \to \mathrm{ACID}(\mathrm{HC4}) \to \mathrm{Mohc} \to \mathrm{BoxNarrow} \to \mathrm{Newton} \to 3\mathrm{BCID} \to \text{repeat}.
$$

CID is particularly synergistic with Mohc [8]: CID breaks a wide variable
into monotonic sub-slices, which Mohc can then exploit for much tighter
endpoint-based evaluation.

### Contractor-algebra status

$\mathrm{CID}(C, i, k)$ is a contractor when $C$ is, by construction [2, 4].
The $\sqcup$ operation is the union combinator from the Chabert–Jaulin
algebra [4], so CID is essentially the union of $k$ "restriction"
contractors:

$$
\mathrm{CID}(C, i, k)(\mathbf{X}) \;=\; \bigsqcup_{j} C \big|_{\mathbf{X}_i := \mathbf{S}_j}(\mathbf{X}),
$$

which slots into the contractor algebra directly [4]. ACID is then a
*stateful strategy* layered on top — it picks which CIDs to evaluate — and
is best expressed in a Julia API as a contractor whose state is mutated
across calls (or threaded explicitly through a caller-provided state object
for determinism / reproducibility).

### Pitfalls

- **Budget control.** Both CID and ACID can explode the per-node cost if
  applied naively. Always cap the number of probing variables and the slice
  count; always measure gain [3].
- **Hull blow-up on disjoint feasible.** CID's output is a *hull*, so
  genuinely disjoint feasible regions merge back into one interval [2]. The
  information is not lost (the solver will split later), but interpreting
  the result as a tight enclosure is misleading.
- **Determinism.** ACID's scores depend on evaluation history, so the same
  problem can give different outputs with different solver orderings [3].
  For reproducibility, pin the initial gain table and the decay rate.

## References

1. Lhomme, O. (1993). *Consistency techniques for numeric CSPs.* In *Proc.
   IJCAI*, pp. 232–238. Morgan Kaufmann.
2. Trombettoni, G. and Chabert, G. (2007). *Constructive interval
   disjunction.* In *Proc. CP 2007*, LNCS 4741, pp. 635–650, Springer.
   https://doi.org/10.1007/978-3-540-74970-7_45
3. Neveu, B., Trombettoni, G. and Araya, I. (2015). *Adaptive constructive
   interval disjunction: algorithms and experiments.* Constraints
   20(4):452–467. https://doi.org/10.1007/s10601-015-9180-3
4. Chabert, G. and Jaulin, L. (2009). *Contractor programming.* Artificial
   Intelligence 173(11):1079–1100. Framework for expressing CID as a
   compositional contractor.
5. IBEX user manual, *CtcAcid / Ctc3BCid* section.
   http://www.ibex-lib.org/doc/contractor.html
6. Shcherbina, O. et al. (2003). *Benchmarking global optimization and
   constraint satisfaction codes.* In *Global Optimization and Constraint
   Satisfaction*, LNCS 2861, pp. 211–222, Springer. The COCONUT benchmark
   set used for tuning ACID defaults.
7. Neveu, B., Araya, I. and Trombettoni, G. (2012). *Exploiting common
   subexpressions in numerical CSPs.* In *Proc. CP 2012*, LNCS 7514,
   pp. 342–357, Springer. Interaction between CID and symbolic factoring.
8. Araya, I., Trombettoni, G. and Neveu, B. (2010). *Exploiting monotonicity
   in interval constraint propagation.* In *Proc. AAAI 2010*, pp. 9–14.
9. Neumaier, A. (2004). *Complete search in continuous global optimization
   and constraint satisfaction.* Acta Numerica 13:271–369, §14. Cambridge
   University Press.
   **Local PDF:** `http://arnold-neumaier.at/ms/glopt03.pdf`.
