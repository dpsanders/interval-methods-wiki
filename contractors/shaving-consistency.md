# 2B, 3B, kB consistency: shaving

*If a thin slice at the boundary is infeasible, shave it off. Recurse.*

## Informal overview

The simplest consistency notion for a continuous CSP is **2B-consistency**:
for every variable $x_i$ and every constraint $c$, the endpoints of
$\mathbf{X}_i$ must not be provably infeasible by the natural-extension
interval evaluation of $c$ [1]. This is essentially what HC4-Revise (for hull
consistency) [2] and BoxNarrow (for box consistency) [3] enforce; both
deliver 2B-consistent boxes.

**3B-consistency**, introduced by Olivier Lhomme in his IJCAI 1993 paper
*Consistency techniques for numeric CSPs* [1], strengthens this by one
recursion level: for every variable $x_i$ and every slice $\mathbf{S}$ near
an endpoint of $\mathbf{X}_i$, the restriction of the CSP to $\mathbf{X}$
with $\mathbf{X}_i := \mathbf{S}$ must still be *2B-consistent*. If no
2B-consistent subbox exists with $x_i \in \mathbf{S}$, then no solution can
have $x_i \in \mathbf{S}$, and $\mathbf{S}$ can be shaved off [1].

**$k$B-consistency** generalises this to $k$ levels: $(k+1)$B-consistency is
enforced by shaving slices such that the residual problem is not
$k$B-consistent [1]. In practice $k = 3$ is the sweet spot; $k = 4$ is
occasionally useful, and higher $k$ is almost never worth the cost [1, 4].

Shaving is a *meta-contractor*: given any contractor $C$ (typically the
HC4-or-BoxNarrow closure), shaving builds a new contractor $\mathrm{shave}(C)$
by probing slices of each variable and checking whether $C$ reduces them to
empty [5]. The technique does not depend on $C$'s internals, so any
contractor in the algebra can serve.

The catch is cost. A single shaving step calls the underlying contractor
$O(n / s)$ times per iteration, where $n$ is the dimension and $s$ the slice
fraction. 3B with HC4 is often $10\times$ to $100\times$ more expensive than
plain HC4 [4], and sometimes unavoidable: for many hard constraints, shaving
is the only way to break through the dependency problem without resorting
to branching [1, 6, §14].

## Detailed treatment

### Formal definitions

Let $C_{2\mathrm{B}}$ denote the 2B-consistency closure operator — i.e.,
running HC4 to a fixed point [2, 7]. Given a box $\mathbf{X}$, a variable
index $i$, and a slice width $s > 0$, define the **left slice** of relative
width $s$ as

$$
\mathrm{SliceL}(\mathbf{X}, i, s) \;:=\; \mathbf{X} \text{ with } \mathbf{X}_i := \bigl[\underline{x_i},\, \underline{x_i} + s \cdot w(\mathbf{X}_i)\bigr],
$$

and symmetrically for the right slice [1].

$\mathbf{X}$ is **3B-consistent** with slice fraction $s$ iff, for every $i$
and every side L or R,

$$
C_{2\mathrm{B}}\bigl(\mathrm{SliceL}(\mathbf{X}, i, s)\bigr) \ne \varnothing
\quad\text{and}\quad
C_{2\mathrm{B}}\bigl(\mathrm{SliceR}(\mathbf{X}, i, s)\bigr) \ne \varnothing.
$$

That is, each extreme slice survives the 2B-closure. If not, the slice is
certifiably infeasible and shavable [1].

Generalising: $\mathbf{X}$ is **$(k+1)$B-consistent** with slice fraction $s$
iff for every slice at every boundary, the residual problem is
$k$B-consistent [1]. This is a finite recursion whose base case is 2B.

$k$B-consistency forms a strict lattice,

$$
2\mathrm{B} \;\subset\; 3\mathrm{B} \;\subset\; 4\mathrm{B} \;\subset\; \cdots \;\subset\; k\mathrm{B} \;\subset\; \cdots \;\subset\; \text{strong consistency (NP-hard in general)}.
$$

Each level strictly refines its predecessor; each level costs a
multiplicative factor more than the previous. Lhomme's 1993 paper [1]
establishes the lattice and shows empirically that 3B is the practical
optimum.

### The shaving algorithm

Pseudocode for shaving a single variable endpoint, closely following the
description in Neumaier [6, §14]:

    procedure ShaveLeft(C, i, X, s, ε):
        # C is a 2B-consistent contractor (e.g. HC4 closure).
        # Returns a subbox of X with X_i tightened from the left.
        loop:
            if w(X_i) < ε: return X
            probe := X with X_i := [lower(X_i), lower(X_i) + s · w(X_i)]
            probe' := C(probe)
            if probe' = ∅:
                X_i := [lower(X_i) + s · w(X_i), upper(X_i)]   # advance lower bound
            else:
                return X
        return X

Shaving the full box runs this for every $(i, \mathrm{endpoint})$ pair and
iterates until no boundary can be further tightened:

    procedure Shave(C, X, s, ε):
        repeat:
            X_old := X
            for i = 1..n:
                X := ShaveLeft(C, i, X, s, ε)
                if X = ∅: return ∅
                X := ShaveRight(C, i, X, s, ε)
                if X = ∅: return ∅
            if X = X_old: break            # reached fixed point
        return X

This is $3\mathrm{B}(C)$ when $C = C_{2\mathrm{B}}$. For $k$B with $k > 3$,
replace the inner $C$ by the recursive shaving closure one level down [1].

### 2B vs 3B vs $k$B: complexity trade-off

Let

- $T_{2\mathrm{B}}$ = cost of one HC4 closure pass (linear in total DAG size
  times queue iterations; empirically small [2, 7]),
- $n$ = number of variables, $m$ = number of constraints,
- $s$ = slice fraction (typically $0.1$; see below),
- $\varepsilon$ = width cutoff.

Shaving one variable endpoint needs at most $O(\log_{1/s}(w/\varepsilon))$
iterations before the slice is thinner than $\varepsilon$ or no contraction
happens. One full 3B pass is therefore

$$
T_{3\mathrm{B}} \;=\; O\!\left(n \cdot \log_{1/s}\!\left(\tfrac{w}{\varepsilon}\right) \cdot T_{2\mathrm{B}}\right).
$$

Iterating 3B to its own fixed point multiplies by another factor, typically
a handful in practice.

$k$B composes multiplicatively:
$$
T_{(k+1)\mathrm{B}} \;=\; O\!\left(n \cdot \log \cdot T_{k\mathrm{B}}\right).
$$

Empirically (from the Neveu and Trombettoni papers on ACID [8, 9]), 3B gives
order-of-magnitude contraction improvements on hard CSPs compared to 2B, at
roughly $10\times$ the cost; 4B adds only a few percent more contraction at
another $10\times$ cost. Above 4, the returns are marginal.

### The shaving-probe size

Choosing $s$ trades coverage against cost:

- Small $s$ (say $0.01$) — the probe is small, so it is often infeasible and
  gets shaved, but many successive slices are needed to make real progress.
- Large $s$ (say $0.5$) — each successful shave trims a lot, but probes
  often survive because the slice is too big to refute.

IBEX defaults to $s = 0.1$ with an option to vary [10]. Neumaier recommends
$s = 0.1$ as a general heuristic ("perhaps try to shave away 10% of the
length of an interval") [6, §14]. ACID (see [acid-cid.md](acid-cid.md))
turns this into an *adaptive* choice [8, 9].

### When shaving is worth it

Shaving pays when constraints have multiple-occurrence variables and the
natural-extension interval evaluation is pessimistic on the full box but
tight on thin slices [1, 11]. Classic case: polynomial systems with repeated
variables, where HC4 stalls but shaving quickly proves slices infeasible.

Shaving does not help — and only costs time — when:

- Constraints are well-separated, so HC4 already gives hull consistency [2].
- The box is already thin; $\varepsilon$ cuts in immediately.
- The feasible set is a continuum touching the box boundary, so no slice is
  provably infeasible.

Branch-and-contract heuristics typically apply 3B only when HC4 has made
insufficient progress in the previous iteration, as a fall-back [8, 10].

### Interaction with the contractor algebra

$\mathrm{shave}_i$ is a contractor in the Chabert–Jaulin sense [5], built as
a higher-order wrapper over an underlying contractor $C$. It preserves
contraction (slices are only removed if infeasible) and correctness (the
removed slices are proved infeasible by $C$, which is already correct). It
is monotone whenever $C$ is monotone, and its fixed point is the
$3\mathrm{B}(C)$-consistent hull of the input box.

In a Julia API,

    shave(C; slice=0.1, eps=1e-8)::Contractor

returns a new contractor. Composing $\mathrm{shave}(\mathrm{hc4}, \mathrm{slice}=0.1)$
with $\mathrm{hc4}$ itself via the $\circ$ combinator yields the 3B-closure
driver used in IBEX's `CtcPropag + Ctc3BCid` stack [10].

## References

1. Lhomme, O. (1993). *Consistency techniques for numeric CSPs.* In *Proc.
   IJCAI*, pp. 232–238. Morgan Kaufmann.
2. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F. (1999).
   *Revising hull and box consistency.* In *Proc. ICLP*, pp. 230–244, MIT
   Press.
3. Benhamou, F., McAllester, D. and Van Hentenryck, P. (1994).
   *CLP(Intervals) revisited.* In *Proc. ILPS*, pp. 124–138, MIT Press.
4. Collavizza, H., Delobel, F. and Rueher, M. (1999). *Comparing partial
   consistencies.* Reliable Computing 5(3):213–228.
5. Chabert, G. and Jaulin, L. (2009). *Contractor programming.* Artificial
   Intelligence 173(11):1079–1100.
6. Neumaier, A. (2004). *Complete search in continuous global optimization
   and constraint satisfaction.* Acta Numerica 13:271–369, §14. Cambridge
   University Press. Describes shaving as "an adaptation of the probing
   technique in mixed integer programming" and suggests the 10% rule.
   **Local PDF:** `http://arnold-neumaier.at/ms/glopt03.pdf`.
7. Granvilliers, L. and Benhamou, F. (2006). *Algorithm 852: RealPaver — an
   interval solver using constraint satisfaction techniques.* ACM TOMS
   32(1):138–156.
8. Neveu, B., Trombettoni, G. and Araya, I. (2015). *Adaptive constructive
   interval disjunction: algorithms and experiments.* Constraints
   20(4):452–467.
9. Trombettoni, G. and Chabert, G. (2007). *Constructive interval
   disjunction.* In *Proc. CP 2007*, LNCS 4741, pp. 635–650, Springer.
10. IBEX user manual, *3BCid* section.
    http://www.ibex-lib.org/doc/contractor.html
11. Bordeaux, L., Hamadi, Y. and Vardi, M. (2007). *An analysis of slow
    convergence in interval propagation.* In *Proc. CP 2007*, LNCS 4741.
