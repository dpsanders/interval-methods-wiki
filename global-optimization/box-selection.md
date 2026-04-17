# Box selection strategies

## Informal overview

Every branch-and-bound step asks two questions: *which* live box to
pop next (selection), and *which* coordinate of that box to bisect
(subdivision). Both choices have large effects on the total number of
boxes produced, and both have been studied exhaustively since the
1970s [1, 2, 3]. For selection, the three classic options are:
*oldest first* (FIFO, breadth-first), *best lower bound first*
(priority queue keyed on $\inf F(\mathbf{X})$ — the Moore–Skelboe
default [1]), and *largest width first* (depth-first-ish).
Best-lower-bound is optimal in the sense that it never pops a box
whose $\underline{F} > \overline{f}$, but it needs a heap and has
worst-case memory $O(\#\text{generated})$;
largest-width is simpler and memory-lighter. For subdivision, Moore's
default is "widest coordinate" ($\operatorname{argmax}_i
\operatorname{diam}(X_i)$) [1]; Ratz (1992) [4] showed that splitting
the coordinate maximising $\operatorname{diam}(G_i(\mathbf{X})) \cdot
\operatorname{diam}(X_i)$ (the coordinate that contributes most to
the inclusion-form overestimation) is substantially better on smooth
problems — this is "Rule C" or "Ratz's rule" and is now the default
in most serious implementations [5]. Csendes–Pintér (1993) [6] and
Csendes (2001) [7] give empirical comparisons showing Rule C beats
widest-coordinate by factors of 2–5 on standard test suites.

## Detailed treatment

### Selection rules

Let $L$ be the list of live boxes.

- **FIFO / oldest-first.** Pop the least-recently-added box.
  Equivalent to breadth-first search. Memory grows linearly with tree
  size. Advantage: deterministic, cache-friendly. Disadvantage:
  $\overline{f}$-based pruning is weaker because the best-lb
  candidate often sits at the head of the queue.

- **LIFO / newest-first.** Pop the most-recently-added. Depth-first.
  Memory stays small (logarithmic on balanced trees). Disadvantage:
  can spend all its time in one region while a better-lb box is
  ignored.

- **Best lower bound (priority queue).** Pop $\operatorname{argmin}_{
  \mathbf{X}} \inf F(\mathbf{X})$. This is Moore–Skelboe's
  definition [1]. Guarantees that any box popped passes the
  $\underline{F} \leq \overline{f}$ test at the time of popping
  (assuming $\overline{f}$ monotone non-increasing), so no "wasted"
  expansion. Memory: heap of all live boxes.

- **Largest width first.** Pop the box with maximum $\max_i
  \operatorname{diam}(X_i)$. Heuristic; not rigorous in the same
  sense but cheap. Performs poorly when an early bad $\overline{f}$
  keeps too many narrow boxes alive.

- **Weighted / combined.** Csendes–Pintér (1993) [6] and
  Ratz–Csendes (1995) [5] consider mixtures, e.g. $\text{score} =
  \inf F(\mathbf{X}) + \alpha \cdot (-\operatorname{diam}
  \mathbf{X})$, which lets the tuner trade off lb-pruning and
  width-reduction.

Best-lower-bound is the consensus choice for rigorous interval
optimisation [2, 3, 5].

### Subdivision rules

Given that $\mathbf{X}$ has been selected, choose coordinate $i^*$
to bisect.

**Rule A (Moore, 1976)** — widest coordinate [1]:

$$
i^* = \operatorname{argmax}_i \operatorname{diam}(X_i).
$$

Simple. Misses the point on problems where the objective's
overestimation is dominated by one coordinate regardless of width.

**Rule B (Hansen, 1980)** — max contribution to mean-value
overestimation [8]:

$$
i^* = \operatorname{argmax}_i \operatorname{diam}(G_i(\mathbf{X})) \cdot \operatorname{diam}(X_i).
$$

Uses the gradient's interval width as a proxy for how much
overestimation a coordinate introduces. Improves on Rule A
significantly.

**Rule C (Ratz, 1992)** — "smear" rule [4]:

$$
i^* = \operatorname{argmax}_i \max(|\inf G_i(\mathbf{X})|, |\sup G_i(\mathbf{X})|) \cdot \operatorname{diam}(X_i).
$$

Ratz showed this is optimal under a mean-value-form analysis: it
minimises the expected overestimation of the children's inclusion
forms. Rule C is the default in GlobSol [9], IBEX (as `LargestFirst`
with gradient weighting), and JuliaIntervals's
IntervalOptimisation.jl.

**Rule D (Kearfott, constrained smear)** — for constrained problems,
weight by the Jacobian $\mathbf{J}$ of the Fritz John system instead
of just $\nabla f$ [2, 10].
See `constrained.md`.

**Rule E (Csendes, 2001)** — bisect the coordinate that maximises
reduction of $\operatorname{diam}(F(\mathbf{X}))$ predicted from a
mean-value bound [7]. Requires two trial evaluations per coordinate;
more expensive but sometimes beats Rule C on polynomials with severe
dependency.

### Ratz–Csendes (1995) comparison

Ratz and Csendes [5] compared Rules A, B, C on a test suite
including Griewank, Levy No. 3 and 5, Branin, Goldstein–Price,
Shekel, and Six-hump camel, measuring box counts to a fixed tolerance.
Rule C won on all but one problem (Branin, where A and C tied), by
factors ranging from 1.3× to 4.5×. Rule A was always worst.

Csendes (2001) [7] extended the comparison to dimensions 5–20 and
confirmed Rule C's dominance scales with $n$.

### Interaction with Hansen's pipeline

Hansen's non-convexity and monotonicity tests (see `hansen.md`) pin
or eliminate coordinates *before* subdivision [8]. Consequently,
Rule C is applied only to the remaining "free" coordinates; the
pinned ones are already collapsed.

### Interaction with the cluster problem

Bad selection rules amplify the cluster problem [11, 12]. If "largest
width" selects narrow boxes near a minimiser last, the algorithm
wastes time on already-converged clusters. Best-lower-bound avoids
this because the cluster's $\underline{F}$ values are all close to
$\overline{f}$ and get popped only when they can still improve
something. See `../cluster-problem/overview.md`.

### Memory vs. runtime tradeoff

Best-lower-bound keeps $O(\text{live})$ boxes; for hard
20-D problems that can be gigabytes. When memory is tight, Kearfott
(1996, §5.8) [2] suggests hybrid: DFS until a budget of live boxes is
reached, then switch to best-lower-bound. IBEX uses this under the
`LargestFirst` default.

### Implementation in the user's code

The user's `moore_skelboe_krawczyk` uses

- selection: best lower bound (`DataStructures.BinaryHeap` keyed on
  $\underline{F}$);
- subdivision: Rule A ($\operatorname{argmax}(\operatorname{diam}.(
  \mathbf{X}))$).

Upgrading to Rule C would require the gradient enclosure
$\mathbf{G}(\mathbf{X})$ at subdivision time; since Krawczyk already
computes it, the upgrade is free and should measurably reduce box
count on Rosenbrock and extended Rosenbrock.

### Sharp edges

- **Ties in Rule C.** When two coordinates have equal smear, break
  the tie by larger $\operatorname{diam}(X_i)$ (Ratz's convention
  [4]). Arbitrary but deterministic.

- **Near-zero gradient.** Inside a verified unique-minimum box,
  $G_i(\mathbf{X})$ is near zero for all $i$, so Rule C degenerates.
  This is fine because such boxes are pinned and never bisected, but
  take care to skip Rule C when entering that branch.

- **Constraints.** Rule C on $\nabla f$ alone is inappropriate for
  active-constraint boxes; use Rule D with the Fritz John Jacobian
  instead [2, 10]. See `constrained.md`.

## References

1. **Moore, R. E. (1976)**. "On computing the range of values of a
   rational function of $n$ variables over a bounded region."
   *Computing* **16**, 1–15. Rule A (widest coordinate).
   DOI: https://doi.org/10.1007/BF02241980

2. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer. §5.8 covers selection strategies with memory
   budgets. DOI: https://doi.org/10.1007/978-1-4757-2495-0

3. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   §§12.3.3–12.3.4. ISBN 978-0-8247-4059-7.

4. **Ratz, D. (1992)**. *Automatische Ergebnisverifikation bei
   globalen Optimierungsproblemen*. PhD thesis, Universität
   Karlsruhe. Rule C in full generality.

5. **Ratz, D., and Csendes, T. (1995)**. "On the selection of
   subdivision directions in interval branch-and-bound methods for
   global optimization." *Journal of Global Optimization* **7**(2),
   183–207. Empirical comparison of Rules A, B, C.
   DOI: https://doi.org/10.1007/BF01097060

6. **Csendes, T., and Pintér, J. (1993)**. "The impact of
   accelerating tools on the interval subdivision algorithm for
   global optimization." *European Journal of Operational Research*
   **65**(3), 314–320. Ablation numbers for selection × subdivision
   combinations. DOI: https://doi.org/10.1016/0377-2217(93)90071-T

7. **Csendes, T. (2001)**. "New subinterval selection criteria for
   interval global optimization." *Journal of Global Optimization*
   **19**(3), 307–327. Rule E and higher-dimensional experiments.
   DOI: https://doi.org/10.1023/A:1011230003006

8. **Hansen, E. R. (1980)**. "Global optimization using interval
   analysis — the multi-dimensional case." *Numerische Mathematik*
   **34**, 247–270. Rule B.
   DOI: https://doi.org/10.1007/BF01396702

9. **Kearfott, R. B. (2009)**. "GlobSol user guide." Technical
   report, University of Louisiana at Lafayette.
   Local PDF: `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`.

10. **Markót, M. C., and Schichl, H. (2014)**. "Bound constrained
    interval global optimization in the COCONUT Environment."
    *Journal of Global Optimization* **60**(4), 751–776.
    DOI: https://doi.org/10.1007/s10898-013-0139-x

11. **Du, K., and Kearfott, R. B. (1994)**. "The cluster problem in
    multivariate global optimization." *Journal of Global
    Optimization* **5**(3), 253–265.
    DOI: https://doi.org/10.1007/BF01096455
    Local PDF: `https://interval.louisiana.edu/preprints/multcluster.pdf`.

12. **Neumaier, A. (2004)**. "Complete search in continuous global
    optimization and constraint satisfaction." *Acta Numerica*
    **13**, 271–369. §15 on the cluster problem.
    DOI: https://doi.org/10.1017/S0962492904000194
    Local PDF: `http://arnold-neumaier.at/ms/glopt03.pdf`.

### Cross-references

- `moore-skelboe.md` — the BnB framework.
- `hansen.md` — where subdivision fits in the pipeline.
- `../cluster-problem/overview.md` — how selection rules interact
  with clustering.
