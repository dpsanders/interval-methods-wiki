# COCONUT environment

## Informal overview

COCONUT ("COntinuous CONstraints — Updating the Technology") was a
2000–2004 EU project led by Arnold Neumaier (Vienna) and Hermann
Schichl (Vienna), with industrial partners including IBM, Bayer, and
ILOG [1, §22]. It produced two durable artefacts:

1. The **COCONUT Benchmark**, a library of ~1300 nonlinear optimisation
   test problems scraped from GAMS/globallib, Vanderbei's CUTE, and
   Neumaier's own collection, translated into a language-neutral
   AMPL-like file format [6]. This benchmark is still the standard
   stress test for rigorous and non-rigorous global optimisers alike —
   IBEX, BARON, Couenne, ANTIGONE, SCIP all report COCONUT numbers.
2. The **COCONUT Environment**, a modular C++/Python framework for
   building a rigorous global optimiser by plugging together "inference
   engines" [1, §22; 2]. The environment was released but not widely
   adopted as a complete solver; its ideas, however, permeate the later
   literature — in particular the directed acyclic graph (DAG)
   representation of the problem [2] and the taxonomy of inference
   engines [1, §22].

The reason to study COCONUT now is architectural: Schichl and Neumaier
were more explicit than anyone else about how to represent a nonlinear
problem internally so that *every* algorithmic technique (constraint
propagation, linear relaxation, interval Newton, convex relaxation,
exclusion regions) can read and write to the same data structure
[1, 2, 3]. Their "model graph / search graph / work-node" distinction
is the environment's fundamental design decision.

## Architecture

### The DAG (model graph)

A problem is a **directed acyclic computational multigraph with ordered
edges** $\Gamma = (V, E, f, \le)$ [2, §2]. The formal definition:
$V$ is a set of vertices, $E$ a set of edges,
$f : E \to V \times V$ gives the source and target of each edge, and
$\le$ is a linear order on $E$ (so division and other non-commutative
operators get consistent argument ordering) [2, Def. 2.3].

- Leaves (vertices $v$ with in-degree $0$) are variables or constants.
- Internal nodes carry an elementary operation ($+$, $\cdot$, ${}^k$,
  $\exp$, $\log$, …) or a user-declared function.
- Roots (vertices $v$ with out-degree $0$) — the sinks — are one per
  constraint plus one for the objective [2, §2].

The structure is a *multigraph* (not a plain DAG) because
subexpressions like $x^x$ consume the same input twice [2, §2]. A
subexpression that appears in several constraints is stored once and
referenced by every constraint that needs it — the DAG is *optimally
small*, containing each distinct subexpression exactly once [1, §22].

Each node carries [2, §4]:

- `range` — an interval enclosure of the node's value over the current
  box (outer bound).
- `slope` — an interval slope from a reference point (optional, used by
  centred forms and exclusion regions).
- `gradient / Hessian` entries — computed by reverse-mode AD over the
  DAG.
- `convex / concave` flags — inferred during a pre-processing pass.
- `activity` and `fixing` flags.

This shared mutable structure is Neumaier's *model graph* [2, §§2-4].
It is the representation on which all numerical methods act.

### Inference engines

The operative abstraction is the **inference engine** [1, §22]. An
engine reads a model graph plus a *work node* (a box plus ancillary
state), produces a new work node and/or a certificate (proof of
infeasibility, proof of local optimality, pruned range), and registers
a log entry. Neumaier [1, §22] groups engines into six classes by the
*kind of change* they propose to the model:

1. **Model analysis** — e.g. finding the convex part, identifying
   separable structure, sparsity, monotonicity. Run once at startup and
   cached on the DAG [2, §3].
2. **Model reduction** — pruning and fathoming, e.g. tightening a
   variable's range by forward–backward propagation on the DAG [3]. The
   flagship is an HC4-Revise generalisation that exploits DAG sharing
   so a tight bound on a common subexpression improves every constraint
   using it.
3. **Model relaxation** — linear / convex underestimators of the DAG:
   McCormick envelopes, αBB convex underestimators, reformulation–
   linearisation (RLT) cuts, slope-based linear underestimators [2,
   §6–7]. The linear program goes to a CPLEX or CLP engine and both the
   primal (lower bound) and the dual (range reduction) are used.
4. **Model splitting** — bisectors, with pluggable selection
   heuristics.
5. **Model glueing** — undoing an excessive split, merging work nodes
   that turned out to share a local analysis.
6. **Computing local information** — calling an external NLP (SNOPT,
   IPOPT) from the midpoint for an incumbent upper bound; running an
   interval-Newton / Krawczyk / exclusion-region certifier [5] to
   prove existence or non-existence of a feasible stationary point.
   An *exclusion region* around a verified local minimiser — built
   from a Newton–Kantorovich inequality on the Hessian radius — is
   what lets the B&B prune around known minimisers [5].

An engine implements a small interface (`work(..)` plus metadata) and
is compiled as a shared library loaded at startup. Dynamic linking
means engines can be added or swapped without recompiling the driver
[1, §22]. The environment is designed explicitly to be extensible both
by open-source modules and by proprietary components — the C++ classes
are protected by an LGPL-style licence so commercial code can link
[1, §22].

### Search graph vs. model graph

COCONUT keeps two graphs [1, §22]:

- The **model graph** is the DAG of the problem, shared across all
  engines.
- The **search graph** is the tree of boxes. Each node in the search
  graph carries a reference to the model graph plus local overrides
  (range updates, substitutions, active constraints). Sibling boxes
  share the model graph by reference and diverge only in the overrides.

This separation lets multiple engines run on a single search-graph
node without re-compiling the DAG, and lets the search-graph node be
serialised for checkpointing or distributed B&B [1, §22].

### Strategy engine and "coconut" module API

The **strategy engine** is the main part of the algorithm [1, §22]. It
consists of (i) a "search" logic core — essentially the main solution
loop — (ii) decision makers that choose the next action at every point,
and (iii) management modules and report modules. The strategy engine
talks to inference engines through a component framework (like modern
dependency injection), and is itself a component, so *multi-level*
strategies are possible.

The strategy language is embedded Python [1, §22]. A user builds a
solver by writing a Python script that

1. parses an AMPL / GAMS / DAG file into a model graph (COCONUT ships
   parsers for all three [1, §22; 2]),
2. instantiates a pipeline of engines, e.g.
   `[RangeEval, HC4Propagator, LinearRelaxation, Krawczyk, Bisect]`,
3. defines the search strategy (depth-first / best-first / mixed),
4. runs the outer loop.

Each engine call is logged; the log is both a debugging artefact and a
machine-checkable certificate of the final result [1, §22].

### Backing libraries

- **FILIB++** [1, §22] for interval arithmetic.
- **MTL** (matrix template library) [1, §22] for the linear algebra of
  slopes, Hessians, and LP preconditioning.

### Branch-and-bound driver

The driver itself is thin. It maintains the search graph, pops a work
node according to the strategy, applies each engine in the pipeline in
order, and — on return — either closes the node (proof of
infeasibility or local verification), replaces it (contracted box), or
splits it [1, §22]. Because every engine is free to run any other
engine through the environment's dispatch, the pipeline is really more
of a partial order than a linear schedule.

### Extension story

The entire point of the COCONUT environment is extensibility [1, §22].
New inference engines drop in as shared libraries without recompiling
the driver. The published pipelines are meant as baselines to be
replaced, not defaults to be used.

The cost paid for this modularity is the DAG: every engine must be
written against the DAG API [2], which is larger than IBEX's
`contract(box)` interface and considerably larger than the GlobSol
code list. Retrofitting a new numerical technique takes more
engineering.

## Licence

The COCONUT Environment C++ kernel is released under an **LGPL-style**
licence [1, §22] for non-commercial and commercial research use. The
test library (the COCONUT Benchmark [6]) is public domain in the sense
that the source problems came from public collections. We treat the
environment source as non-MIT and work only from the papers and the
online documentation.

## References

1. Neumaier, A. (2004). Complete search in continuous global
   optimization and constraint satisfaction. *Acta Numerica* 13,
   271–369. [doi:10.1017/S0962492904000194](https://doi.org/10.1017/S0962492904000194) [[preprint]](http://arnold-neumaier.at/ms/glopt03.pdf)
2. Schichl, H. and Neumaier, A. (2005). Interval analysis on directed
   acyclic graphs for global optimization. *J. Global Optim.* 33(4),
   541–562. [doi:10.1007/s10898-004-0937-z](https://doi.org/10.1007/s10898-004-0937-z)
3. Schichl, H., Markót, M. C. and Neumaier, A. (2014). Exclusion
   regions for optimization problems. *J. Global Optim.* 59(2–3),
   569–595. [doi:10.1007/s10898-014-0137-7](https://doi.org/10.1007/s10898-014-0137-7)
4. Neumaier, A., Shcherbina, O., Huyer, W. and Vinkó, T. (2005). A
   comparison of complete global optimization solvers. *Math.
   Programming* 103(2), 335–356.
   [doi:10.1007/s10107-005-0585-4](https://doi.org/10.1007/s10107-005-0585-4)
5. Schichl, H. and Neumaier, A. (2004). Exclusion regions for systems
   of equations. *SIAM J. Numer. Anal.* 42(1), 383–408.
   [doi:10.1137/S0036142902418898](https://doi.org/10.1137/S0036142902418898) [[preprint]](http://arnold-neumaier.at/ms/excl.pdf)
6. Shcherbina, O., Neumaier, A., Sam-Haroud, D., Vu, X.-H. and
   Nguyen, T.-V. (2003). Benchmarking global optimization and
   constraint satisfaction codes. In *Global Optimization and
   Constraint Satisfaction (COCOS 2002)*, LNCS 2861, Springer,
   pp. 211–222. [doi:10.1007/978-3-540-39901-8_16](https://doi.org/10.1007/978-3-540-39901-8_16)
7. COCONUT project page:
   [www.mat.univie.ac.at/~neum/glopt/coconut/](https://www.mat.univie.ac.at/~neum/glopt/coconut/)
8. COCONUT Benchmark:
   [arnold-neumaier.at/glopt/coconut/benchmark.html](https://arnold-neumaier.at/glopt/coconut/benchmark.html)

Local PDFs: `http://arnold-neumaier.at/ms/glopt03.pdf`,
`http://arnold-neumaier.at/ms/cpaior2013.pdf`.
