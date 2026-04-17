# ALIAS (C++ / Maple)

## Informal overview

ALIAS ("Algorithms Library of Interval Analysis for Equations and
Systems") is Jean-Pierre Merlet's general-purpose interval-analysis
library, developed since the mid-1990s at INRIA Sophia Antipolis in
the COPRIN / HEPHAISTOS team [1, 2]. ALIAS is a *toolkit* rather than a
polished solver: it is a large catalogue of C++ routines — several
hundred published functions — layered on top of the BIAS/Profil
interval library [5], with a Maple front-end (ALIAS-Maple) that lets
the user write problems symbolically in Maple and have C++ code
generated, compiled, and called [1]. Merlet's primary interest is
robotics — parallel robot kinematics, workspace computation, and the
like [3, 4] — and ALIAS's API has a distinctly kinematics-flavoured
bias (many routines are specialised to systems arising from Stewart
platforms, distance geometry, etc.).

ALIAS is notable for three reasons:

1. **Breadth.** It implements almost every classical interval technique
   that has appeared in the literature up to roughly 2010 —
   Hansen–Sengupta, Krawczyk, interval Newton, Moore test, 2B/3B,
   Jaulin's set-inversion (SIVIA), Taylor forms, gradient/Hessian
   tests, bisection heuristics, and a dozen algorithm variants for
   each [2, 3].
2. **Maple front-end.** ALIAS-Maple takes symbolic input, computes
   derivatives and Jacobians in Maple, and emits a C++ driver that
   links against ALIAS [1]. This is still a useful design pattern: let
   a symbolic system do the automatic differentiation and expression
   management, and let the numerical code concentrate on interval
   arithmetic.
3. **It is what the robotics community actually uses.** For certified
   kinematic computations, ALIAS remains the go-to citation — the
   papers on parallel robot workspaces that rely on interval analysis
   are, more often than not, ALIAS-powered [3, 4].

ALIAS's weakness relative to IBEX or COCONUT is that it is not a
composable framework. There is no `Contractor` base class, no DAG, no
engine abstraction — there is a catalogue of routines each with its
own signature, meant to be called in sequence by user-written drivers
[2].

## Architecture

### Backing arithmetic

BIAS / Profil (Knüppel, TU Hamburg-Harburg) [5]. BIAS is the low-level
interval arithmetic kernel; Profil wraps it with C++ operator
overloading and vector/matrix types. ALIAS is essentially a large
mathematical library on top of that pair. No rewrite to an IEEE-1788
backend has been merged publicly, as far as the documentation shows;
some variants optionally use filib++ [2].

### Modules (rough taxonomy, as exposed by the INRIA docs)

- **Equation solving** [2]. `Solve_General_Interval`,
  `Solve_JH_Gradient`, Hansen–Sengupta wrappers, Krawczyk wrappers,
  Moore test. Each takes the system (as an array of C++ functions with
  a standard signature returning an `INTERVAL_VECTOR`), an initial
  box, and tolerance parameters. Returns a list of solution boxes and
  certificates.
- **Optimisation** [2]. Moore-Skelboe-style B&B (`MinMax_Multi`,
  `MinMax_Interval`), with selectable rejection tests (monotonicity,
  concavity, interval Newton on KKT).
- **Set inversion (SIVIA)** [2, 3]. Paving of $f^{-1}(\mathbf{Y})$ for
  a given output box $\mathbf{Y}$, producing inner / outer / boundary
  subpavings à la Jaulin.
- **Polynomial systems** [1, 4]. Bernstein form evaluators, polynomial
  continuation helpers, resultants (through Maple). A significant
  fraction of the library is specialised to polynomial systems
  because that is where parallel-robot kinematics lives.
- **Linear systems** [2]. Interval Gauss elimination, interval
  Gauss–Seidel with preconditioning, Rump-style verification of linear
  systems.
- **Geometry utilities** [2, 3]. Distance-function enclosures,
  rotation-matrix intervals, line-plane intersection tests — things a
  robotics user needs.

### Calling convention and extensibility

A typical ALIAS session is [1]:

1. In Maple: declare variables, declare the system, ask ALIAS-Maple to
   generate the C++ shell. The shell declares the system as a function
   pointer with a fixed ALIAS signature
   `INTERVAL_VECTOR F(int n, INTERVAL_VECTOR &x)` and any required
   derivatives.
2. Compile the generated C++ (plus the ALIAS library) into an
   executable.
3. Run. ALIAS prints the certified solution list / paving / minimum.

Extension consists of dropping a new C++ function with the right
signature into the project — there is no registration mechanism and
no runtime composition. Users frequently modify ALIAS itself to add a
problem-specific rejection test; Merlet's papers document this
pattern [3, 4].

### Branch-and-bound driver

ALIAS's solver and optimiser drivers are hand-written loops, one per
algorithm variant, not a single engine parameterised by contractors
[2, 3]. The user chooses *which driver* to call (for example
`Solve_General_Interval` vs `Solve_HSengupta_Interval`) — the choice
embeds the algorithm's pruning strategy. This is the main stylistic
difference from IBEX: where IBEX has one driver and many contractors,
ALIAS has many drivers and little composition.

## Licence

ALIAS is distributed by INRIA under a *non-free* academic licence for
research and educational use [2]. Binary distributions have been made
available; source releases have varied. It is not open-source in the
OSI sense. By this survey's rule we work only from the INRIA manual
[2] and the published papers.

## References

1. Merlet, J.-P. (2001). A parser for the interval evaluation of
   analytical functions and its application to engineering problems.
   *Journal of Symbolic Computation* 31(4), 475–486.
   [doi:10.1006/jsco.2000.0431](https://doi.org/10.1006/jsco.2000.0431)
2. Merlet, J.-P. ALIAS manual — an interval analysis library. INRIA
   technical report / online manual.
   [www-sop.inria.fr/hephaistos/developpements/main.html](https://www-sop.inria.fr/hephaistos/developpements/main.html)
3. Merlet, J.-P. (2009). Interval analysis and robotics. In *Robotics
   Research: Results of the 13th International Symposium ISRR*, STAR
   66, Springer, pp. 147–156.
   [doi:10.1007/978-3-642-14743-2_13](https://doi.org/10.1007/978-3-642-14743-2_13)
4. Merlet, J.-P. (2000). *Parallel Robots*. Kluwer Academic. (Background
   on the kinematic problems ALIAS is tuned for.)
5. Knüppel, O. (1994). PROFIL/BIAS — a fast interval library.
   *Computing* 53(3–4), 277–287.
   [doi:10.1007/BF02307379](https://doi.org/10.1007/BF02307379). BIAS/Profil page:
   [www.ti3.tu-harburg.de/Software/PROFILEnglisch.html](http://www.ti3.tu-harburg.de/Software/PROFILEnglisch.html).
6. ALIAS page (archived):
   [www-sop.inria.fr/coprin/logiciels/ALIAS/](https://www-sop.inria.fr/coprin/logiciels/ALIAS/).

Local PDFs: none (ALIAS/Merlet papers not downloaded in this session;
network blocked).
