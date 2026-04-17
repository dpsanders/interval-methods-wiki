# Interval arithmetic primer

## Informal overview

This page fixes notation and the machine-level rules; it does not motivate
interval arithmetic from scratch. The point of the page is to pin down three
things an implementer cannot afford to be vague about: (1) what "outward
rounding" means on an IEEE-754 machine and which rounding mode calls happen
where, (2) what the IEEE-1788-2015 standard actually mandates (set-based
flavour, decorations, required elementary functions) [1], and (3) the
epsilon-inflation idiom used to turn an approximate fixed-point iterate into a
verified enclosure. The classic failure mode is to forget outward rounding on
one end of one elementary function — overestimation is only safe if *every*
intermediate result rounds outward; a single inward-rounded
`prevfloat`/`nextfloat` silently invalidates containment for the whole
computation [5].

## Detailed treatment

### Notation

We write $x$, $y$, ... for real numbers and boldface
$\mathbf{X} = [\underline{X}, \overline{X}] \subset \mathbb{R}$ or
$\mathbf{x} = [x_1, x_2, \ldots, x_n]$ for (closed, bounded) intervals and
interval vectors ("boxes"). Define

$$\operatorname{mid}(\mathbf{X}) = \tfrac{1}{2}(\underline{X} + \overline{X}), \qquad \operatorname{rad}(\mathbf{X}) = \tfrac{1}{2}(\overline{X} - \underline{X}), \qquad \operatorname{wid}(\mathbf{X}) = \overline{X} - \underline{X},$$

$$\operatorname{mig}(\mathbf{X}) = \min\{|x| : x \in \mathbf{X}\} \quad \text{(mignitude)}, \qquad \operatorname{mag}(\mathbf{X}) = \max\{|x| : x \in \mathbf{X}\} \quad \text{(magnitude)}.$$

For a function $f : D \to \mathbb{R}$ with $\mathbf{X} \subseteq D$ we write
$f(\mathbf{X}) = \{f(x) : x \in \mathbf{X}\}$ for the *range* (the united
extension) and $\mathbf{F}(\mathbf{X}) \supseteq f(\mathbf{X})$ for any
*inclusion function*.

The Hausdorff distance between two intervals is

$$q(\mathbf{X}, \mathbf{Y}) = \max(|\underline{X} - \underline{Y}|, |\overline{X} - \overline{Y}|).$$

The one-sided excess
$q^*(\mathbf{X}, \mathbf{Y}) = \max(\underline{Y} - \underline{X}, \overline{X} - \overline{Y})$
measures how much $\mathbf{X}$ exceeds $\mathbf{Y}$ on either side (used when
$\mathbf{Y} \subseteq \mathbf{X}$).

### Outward rounding

The elementary interval operations are defined by the range equality
$\mathbf{X} \circ \mathbf{Y} = \{x \circ y : x \in \mathbf{X}, y \in \mathbf{Y}\}$
for $\circ \in \{+, -, \cdot, /\}$ (with the usual $0 \notin \mathbf{Y}$ for
division). On a binary floating-point system with rounding modes $\nabla$
(toward $-\infty$) and $\Delta$ (toward $+\infty$) we implement

$$\begin{aligned}
\mathbf{X} + \mathbf{Y} &= [\nabla(\underline{X} + \underline{Y}), \Delta(\overline{X} + \overline{Y})] \\
\mathbf{X} - \mathbf{Y} &= [\nabla(\underline{X} - \overline{Y}), \Delta(\overline{X} - \underline{Y})] \\
\mathbf{X} \cdot \mathbf{Y} &= [\nabla \min\{\underline{X}\underline{Y}, \underline{X}\overline{Y}, \overline{X}\underline{Y}, \overline{X}\overline{Y}\},\; \Delta \max\{\underline{X}\underline{Y}, \underline{X}\overline{Y}, \overline{X}\underline{Y}, \overline{X}\overline{Y}\}]
\end{aligned}$$

and similarly for division (case split on whether $\mathbf{Y}$ straddles zero).
Every endpoint of every intermediate interval must be rounded *outward* — the
lower endpoint toward $-\infty$, the upper endpoint toward $+\infty$.
Switching the FPU rounding mode per operation is expensive on modern hardware;
the standard trick is to compute with rounding-to-nearest and then call
`nextfloat` / `prevfloat` one ulp outward. This *prevfloat-at-the-end* trick is
correct only if the underlying machine operation is correctly rounded
(IEEE-754 basic operations and $\sqrt{\phantom{x}}$ are; libm transcendentals
are usually not), otherwise a two-ulp pad is required. The canonical reference
for practical implementation, including error-free transformations that let you
avoid rounding-mode switches, is Rump (2010) §5–§6 [5].

For elementary transcendentals ($\exp$, $\log$, $\sin$, ...) a correctly
rounded libm (`crlibm`, `RLIBM`, `core-math`) is the cleanest option [8]. If
only a standard libm is available, use a faithful approximation and pad by one
ulp each side.

### IEEE-1788-2015 and the "set-based flavour"

IEEE Std 1788-2015 standardises interval arithmetic [1]. For implementation it
prescribes:

- *Flavours*. The standard allows multiple flavours (set-based, Kaucher /
  modal); the overwhelmingly common choice is **set-based**, where an interval
  is a non-empty closed bounded subset of $\mathbb{R}$ augmented with the
  empty set $\emptyset$ and (depending on the flavour) unbounded intervals.
- *Required operations*. Addition, subtraction, multiplication, division,
  $\operatorname{sqrt}$, $\exp$, $\log$, trig, hyperbolic, $\operatorname{pow}$,
  and set-theoretic $\cap$, $\operatorname{hull}$, plus numeric functions
  $\inf$, $\sup$, $\operatorname{mid}$, $\operatorname{wid}$,
  $\operatorname{rad}$, $\operatorname{mag}$, $\operatorname{mig}$.
- *Accuracy*. For the basic operations IEEE-1788 requires *tightest* outward
  rounding: the computed result must be the smallest representable interval
  containing the exact range. For libm functions it allows *accurate*
  (one-ulp outward) or *valid* (any superset of the range) [1].
- *Decorations* (see the inclusion-functions page for details). Every interval
  carries a monotone-decreasing tag tracking the strongest property known to
  hold throughout the computation ($\texttt{com} > \texttt{dac} > \texttt{def} > \texttt{trv} > \texttt{ill}$).
- *Exception-free*. Division by an interval containing zero returns
  $(-\infty, +\infty)$ or a pair of half-lines, not a trap; square root of
  $[-1, 4]$ is defined as $\sqrt{[0, 4]} = [0, 2]$ with a decoration downgrade
  rather than an exception.

1788's "level 2" vs "level 1" distinction separates the mathematical object
(level 1, exact reals) from the datum (level 2, floating-point endpoints).
Almost every subtle bug lives in the translation between the two levels.

### IEEE-1788-2017 (reduced set)

The 2017 "short" standard 1788.1 defines a minimal conformant subset suitable
for small implementations [2]; it is the realistic target for a fresh library
and is what JuliaIntervals, MPFI, and libieeep1788 roughly implement.

### $\varepsilon$-inflation

Interval fixed-point proofs (Krawczyk, Newton, Hansen–Sengupta) require a box
$\mathbf{X}$ with $\Phi(\mathbf{X}) \subseteq \operatorname{int}(\mathbf{X})$
to certify existence. A Newton-like iteration converges onto a tight
approximate root but not inside its own image. The standard remedy, due to
Rump (1980) [6] and popularised in the S-files / INTLAB, is
*$\varepsilon$-inflation*:

$$\operatorname{inflate}(\mathbf{X}, \varepsilon, \eta) = [\underline{X} - \varepsilon \cdot \operatorname{wid}(\mathbf{X}) - \eta,\; \overline{X} + \varepsilon \cdot \operatorname{wid}(\mathbf{X}) + \eta]$$

with typical $\varepsilon \approx 0.1$ (10 %) and $\eta$ a small absolute pad
(e.g. a few ulps) to handle degenerate $\operatorname{wid}(\mathbf{X}) = 0$.
After inflating, check
$\Phi(\tilde{\mathbf{X}}) \subseteq \operatorname{int}(\tilde{\mathbf{X}})$;
if yes the fixed point is verified, if not one can either enlarge again (up to
a cap) or give up. Caprani & Madsen (1980) are the earliest recorded use [7];
Rump (1980) gave the modern definition and proved that, for a non-singular
Newton operator, a finite sequence of inflations terminates successfully [6].

### Pseudocode

```
# Addition with outward rounding; assumes FPU rounding to nearest.
function add(X, Y):
    lo = prevfloat(X.lo + Y.lo)    # pad 1 ulp toward -∞
    hi = nextfloat(X.hi + Y.hi)    # pad 1 ulp toward +∞
    return Interval(lo, hi)

# Verified existence by inflation.
function verify_fixed_point(Φ, X0):
    X = X0
    for k in 1..kmax:
        X_new = Φ(X)
        if X_new ⊆ interior(X):
            return (verified, X_new)
        X = inflate(hull(X_new, X), 0.1, ulp_pad)
    return (unverified, X)
```

### Sharp edges

- **Overestimation does not compose linearly.** Each outward rounding adds at
  most one ulp per endpoint per operation, but the *dependency* overestimation
  (see inclusion-functions page) dominates after only a handful of operations.
  Rounding is almost never the bottleneck.
- **Directed rounding is expensive on Apple silicon / ARMv8.** The FPU
  rounding-mode switch stalls the pipeline. Prefer error-free transformations
  (TwoSum, TwoProd) or `prevfloat`/`nextfloat` [5].
- **Denormals and signed zero.** $[-0.0, +0.0]$ and $[+0.0, -0.0]$ are the same
  set; normalise. $\operatorname{mid}$ of a degenerate interval must not
  return a NaN.
- **Unbounded intervals.** Whether to admit $[-\infty, x]$ affects every
  operation; 1788 admits them, INTLAB admits them, some libraries (notably
  older Boost.Interval) did not.
- **Empty intervals.** $\mathbf{X} \cap \mathbf{Y}$ may be empty; the API must
  make this representable without crashing.

## References

1. IEEE Std 1788-2015, *IEEE Standard for Interval Arithmetic*, IEEE Computer
   Society, 2015. https://standards.ieee.org/ieee/1788/4431/ (publisher
   paywalled).
2. IEEE Std 1788.1-2017, *IEEE Standard for Interval Arithmetic (Simplified)*.
   https://standards.ieee.org/ieee/1788.1/6074/
3. R. E. Moore, R. B. Kearfott, M. J. Cloud, *Introduction to Interval
   Analysis*, SIAM, 2009. https://doi.org/10.1137/1.9780898717716
4. A. Neumaier, *Interval Methods for Systems of Equations*, Cambridge
   University Press, 1990.
5. S. M. Rump, "Verification methods: rigorous results using floating-point
   arithmetic", *Acta Numerica* 19 (2010), 287–449.
   https://doi.org/10.1017/S096249291000005X
6. S. M. Rump, "Kleine Fehlerschranken bei Matrixproblemen", PhD thesis,
   Universität Karlsruhe, 1980. (Original $\varepsilon$-inflation reference;
   hard to find online.)
7. E. Caprani, K. Madsen, "Mean value forms in interval analysis", *Computing*
   25 (1980), 147–154. https://doi.org/10.1007/BF02242001
8. N. Revol, F. Rouillier, "Motivations for an arbitrary precision interval
   arithmetic and the MPFI library", *Reliable Computing* 11 (2005), 275–290.
   https://doi.org/10.1007/s11155-005-6891-y
9. Ph. Hanrot, V. Lefèvre, P. Zimmermann et al., *CRlibm: Correctly Rounded
   mathematical library*. https://gitlab.inria.fr/core-math/core-math

- PDF (local): https://www.tuhh.de/ti3/paper/rump/Ru10.pdf
