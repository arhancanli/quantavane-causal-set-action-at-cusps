# The mean causal set action in generic four-dimensional spacetimes, and light cones with cusps

**Arhan Canli** (Quantavane). Preprint, version 2.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, and not checked by anybody outside the project. The proofs are by hand and not formalized in a proof assistant. The title of version 1.0 was "The mean causal set action of regions whose light cones have cusps".

In causal set theory spacetime is a discrete partial order. Benincasa and Dowker (2010) gave it an action. The mean of this action over random sprinklings of density ρ into a region was conjectured to tend to the Einstein-Hilbert term plus the area of the joint of the region. This paper studies the limit in four dimensions for regions in which light rays have been focused, so that light cones have cusps. Version 2 treats causal intervals of any size in spacetimes with a generic metric.

## Known before
- **The divergence.** That the mean action can diverge because of null conjugate points, with the exponent 3/14 and the sign, was found in the public repository [q5m-ai/causal-sets](https://github.com/q5m-ai/causal-sets), [pull request 164](https://github.com/q5m-ai/causal-sets/pull/164) (October 2026), for one explicit slab and four layers. The coefficient for this slab is given there too, as an integral over the conjugate pairs. [Pull request 165](https://github.com/q5m-ai/causal-sets/pull/165) proves convergence for a class of slabs in which light is focused at antipodal points.
- **Joints with corners.** The same repository treats joints with corners in flat space and for metrics Ω²η, in every dimension (pull requests [168](https://github.com/q5m-ai/causal-sets/pull/168), [170](https://github.com/q5m-ai/causal-sets/pull/170), [179](https://github.com/q5m-ai/causal-sets/pull/179), [184](https://github.com/q5m-ai/causal-sets/pull/184), 13 to 17 October 2026), also the case in which an area counts twice. Z. He treats flat causal intervals cut along any achronal surface (Causal-action boundary traces on null and achronal cuts, 10 December 2026, DOI 10.5281/zenodo.25036622; the record was removed from Zenodo on 18 December, and we know only its description in the DataCite metadata).
- **Regions with only null boundary** for which the conjectured limit fails, in dimension five and higher: the same repository, pull request 184.
- **The conjecture**: D. Benincasa's thesis (for normal neighbourhoods); [F. Dowker](https://arxiv.org/abs/2007.13206); [Dowker, Liu and Lloyd-Jones](https://arxiv.org/abs/2501.00139). **The kernels**: [Aslanbeigi, Saravani and Sorkin](https://arxiv.org/abs/1403.1622).
- **Generic singularities.** The model for Theorem 4 is the work of M. A. Buchner (1977, 1978) on the cut locus of a point for generic Riemannian metrics. V. I. Arnold listed the minima of generic families of functions with few parameters. Section 17 of the paper says which of these texts were read.

We have read the statements in the repository above and have not checked its proofs. Sections 1 and 17 of the paper say more, also about what was not searched.

## Results
A *conjugate boundary pair* is a pair of points y ≤ x, not y ≪ x, that are conjugate along a null geodesic from y to x.

1. **Theorem A.** For every metric in a residual set of globally hyperbolic metrics on a four-manifold: (a) along each null geodesic between the points of a boundary pair the singularity is of one of the types A₁, A₃, A₅, A₇, X₉, with total codimension at most 8; (b) for almost all p ≪ q the mean action of K = J⁺(p) ∩ J⁻(q) is −ρ^(3/14) times an explicit number, plus the conjectured limit, plus o(1). The number contains a factor κ(K) that is positive if K contains a conjugate boundary pair, and zero if not.
2. **Corollary B.** For four layers, and for every kernel that is stable in flat space, the mean action therefore tends to −∞ if K contains a conjugate boundary pair (computer-assisted: the sign of one constant), and to the conjectured value if not. For five layers the conjectured limit holds in both cases. This is not a repair: no operator with five layers is stable in flat space (a theorem of Y. Umemoto, [zenodo.24748879](https://doi.org/10.5281/zenodo.24748879)).
3. **Theorem 1** (version 1). Near a pair with a simple cusp (type A₃) whose null geodesic is the only causal curve between the two points, the law holds for almost all p, q with the error O(ρ^(−1/21)), in every four-dimensional globally hyperbolic spacetime with such a pair, also with vanishing Ricci tensor, and it survives small changes of p, q and the metric.
4. **Theorems 2 and 3** (version 1). The law for regions in general position, and the conjectured limit for regions without conjugate pairs whose joint has corners, in general metrics, if the sheets of the light cones meet the joint independently.
5. **Theorems 4 and 5.** The two parts of Theorem A for general regions, also between Cauchy hypersurfaces: transversality under changes of the metric, and the law with all types of singularities.
6. **Proposition 1** (version 1). The corresponding law for the d'Alembertian holds up to a bounded error uniformly in the point x.

## What it does not say
- It concerns the mean over sprinklings. Nothing is proved here about fluctuations, single causal sets or dynamics. The later paper [causal-set-fluctuations](https://github.com/arhancanli/quantavane-causal-set-fluctuations) shows that without smearing the fluctuations of a single sprinkling are larger (scale ρ^(1/4)) than the term ρ^(3/14), and gives a sufficient smearing after which the term is visible. At finite density nothing is infinite.
- "Generic" means generic among all globally hyperbolic metrics, not among solutions of field equations. For special metrics the statement on conjugate pairs can fail: the Einstein static universe has conjugate boundary pairs, but they are of none of the types above (Section 14; `einstein.py` is a floating point test there, not a proof).
- "Almost all" (p, q) is needed for the proof, and the exceptional set depends on the metric.
- The sign of the constant J₀ is computer-assisted (interval arithmetic in [causal-set-caustics](https://github.com/arhancanli/quantavane-causal-set-caustics)). The statements on five layers and on regions without conjugate boundary pairs do not use it.
- Theorem A gives no rate. Timelike boundaries and other dimensions are not covered.

## What a reader should check
For version 2: Section 10 (transversality for metrics) can be read alone. In Section 11 the case X₉ of Lemma 5 is algebra of polynomials in two variables. The estimates are in Sections 12 and 13; the points that need most care are Lemma 6 (the scales near the ends of a thin interval), Lemma 8(e), which repeats Lemmas 10 to 12 of [causal-set-stability-at-cusps](https://github.com/arhancanli/quantavane-causal-set-stability-at-cusps) with parameters, and Lemma 10. For version 1: Section 6 (the joint), Section 7, step 2 (Sard's theorem) and step 4. The paper also uses Lemmas 2 to 6 and 8, Theorem 3 and Section 7 of [causal-set-continuum-limit](https://github.com/arhancanli/quantavane-causal-set-continuum-limit).

## Programs
Python 3.12: `pip install numpy==2.5.4 scipy`. Each program ends with a line that begins with `RESULT` and returns the exit code 1 if a check fails. No theorem depends on them. No program here tests the law in a curved region with cusps.

| Program | What it does | Control, must give the opposite answer |
|---|---|---|
| `strata.py` | the table of the types, all combinations of codimension at most 8, the example with two lenses, in rational arithmetic | `strata.py wrong`: parameters that are not moved, and one lens instead of two |
| `links.py` | ranks in Lemma 5 for five examples near a pair of type X₉, floating point | `links.py wrong`: polynomials of degree two instead of three |
| `butterfly.py` | the model near a pair of type A₅, floating point: the known value at the pair itself, a rough comparison with the cusp term at one point near it, and no cusp term for five layers | `butterfly.py wrong`: layer coefficient −9.01 instead of −9 |
| `einstein.py` | mean action of two slabs in the Einstein static universe, with and without antipodal pairs, against the conjectured value, floating point | `einstein.py wrong`: layer coefficient −9.01 instead of −9 |
| `exact.py` | zeros of the Mellin transform for four and five layers, exponents, units, ranks, in rational arithmetic | `exact.py wrong`: one changed coefficient, and a joint in degenerate position |
| `corner.py` | mean action of two past cones above a flat face (union, intersection) in flat space against the area of the joint, floating point; this region was calculated before in q5m-ai/causal-sets | `corner.py wrong`: layer coefficient −9.01 instead of −9 |

`run_and_check.sh` runs a program and requires the expected RESULT line in its output. The workflow `Checks` runs everything, the workflow `Paper` compiles the text.

## Changes since version 1.0
Theorems A, 4 and 5, Corollary B, Proposition 2, Lemmas 5 to 11, Remark 3 and Sections 9 to 14 were added. Theorems 1 to 3, Corollaries 1 and 2, Proposition 1, Lemmas 1 to 4 and Remarks 1 and 2 keep their numbers, and their statements are unchanged, except that Remark 2 (butterfly points), which was an expectation, is now proved. Title, abstract, introduction and bibliography were changed.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).

If you know earlier work, please open an issue and it will be credited.
