# The mean causal set action of regions whose light cones have cusps

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, and not checked by anybody outside the project. The proofs are not formalized in a proof assistant.

In causal set theory spacetime is a discrete partial order. Benincasa and Dowker (2010) gave it an action. The mean of this action over random sprinklings of density ρ into a region was conjectured to tend to the Einstein-Hilbert term plus the area of the joint of the region. This paper studies the limit in four dimensions for regions in which light rays have been focused, so that light cones have cusps.

## Known before
- **The divergence.** That the mean action can diverge because of null conjugate points, with the exponent 3/14 and the sign, was found in the public repository [q5m-ai/causal-sets](https://github.com/q5m-ai/causal-sets), [pull request 164](https://github.com/q5m-ai/causal-sets/pull/164) (October 2026), for one explicit slab and four layers. The coefficient for this slab is given there too, as an integral over the conjugate pairs.
- **Joints with corners.** The same repository treats joints with corners in flat space and for metrics Ω²η, in every dimension (pull requests [168](https://github.com/q5m-ai/causal-sets/pull/168), [170](https://github.com/q5m-ai/causal-sets/pull/170), [179](https://github.com/q5m-ai/causal-sets/pull/179), [184](https://github.com/q5m-ai/causal-sets/pull/184), 13 to 17 October 2026), also the case in which an area counts twice. Z. He treats flat causal intervals cut along any achronal surface (Causal-action boundary traces on null and achronal cuts, 10 December 2026, DOI 10.5281/zenodo.25036622; the record was removed from Zenodo on 18 December, and we know only its description in the DataCite metadata).
- **Regions with only null boundary** for which the conjectured limit fails, in dimension five and higher: the same repository, pull request 184.
- **The conjecture**: D. Benincasa's thesis (for normal neighbourhoods); [F. Dowker](https://arxiv.org/abs/2007.13206); [Dowker, Liu and Lloyd-Jones](https://arxiv.org/abs/2501.00139). **The kernels**: [Aslanbeigi, Saravani and Sorkin](https://arxiv.org/abs/1403.1622).

We have read the statements in that repository and have not checked its proofs. Section 1 and Section 11 of the paper say more, also about what was not searched.

## Results
Let y₀ and x₀ be joined by a null geodesic that is the only causal curve between them, and let them be conjugate along it with a singularity of type A₃ (a simple cusp).

1. **Theorem 1.** For almost all p near y₀ and q near x₀ with p ≪ q the mean action of the causal interval J⁺(p) ∩ J⁻(q) is −ρ^(3/14) times an explicit number, plus the conjectured limit, plus O(ρ^(−1/21)). For four layers, and for every kernel that is stable in flat space, the number is positive if p ≪ y₀ and x₀ ≪ q (computer-assisted). This holds in every four-dimensional globally hyperbolic spacetime with such a pair, and it survives small changes of p, q and the metric.
2. **Corollaries.** The divergence occurs for the four layers of Benincasa and Dowker and for every kernel that is stable in flat space, also for intervals with vanishing Ricci tensor. For the kernel with five layers the conjectured limit holds in these intervals. This is not a repair: no operator with five layers is stable in flat space (a theorem of Y. Umemoto, [zenodo.24748879](https://doi.org/10.5281/zenodo.24748879)).
3. **Theorems 2 and 3.** The law for regions in general position, and the conjectured limit for regions without conjugate pairs whose joint has corners, in general metrics, if the sheets of the light cones meet the joint independently.
4. **Proposition 1.** The corresponding law for the d'Alembertian holds up to a bounded error uniformly in the point x.

## What it does not say
- It concerns the mean over sprinklings. Nothing is said about fluctuations, single causal sets or dynamics. At finite density nothing is infinite.
- The sign of the constant J₀ is computer-assisted (interval arithmetic in [causal-set-caustics](https://github.com/arhancanli/quantavane-causal-set-caustics)). The statement on five layers does not use it.
- "Almost all" is needed for the proof. In symmetric positions, for example q straight above p in ℝ × S¹ × ℝ², the independence that the proof uses fails.
- Butterfly points (type A₅) are excluded, in Theorem 1 because the intervals are small. They occur in large regions. Truncated intervals and other dimensions are not covered.

## What a reader should check
Section 6 (the joint) can be read alone: the smoothness of the functions Φ, and the calculation of the joint term along the light rays. Then Section 7, step 2 (Sard's theorem) and step 4. Lemma 3 is a calculation with powers. The paper uses Lemmas 9 to 12 of [causal-set-stability-at-cusps](https://github.com/arhancanli/quantavane-causal-set-stability-at-cusps) with (y, x) as parameter, and Lemmas 2 to 6 and 8 and Section 7 of [causal-set-continuum-limit](https://github.com/arhancanli/quantavane-causal-set-continuum-limit).

## Programs
Python 3.12: `pip install numpy==2.5.4`. Each program ends with a line that begins with `RESULT` and returns the exit code 1 if a check fails. No theorem depends on them. No program here tests the law of Theorem 1 in a curved region.

| Program | What it does | Control, must give the opposite answer |
|---|---|---|
| `exact.py` | zeros of the Mellin transform for four and five layers, exponents, units, ranks, in rational arithmetic | `exact.py wrong`: one changed coefficient, and a joint in degenerate position |
| `corner.py` | mean action of two past cones above a flat face (union, intersection) in flat space against the area of the joint, floating point; this region was calculated before in q5m-ai/causal-sets | `corner.py wrong`: layer coefficient −9.01 instead of −9 |

`run_and_check.sh` runs a program and requires the expected RESULT line in its output. The workflow `Checks` runs everything, the workflow `Paper` compiles the text.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).

If you know earlier work, please open an issue and it will be credited.
