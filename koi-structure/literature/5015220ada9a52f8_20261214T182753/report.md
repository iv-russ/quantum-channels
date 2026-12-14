# What results do these papers establish regarding the existence of suboptimal local extrema in quantum control?

Run: `5015220ada9a52f8_20261214T182753` · Query hash: `5015220ada9a52f8` · Date: 2026-12-14 (UTC) · Readers: 4 · Papers: 5 · RW critic: 95/100 (PASS)

The surveyed positive results establish second-order trapping and numerical candidates, without a rigorous existence proof of genuine suboptimal local extrema. The absence theorems apply to specified objectives and domains; see the reviewed synthesis below.

Source coverage: author manuscripts for 2011 and 2025; published full text for 2023; abstracts for 2012 and 2013. The 2025 publisher version was not inspected in full, and the 2013 genericity assumptions were not checked beyond the abstract. Version details are recorded in [sources.json](sources.json).

## Clusters

### Singular controls and higher-order escape

The 2011 and 2012 studies analyze local variations around the same Λ-system critical controls.

#### Are there Traps in Quantum Control Landscapes?

2011 · Alexander N. Pechen, David J. Tannor · [DOI](https://doi.org/10.1103/PhysRevLett.106.120402)

**TLDR.** Explicit Hessian analysis establishes dynamical second-order traps.

**Ответ на вопрос.** The construction yields suboptimal stationary controls with a negative-semidefinite Hessian, including zero control for a Λ-system. Endpoint-map rank failure prevents automatic transfer of kinematic trap-freedom. The paper explicitly leaves genuine local maximality unresolved.

**Цитаты.**

> More research will be required to establish if these points are true traps
>
> — Explicitly limits the result to second-order trapping.

Source: [Conclusion, immediately before Figure 2; HTML line 67.](https://arxiv.org/html/1508.05434).

#### Quantum Control Landscape for a Λ‐atom in the Vicinity of Second‐Order Traps

2012 · Alexander N. Pechen, David J. Tannor · [DOI](https://doi.org/10.1002/ijch.201100165)

**TLDR.** Second-order traps need not be local optima: higher-order ascent directions exist despite difficulties for gradient optimization.

**Ответ на вопрос.** The paper establishes that the previously identified second-order traps for a three-level Λ-system are not genuine local maxima: control variations exist that increase the objective. This increase begins at best at fourth order for weak variations, explaining optimization difficulties without establishing suboptimal local optima. GRAPE and BFGS investigations support the analytical result for the dynamic landscape near the zero control.

**Цитаты.**

> are not local maxima: there exist directions in the space of controls in which the objective grows.
>
> — Explicitly distinguishes second-order trapping from a genuine suboptimal local maximum.

Source: [User-supplied abstract](https://doi.org/10.1002/ijch.201100165).

> The growth of the objective is slow — at best 4th order for weak variations of the control.
>
> — Identifies higher-order escape.

Source: [User-supplied abstract](https://doi.org/10.1002/ijch.201100165).

### Convexity and channel–Stiefel extrema correspondence

A topological correspondence and convexity exclude specified kinematic traps.

#### Quantum channels, complex Stiefel manifolds, and optimization

2025 · Ivan Russkikh, Boris Volkov, Alexander Pechen · [DOI](https://doi.org/10.1007/s11128-025-04782-x)

**TLDR.** Topology and convexity exclude specified kinematic traps.

**Ответ на вопрос.** Continuous convex costs have no suboptimal minima, and concave costs no suboptimal maxima, over all channels and corresponding Stiefel representations. Affine costs have neither. The theorem is kinematic.

**Цитаты.**

> has no local but not global minima (maxima) points
>
> — Convex minimization and concave maximization exclude suboptimal optima.

Source: [arXiv v1, §6, Theorem 8; equivalent statement in v2, §5, Theorem 4](https://arxiv.org/html/2408.09820v1#S6).

> the existence of local but non-global extrema in this case requires further analysis.
>
> — Opposite optimization directions remain outside the theorem.

Source: [arXiv v1, §6, paragraph following the applications of Theorem 8](https://arxiv.org/html/2408.09820v1#S6).

### Absence of critical controls in a Lindblad model

A dynamical theorem excludes critical controls in the stated generic two-level setting.

#### Exploring the transition-probability-control landscape of open quantum systems: Application to a two-level case

2013 · Fei Yang, Shuang Cong, Ruixing Long, Tak-San Ho, Rebing Wu, Herschel Rabitz · [DOI](https://doi.org/10.1103/PhysRevA.88.033420)

**TLDR.** The reported theorem excludes critical controls in a generic two-level Lindblad setting.

**Ответ на вопрос.** The abstract reports no critical points for generic two-level transition-probability landscapes over square-integrable controls. This excludes local extrema in that setting; the precise genericity assumptions and proof were not inspected.

**Цитаты.**

> the control landscape does not possess critical points in the space of square-integrable control fields.
>
> — States the analytical result underlying the exclusion of stationary local extrema and second-order traps in the specified control space.

Source: [Abstract, second sentence](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.88.033420).

### Numerical evidence for unequal gate-synthesis minima

Repeated gate-synthesis searches reveal separated objective-value peaks and control families.

#### Quantum Control Landscapes for Generation of H and T Gates in an Open Qubit with Both Coherent and Environmental Drive

2023 · Vadim N. Petruhanov, Alexander N. Pechen · [DOI](https://doi.org/10.3390/photonics10111200)

**TLDR.** Numerical evidence suggests suboptimal T-gate minima; rigorous existence and trap-freedom remain unestablished.

**Ответ на вопрос.** For an open qubit with coherent and incoherent controls, 1000 randomized GRAPE runs produced two separated infidelity peaks for T-gate objectives using three or four matrices, with corresponding separated control families. This suggests suboptimal local minima in the discretized dynamic control landscape, but does not prove genuine local optimality or establish second-order traps. H-gate objectives and the two-matrix T-gate objective produced single peaks; these observations do not prove trap-freedom, and the two-matrix objective does not guarantee gate closeness.

**Цитаты.**

> This might indicate the possible presence of two isolated minima with different values of the infidelity
>
> — The authors explicitly qualify the inference from numerical peaks.

Source: [Section 5, paragraph following Table 1](https://www.mdpi.com/2304-6732/10/11/1200).

## Paper assignments

| Reference | Paper | Primary cluster | Weight |
|---|---|---|---|
| [1] | Are there Traps in Quantum Control Landscapes? | Singular controls and higher-order escape | 1.0 |
| [2] | Quantum Control Landscape for a Λ‐atom in the Vicinity of Second‐Order Traps | Singular controls and higher-order escape | 1.0 |
| [3] | Quantum channels, complex Stiefel manifolds, and optimization | Convexity and channel–Stiefel extrema correspondence | 1.0 |
| [4] | Exploring the transition-probability-control landscape of open quantum systems: Application to a two-level case | Absence of critical controls in a Lindblad model | 1.0 |
| [5] | Quantum Control Landscapes for Generation of H and T Gates in an Open Qubit with Both Coherent and Environmental Drive | Numerical evidence for unequal gate-synthesis minima | 1.0 |

Each paper has one primary assignment. Weights encode the chosen assignment, not a statistical probability.

## Related Work

The selected papers distinguish genuine suboptimal local extrema from lower-order trapping and numerical evidence. For singular dynamical controls, the complementary analyses in [1, 2] use local variations of the objective to show why a stationary point can obstruct optimization without being a local maximum. The 2011 construction has a negative-semidefinite Hessian at a suboptimal control, but leaves genuine local maximality unresolved [1]; the 2012 analysis finds ascent directions for the specified Λ-system traps, with improvement appearing at fourth order, and therefore rules out local maximality for those examples [2]. The second-order criterion alone is consequently insufficient to establish a true trap. Rigorous exclusion results operate under different assumptions: a homeomorphism and an open quotient map transfer local extrema between the full channel space and its complex Stiefel representation, excluding suboptimal minima of continuous convex objectives and maxima of continuous concave objectives; affine observable objectives admit neither type [3]. This is a kinematic statement, with no automatic extension to physical control fields or restricted reachable channels. In a particular dynamical setting, the 2013 paper reports no critical points for generic two-level Lindblad transition-probability landscapes over square-integrable controls, thereby excluding local extrema there; this result was checked at abstract level only [4]. Numerical gate synthesis supplies a different level of evidence: for an open qubit with coherent and incoherent control, repeated GRAPE searches within the tested piecewise-constant control parametrization produce two separated objective-value peaks for T-gate costs defined by three or four matrices, suggesting minima of unequal quality without proving local optimality [5]. Single peaks for H and for the two-matrix T objective do not prove absence of traps; moreover, the two-matrix criterion does not certify gate closeness [5]. These observations do not contradict [3], because the variables and feasible sets differ. The results surveyed therefore do not provide a rigorous existence proof of genuine suboptimal local extrema: the positive evidence concerns second-order trapping and numerical candidates, while the absence results remain conditional on the objective, optimization direction, and control domain.

[1] Alexander N. Pechen, David J. Tannor (2011). [Are there Traps in Quantum Control Landscapes?](https://doi.org/10.1103/PhysRevLett.106.120402).

[2] Alexander N. Pechen, David J. Tannor (2012). [Quantum Control Landscape for a Λ‐atom in the Vicinity of Second‐Order Traps](https://doi.org/10.1002/ijch.201100165).

[3] Ivan Russkikh, Boris Volkov, Alexander Pechen (2025). [Quantum channels, complex Stiefel manifolds, and optimization](https://doi.org/10.1007/s11128-025-04782-x).

[4] Fei Yang, Shuang Cong, Ruixing Long, Tak-San Ho, Rebing Wu, Herschel Rabitz (2013). [Exploring the transition-probability-control landscape of open quantum systems: Application to a two-level case](https://doi.org/10.1103/PhysRevA.88.033420).

[5] Vadim N. Petruhanov, Alexander N. Pechen (2023). [Quantum Control Landscapes for Generation of H and T Gates in an Open Qubit with Both Coherent and Environmental Drive](https://doi.org/10.3390/photonics10111200).

## Similarity evidence

The 2011 and 2012 Λ-system studies received two positive votes and no negative votes (mean judgment confidence 0.985): both analyze local variations around the same critical controls, with the later work extending the analysis beyond the Hessian. The other eight assessed pairs received two negative votes each. The two papers assigned together to w01 were not cross-compared; they were separated by the orchestrator because their mechanisms differ. Thus the channel theorem, the Lindblad result, and numerical gate synthesis remain singleton groups.

All 18 directed judgments and their rationales are retained in [similarity.json](similarity.json) and `workers/*_judgments.json`. The exchange used four new read-only tasks carrying the same logical assignments; foreign inputs contained findings only.

## RW critique

95/100, PASS. The revised synthesis answers the question, addresses both earlier comments, and has no blocking gaps. The critic verified the channel paper only at abstract level; the reader and orchestrator checked its detailed theorem in the author manuscripts.

Both comments from the first review were addressed: the numerical control parametrization is explicit, and the conclusion directly distinguishes candidate minima from an existence proof. Full review rounds: [rw_critique.json](rw_critique.json).

## Reproducibility and limitations

The seeded partition, extraction, cross-judgments, source provenance, and quotation checks are saved alongside this report. All selected papers are represented. Missing glossary files and the recovered MCP launch error are documented in [run-warnings.json](run-warnings.json); the supplied glossaries were empty. No terminology rules were added.
