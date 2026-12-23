<picture>
  <source media="(prefers-color-scheme: dark)" srcset="branding/readme-banner.svg">
  <img alt="Project Necropsy" src="branding/readme-banner.svg">
</picture>

# Project Necropsy

### A computational forensic audit of LUCA’s ancestral genome, physiological architecture and ecological reconstruction

**Haziq Moinudeen and Alp Duygu**<br>
University College London

*A reconstructed organism is only as credible as the evidence supporting its reconstruction.*

Project Necropsy is an independent mathematical and computational audit of the ancestral genome, physiological architecture and ecological reconstruction presented in Moody et al. (2024), *The nature of the last universal common ancestor and its impact on the early Earth system*, in *Nature Ecology & Evolution*. [Read the paper](https://doi.org/10.1038/s41559-024-02461-1)

Our companion investigation, Project Clockbreak, examined the statistical and numerical foundations of the published molecular chronology. Project Necropsy investigates a separate and equally fundamental question. **What kind of organism does the deposited molecular evidence actually support?**

The age of an ancestral population cannot establish its genome size, physiological complexity, metabolic capabilities or ecological impact. Each conclusion requires independent evidence. We reproduce the authors’ genome prediction procedure, examine the statistical meaning of its uncertainty, test the ancestral gene-family reconstruction across their own analytical configurations, and derive sharp mathematical bounds on the simultaneous presence of components required for specified physiological systems.

The investigation exposes substantial discrepancies between the precision and confidence of the published biological interpretation and the support available from the deposited numerical evidence. These findings remain independently relevant if a corrected molecular dating analysis recovers an age near 4.2 Ga. [Project Clockbreak](https://github.com/haziqmoinudeen-git/project-clockbreak) · [HADEAN CLOCK](https://doi.org/10.6084/m9.figshare.35355685)

**Contents**<br>
[I. Genome size](#i-reproducing-a-genome-size-estimate-does-not-establish-a-biological-minimum) · [II. Topology](#ii-global-correlation-conceals-consequential-instability-in-the-ancestral-gene-repertoire) · [III. Consensus](#iii-how-much-of-the-ancestral-reconstruction-survives-the-authors-own-sensitivity-analyses) · [IV. ATP synthase](#iv-the-named-atp-synthase-core-is-profoundly-reconstruction-dependent) · [V. Acetogenesis](#v-acetogenesis-and-biochemical-sufficiency) · [VI. Pathway completeness](#vi-pathway-completeness-and-joint-support) · [VII. Physiology](#vii-the-physiological-reconstruction-that-survives) · [VIII. Ecology](#viii-environmental-capacity-and-ancestral-ecological-impact) · [IX. Scope of reassessment](#ix-the-cumulative-scope-of-scientific-reassessment)<br>
[Scientific verification](#scientific-verification) · [Reproduction](#reproduce-the-findings) · [Related investigations](#related-investigations) · [Citation and open access](#citation-and-open-access)

## Principal findings

| Scientific question | Verified result | Evidence |
|---|---|---|
| Does the genome model support a 2.5 Mb biological minimum? | The historical LOESS reproduces **2.746 Mb and 2,657 proteins**. Its nominal 95% fitted-mean intervals cover the individual values of **17/129 nearby held-out genomes (13.18%)** for each outcome. **57/129** observed genomes are below 2.49 Mb. The local empirical reference is **1.773–4.371 Mb** and **1,803–4,063 proteins**. Order and phylum blocking give similar size ranges. The historical COG fit gives **1.564 Mb** and the ML KO count gives **4.748 Mb** under the same KO regression. | [Genome prediction](docs/genome-prediction.md) |
| Which stringent families survive all three configurations? | At 0.75, **289/399** survive both KO topologies, **118/399** survive focal KO and comparable COG, and **95/399 (23.81%)** meet all three. The three-way complete-case result is **95/158 (60.13%)**. The other **241/399** have unresolved three-way comparability. | [Consensus reconstruction](docs/consensus-reconstruction.md) |
| Does the named V/A ATP synthase core survive? | The four named components have conditional joint bounds of **72.64–82.13%** under constrained KO and **0–11.20%** under ML KO. The wider COG rotor family contains every deposited K02124 protein. Its **1.34%** margin gives a conditional ceiling for the narrower COG event. | [ATP synthase](docs/atp-synthase.md) |
| What supports acetogenesis? | The reference acetogen module has upper compatibility **1.50% / 1.56%** across the two KO topologies. A union of specified WLP necessary subsets has bounds **0–10.10% / 0–52.02%**. An alternative ATP-forming acetate reaction has a much stronger component signal, while the WLP bottleneck persists. | [Acetogenesis](docs/acetogenesis.md) |
| How many physiological claims survive? | **9/13** explicit functional groups have numerical proxies. **3/9** have lower bounds ≥75% in both KO topologies. **1/2** fully comparable functional proxies meets this threshold in all three configurations (**1/13** inclusive). Among **155** matched reference modules, **107** have focal upper bounds ≤10%. | [Physiological support](docs/physiological-support.md) |
| Which ecological conclusions carry through? | Published H₂ anchors imply a conditional **0.70 × 10¹² mol acetate-C yr⁻¹** external reductant ceiling under full access, zero escape and the stated stoichiometry. Recycling changes gross throughput. The proposed LUCA-attributed productivity and partner interactions depend on physiology, fluxes and community composition. | [Ecological reconstruction](docs/ecological-reconstruction.md) |

![Comparison of molecular support across reconstruction choices](figures/svg/01-reconstruction.svg)

[Figure captions and source tables](docs/figures.md) · [Claim–evidence register](evidence/finding-register.tsv)

---

## I. Reproducing a genome-size estimate does not establish a biological minimum

Moody et al. describe LUCA as possessing a genome of at least approximately 2.5 Mb, encoding around 2,600 proteins. This is an important biological conclusion. It places LUCA within the genomic size range of modern prokaryotes and forms part of the evidential basis for reconstructing it as a relatively complex cellular organism.

We independently reproduce the historical genome prediction procedure and recover a fitted estimate of approximately **2.746 Mb and 2,657 proteins**. The calculation itself is reproducible. Its interpretation as a biological minimum is the problem.

The published regression confidence limits describe uncertainty in the fitted conditional mean at specified gene-family counts. The headline endpoints also incorporate selected simulated counts. An individual prediction requires a different quantity, the distribution of genome sizes among organisms with the corresponding gene-family count. Increasing the number of observations can make the estimated conditional mean more precise without reducing the biological dispersion of individual observations around it. A narrow confidence interval around the fitted mean therefore cannot establish a correspondingly narrow prediction interval for an individual ancestral genome.

We demonstrate the magnitude of this distinction using the authors’ original 700-genome reference population. Among 129 nearby modern genomes evaluated through held-out cross-validation, the nominal 95% fitted-mean intervals contain only **17 individual observations for each outcome**, corresponding to **13.18% coverage**. This measures individual coverage when those intervals are applied to genomes. The nominal 95% level refers to the fitted mean.

Furthermore, **57 of the 129 modern genomes** have genome sizes below 2.49 Mb. The same reference relationship used to infer the proposed ancestral minimum thus includes many observed modern genomes below that endpoint.

| Quantity | Empirical residual-based reference interval |
|---|---:|
| Genome size | 1.773–4.371 Mb |
| Protein count | 1,803–4,063 proteins |

Holding out complete taxonomic orders and phyla produces similar genome-size ranges. The empirical intervals are modern reference intervals. Applying them to LUCA would require assumptions about how the modern relationship transports to an ancestral population.

The prediction is further sensitive to the upstream gene-family inference.

| Reconstruction | Fitted genome-size estimate |
|---|---:|
| Constrained KO, historical count | 2.746 Mb |
| Constrained COG, historical count | 1.564 Mb |
| Maximum-likelihood KO, alternative count under the historical KO regression | 4.748 Mb |

The COG-based estimate is more than one million base pairs below the focal KO estimate. Applying the historical KO regression to the alternative species topology yields a substantially larger estimate. A modern-sized ancestral genome remains possible. **Reproducing the fitted estimate establishes neither an individual biological minimum nor the precision attributed to LUCA’s genome size.**

![Historical LOESS fit, fitted-mean interval and individual residual-based reference interval](figures/svg/09-genome-prediction.svg)

[Genome prediction audit](docs/genome-prediction.md) · [Predictive validation](evidence/genome-cross-validation.tsv) · [Gene-count uncertainty](docs/gene-count-uncertainty.md)

---

## II. Global correlation conceals consequential instability in the ancestral gene repertoire

Moody et al. perform ancestral reconstruction under two alternative species-tree topologies and describe the resulting gene-family reconstructions as very similar. We reproduce the reported Pearson correlation to its stated precision, **r = 0.6720275**, across **7,465 paired KO probabilities**.

Correlation across thousands of gene families measures aggregate association. The biological interpretation depends on whether particular combinations of components retain support when reconstruction assumptions change.

At the authors’ stringent probability threshold of 0.75, before applying the both-domain sampling filter:

- **235** KO families fall from at least 0.75 to below it.
- **640** KO families rise from below 0.75 to at least 0.75.

Thus **875** family classifications change at this threshold. After applying both the probability threshold and the published both-domain sampling requirement, the stringent repertoires share **289 families** out of a union of **838**. Their Jaccard similarity is approximately **0.345**.

These discrepancies are particularly consequential when they involve indispensable catalytic, structural or membrane-coupling components. Agreement concerning hundreds of other components cannot compensate for instability in a required component of a particular system. **The reported global association does not establish the robustness of the reconstructed physiological identity.**

![Paired ancestral probabilities across the two KO topologies with consequential reversals highlighted](figures/svg/03-global-local.svg)

[Topology dependence](docs/topology-dependence.md) · [Ranked probability reversals](evidence/ranked-reversals.tsv) · [Family-definition sensitivity](docs/family-definition-sensitivity.md)

---

## III. How much of the ancestral reconstruction survives the authors’ own sensitivity analyses?

The original investigation provides three relevant reconstruction configurations.

1. Constrained species topology with KEGG Orthology (KO) families.
2. Maximum-likelihood species topology with KO families.
3. Constrained species topology with Clusters of Orthologous Genes (COG) families.

These configurations test sensitivity to the evolutionary tree and to the definition of ancestral gene families. We harmonise comparable homolog groups and molecular components using the deposited annotations, sequence membership and reviewed functional correspondences.

| Sensitivity requirement | Stringent focal families retaining support |
|---|---:|
| Both KO topologies | 289/399 |
| Focal KO and comparable COG | 118/399 |
| All three configurations | 95/399 |

Demonstrated three-method survival is **23.81%** of the original stringent focal repertoire. Of the **158** focal families for which complete three-way comparison is available, **95** retain support under all three configurations, or **60.13%**. The remaining **241** lack completed three-way comparability. Their ancestral status remains unresolved by this comparison.

The audit thus demonstrates sensitivity among comparable families and shows how much of the focal repertoire has yet to receive a complete robustness assessment. Increasing the support threshold produces progressively smaller demonstrated consensus sets.

| Probability threshold | Focal families | Three-way survivors |
|---|---:|---:|
| 0.50 | 676 | 183 |
| 0.75 | 399 | 95 |
| 0.90 | 181 | 36 |
| 0.95 | 95 | 8 |

These are observed consensus counts with the same both-domain sampling rule. They quantify support under the tested methods and available mappings. The distinction matters because the published biological interpretation concerns an integrated organism, whose systems require particular combinations of components. **Strong support under a selected reconstruction does not establish robustness across defensible alternatives.**

![Three-method consensus attrition across probability thresholds with denominators](figures/svg/04-consensus-attrition.svg)

[Consensus reconstruction](docs/consensus-reconstruction.md) · [Harmonised family mappings](evidence/harmonised-function-mappings.tsv) · [Threshold sensitivity](evidence/consensus-support.tsv)

---

## IV. The named ATP synthase core is profoundly reconstruction-dependent

Moody et al. report strong support for four specific components of a V/A-type ATP synthase architecture.

- **K02117**, catalytic A subunit.
- **K02118**, noncatalytic B subunit.
- **K02123**, membrane-associated I/a subunit.
- **K02124**, membrane rotor K/c subunit.

Together these components help support the interpretation of ancestral membrane-associated energy conversion and modern-like cellular organisation. Under the focal constrained KO reconstruction, the mathematical bounds for simultaneous presence of the four named components are **72.64–82.13%**. Changing only the species topology yields **0–11.20%**. The membrane-coupling component K02124 loses approximately **70.93 percentage points** of ancestral presence support.

The COG comparison exposes a further discrepancy. All **356** deposited K02124 proteins are contained in the **664-member** COG0636 family, which also includes F-type rotor homologs. The reported ancestral presence probability for the broader family is approximately **1.34%**. If the broader and narrower groups are interpreted as nested ancestral events within the COG reconstruction, the broader margin supplies a conditional upper ceiling for the narrow V/A rotor event. The KO and COG reconciliations supply separate model outputs, so this ceiling does not constitute a shared calibrated posterior.

The discrepancy requires explanation before the favourable focal result can support the named architecture confidently. A simpler ancestral ATP synthase remains possible, and independent evolutionary evidence supports the antiquity of ATPase subunits. Establishing the architecture and function attributed to LUCA additionally requires evidence that its specified components were present together. **The named ATP synthase core loses its strong joint support under the authors’ own alternative topology.**

![ATP synthase component probabilities with the broad COG rotor ceiling](figures/svg/05-atp-core.svg)

[ATP synthase audit](docs/atp-synthase.md) · [Sequence-membership verification](evidence/atp-membership.tsv) · [Joint probability bounds](evidence/joint-probability-bounds.tsv)

---

## V. Acetogenesis and biochemical sufficiency

Acetogenic metabolism is central to the published interpretation. It provides a route from ancestral gene content to carbon fixation, energy conservation, acetate production and interactions within a proposed Hadean microbial ecosystem. Establishing that route requires appropriately connected biochemical reactions.

A complete Wood–Ljungdahl pathway (WLP) requires a carbonyl branch and an appropriate methyl-group supply for acetyl-CoA assembly. Evidence for acetate production from available acetyl-CoA leaves open whether LUCA could generate that acetyl-CoA by fixing carbon. The presence of selected homologs also leaves open whether electron transfer and energy conservation were integrated into the pathway.

We recover the deposited completeness scores for the matched reference modules and establish sharp conditional compatibility bounds for specified biochemical architectures.

| Molecular architecture | Constrained KO upper bound | ML KO upper bound |
|---|---:|---:|
| Reference acetogen module M00618 | 1.50% | 1.56% |
| Archaeal methyl-branch proxy | 8.59% | 9.56% |
| Canonical acetate kinase architecture | 7.46% | 1.56% |
| Rnf energy-conservation architecture | 1.56% | 13.93% |
| Ech energy-conservation architecture | 1.82% | 2.50% |
| Permissive union of specified bacterial and archaeal WLP necessary subsets | 10.10% | 52.02% |

The complete reference acetogen architecture has an upper compatibility bound of approximately 1.5% under either topology. An alternative acetate-producing reaction has substantially stronger component support, with joint lower bounds of **51.48% and 88.45%**. This strengthens the evidence for acetate production from available acetyl-CoA under the specified route. The preceding carbon-fixation architecture and its methyl-supply bottlenecks remain unresolved.

Alternative ancestral biochemistry remains possible. For an alternative to strengthen the quantitative case, its reactions and molecular prerequisites must be specified and supported by the evidence. **Strong evidence for separate components cannot substitute for support for a connected and biochemically sufficient metabolic system.**

![Joint upper compatibility bounds for acetogenesis pathway and energy-conservation benchmarks](figures/svg/06-acetogenesis.svg)

[Acetogenesis audit](docs/acetogenesis.md) · [Biochemical architectures and bottlenecks](evidence/joint-probability-bounds.tsv) · [Alternative pathway analysis](evidence/acetogenesis-alternatives.tsv)

---

## VI. Pathway completeness and joint support

Suppose a molecular system requires three indispensable components, A, B and C. Their probability of simultaneous presence satisfies

**P(A ∩ B ∩ C) ≤ min(P(A), P(B), P(C)).**

This bound requires no assumption of statistical independence. If two components have ancestral presence probabilities of 99% and the third indispensable component has a probability of 1%, simultaneous presence cannot exceed 1% under a coherent joint interpretation of the marginals. Two of the three components would still pass a conventional presence threshold, so the pathway could receive a favourable component-completeness score.

The distinction is particularly important for systems with many steps, alternative enzymes and interconnected biochemical requirements. We implement sharp bounds using analytical Fréchet inequalities and Boolean-constrained linear programming, independently verified by exhaustive enumeration for small architectures. The analysis includes specified alternative enzyme routes. Where deposited values are family-wise summaries from separate reconciliation runs, the bounds express mathematical compatibility conditional on those values. Estimating a joint posterior directly would require suitable joint samples.

We independently reproduce all four historical completeness scores for **155 of 172** deposited reference modules. Among the 155 matched modules:

| Focal joint upper bound | Number | Proportion |
|---|---:|---:|
| ≤1% | 53 | 34.19% |
| ≤5% | 87 | 56.13% |
| ≤10% | 107 | 69.03% |
| ≤25% | 120 | 77.42% |
| ≤50% | 134 | 86.45% |

These percentages concern reference architectures included in the deposited completeness table. The explicit functional claims are assessed separately in Section VII. The module results show how a component-completeness score and simultaneous presence can yield different pictures of the same reconstruction. **A catalogue of individually supported components does not establish a functional molecular system.**

![Historical pathway completeness against joint upper compatibility for matched reference modules](figures/svg/07-completeness.svg)

[Pathway completeness](docs/pathway-completeness.md) · [Mathematical foundations](docs/mathematical-foundations.md) · [Reference module support](evidence/joint-probability-bounds.tsv)

---

## VII. The physiological reconstruction that survives

We independently inventory **46 publication-linked claim and qualification groups**.

- 13 explicit functional claims.
- 11 molecular-presence claims.
- 2 molecular architecture or completeness claims.
- 15 suggested physiological capabilities.
- 5 negative or uncertain claims.

Nine of the 13 explicit functional claim groups can be represented by defensible numerical molecular proxies. Three of those nine achieve a joint lower bound of at least 75% across both KO topologies.

Two functional proxies have complete comparable three-way evidence. Of those two, one meets the same threshold in all three configurations. The dTMP synthesis proxy achieves a robust lower bound of approximately **92.13%**. The remaining groups fall below the specified robustness threshold or lack sufficient comparable evidence. This result identifies how much of the explicit claim inventory has demonstrated strong positive joint support under the tested specifications. The number of capabilities LUCA actually possessed remains unknown.

The analysis also identifies convincing positive signals. Selected hydrogenase and Cas effector-associated components retain strong joint lower support under both KO topologies. The alternative glycyl-tRNA synthetase architectures achieve a joint lower bound of at least **85.59%** across all three comparable configurations.

These positive results show that the method distinguishes molecular systems with substantial support from those that are weakly supported or unresolved. For a physiological interpretation, the relevant question is whether the evidence supports the specified molecular requirements together.

![Ranked joint compatibility for explicit functional proxies and matched reference modules](figures/svg/08-support-landscape.svg)

[Physiological claim inventory](evidence/physiological-claim-inventory.tsv) · [Physiological support matrix](evidence/claim-evidence-matrix.tsv) · [Joint probability bounds](evidence/joint-probability-bounds.tsv)

---

## VIII. Environmental capacity and ancestral ecological impact

The publication extends the molecular reconstruction into an account of LUCA’s possible impact on the early Earth system. The ecological scenarios depend on substrate access, environmental energy fluxes, physiological capabilities, community composition and interactions between hypothetical ancestral populations.

Our independent arithmetic reconstruction shows that the published contemporary hydrogen input anchors imply a conditional external reductant ceiling of approximately **0.70 × 10¹² mol acetate-C per year**, assuming full substrate access, zero escape and the stated reaction stoichiometry. Nutrient availability and recycling further constrain the ecological scenarios. For example, lightning supplies approximately **2.1%** of nitrogen demand in the examined burial-budget scenario.

These results quantify environmental and stoichiometric constraints. Realising the estimated fluxes would require the corresponding physiological architecture. Hydrogen availability and the thermodynamic possibility of acetogenesis do not independently establish that LUCA generated the productivity attributed to it. A plausible microbial ecosystem still requires evidence about the identities and activities of its members.

Ecological attribution inherits uncertainty from the upstream physiological reconstruction. Geochemical feasibility alone cannot resolve that uncertainty. **An environment capable of sustaining a metabolism does not establish that LUCA possessed that metabolism or generated its proposed ecological consequences.**

![Conditional ecological throughput and reductant retention across recycling assumptions](figures/svg/11-ecological-dependencies.svg)

[Ecological reconstruction](docs/ecological-reconstruction.md) · [Dependency analysis](docs/failure-propagation.md) · [Ecological calculations](evidence/ecological-scenarios.tsv)

---

## IX. The cumulative scope of scientific reassessment

Project Necropsy identifies several distinct inferential problems that cannot be resolved through a single numerical correction.

| Published inference | Necessary reassessment |
|---|---|
| Ancestral genome minimum | Individual predictive uncertainty and interpretation |
| Ancestral gene repertoire | Species topology and gene-family-definition sensitivity |
| Molecular machinery | Claim-specific joint support and architectural equivalence |
| Metabolic identity | Biochemical sufficiency and alternative reaction routes |
| Ecological impact | Physiological prerequisites and ecological attribution |

These concerns are separate from the molecular dating problems documented in Project Clockbreak. A corrected chronology near 4.2 Ga would leave the minimum genome size unresolved. Reproduction of the genome regression leaves a separate question about the robustness of the gene repertoire. Evidence for selected ATPase components leaves a separate biochemical test of acetogenesis. Support for particular reactions still leaves the proposed ecosystem to be established.

The cumulative issue is whether each link in the chain from molecular data to ancestral chronology, genome, physiology and ecological impact warrants the confidence of the published interpretation. Reproducing a headline result verifies one part of that chain.

![Inferential routes from genome calibration, family assignment, molecular support and environmental fluxes to scientific reassessment](figures/svg/12-repair-scope.svg)

[Repair scope](docs/repair-scope.md) · [Scientific dependency graph](data/derived/dependency-graph.json) · [Complete claim–evidence matrix](evidence/claim-evidence-matrix.tsv)

---

## Scientific verification

The versioned scientific archive contains the mathematical derivations, input provenance, generating scripts and independent verification implementations.

- 25 reproduced scientific evidence tables.
- 12 publication-quality figures in SVG, PDF and PNG.
- 646 joint-bound evaluations and 8 additional acetate-route evaluations.
- 343 numerical verification checks and 6 passing scientific unit tests.
- 749 verified historical checksum entries, 20 verified upstream input hashes and 126 verified release-file hashes.
- Successful reproduction from a clean checkout.

[Verification report](docs/verification.md) · [Numerical verification results](evidence/verification-results.tsv) · [Release manifest](MANIFEST.sha256)

## Reproduce the findings

### Immediate verification

In a checkout with Python 3.12, install the dependencies and run FAST to check the curated evidence and file digests offline.

```sh
python -m pip install -r requirements.txt
bash scripts/reproduce.sh fast
```

### Retrieve the original scientific inputs and run full reproduction

FULL uses R 4.4.2 and curl. It retrieves Nature Supplementary Data 1–3 and uses byte ranges to obtain the selected Figshare archive members. For the KEGG definitions, authorised academic users can run the acquisition command below. A matching local definition TSV can also be supplied, as described in the reproduction guide. Exact replay requires the audited snapshot.

```sh
mkdir -p /tmp/necropsy-inputs
python scripts/acquisition/modules.py /tmp/necropsy-inputs/definitions.tsv --academic
bash scripts/reproduce.sh full /tmp/necropsy-inputs /tmp/necropsy-results
```

### Regenerate the figures

```sh
bash scripts/reproduce.sh figures
```

[Full reproduction guide](REPRODUCE.md) · [Input provenance and hashes](data/README.md)

## Related investigations

### Project Clockbreak

A mathematical and computational audit of the molecular chronology of the last universal common ancestor. Clockbreak documents chronology-derived evolutionary rate priors, extreme effective temporal prior concentration, posterior dependence on the imposed geological ceiling, and demonstrable defects in the numerical likelihood approximation used in the historical dating analysis. [Project Clockbreak](https://github.com/haziqmoinudeen-git/project-clockbreak)

### HADEAN CLOCK

*Ancient protein divergence challenges a Hadean origin of life* investigates ancestral molecular divergence, independently benchmarked evolutionary rates and the chronological feasibility of pre-LUCA protein evolution. [HADEAN CLOCK on Figshare](https://doi.org/10.6084/m9.figshare.35355685) · [HADEAN CLOCK on GitHub](https://github.com/haziqmoinudeen-git/HADEAN-CLOCK)

Together, these investigations examine distinct evidential foundations of contemporary LUCA reconstruction.

## Citation and open access

**Haziq Moinudeen**<br>
UCL Elizabeth Garrett Anderson Institute for Women’s Health

**Alp Duygu**<br>
UCL Department of Chemistry

University College London

Cite Project Necropsy using the version or commit identifier corresponding to the evidence consulted. The software is MIT-licensed. Original scientific text and figures are licensed under CC BY 4.0. Eligible original numerical calculations and derived data are released under CC0. Third-party material retains its original terms.

[Citation metadata](CITATION.cff) · [Software licence](LICENSE) · [Content licence](LICENSE-CONTENT) · [Data licence](LICENSE-DATA) · [Third-party notices](THIRD_PARTY_NOTICES.md)
