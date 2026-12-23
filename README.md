<picture>
  <source media="(prefers-color-scheme: dark)" srcset="branding/readme-banner.svg">
  <img alt="Project Necropsy" src="branding/readme-banner.svg">
</picture>

A computational forensic audit of LUCA’s ancestral genome, physiological architecture and ecological reconstruction in [Moody et al. (2024)](https://doi.org/10.1038/s41559-024-02461-1).

*A reconstructed organism is only as credible as the evidence supporting its reconstruction.*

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

## Evidence and reproduction

- [Claim–evidence register](evidence/finding-register.tsv), [46 publication-linked groups and four contextual benchmarks](evidence/claim-evidence-matrix.tsv), and [figure captions and sources](docs/figures.md).
- [Mathematical foundations](docs/mathematical-foundations.md), [independent numerical checks](docs/verification.md), and [reproduction commands](REPRODUCE.md).
- [Scientific repair scope](docs/repair-scope.md) and [inferential dependencies](docs/failure-propagation.md).

The audit uses deposited family probabilities, modern-genome calibration and conditional biochemical and environmental models. Its central numerical results can be evaluated independently of the corrected absolute chronology.

[Project Clockbreak](https://github.com/haziqmoinudeen-git/project-clockbreak/tree/980c43333dad343eaf667595a0b0ee1f37358d3e) audits chronological inference, temporal priors, boundary dependence and likelihood approximations. [Hadean Clock](https://doi.org/10.6084/m9.figshare.35355685) examines evolutionary rate benchmarks and ancient protein divergence.

[How to cite](CITATION.cff) · [Third-party notices](THIRD_PARTY_NOTICES.md)
