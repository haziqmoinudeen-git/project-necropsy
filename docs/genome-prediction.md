# Genome prediction and the proposed 2.5 Mb minimum

The historical fit gives **2.745675 Mb and 2,657.118 proteins** at 1,298.25 KO families. The abstract describes the genome as at least approximately 2.5 Mb. The regression supports a fitted conditional mean among sampled modern prokaryotes, with additional assumptions needed to transport it to LUCA. The deposited implementation combines fitted-mean uncertainty with selected simulated count endpoints. An individual minimum would require an estimate of the lower tail of individual variation and a defensible ancestral transport assumption. [Moody et al., Abstract, Methods and Extended Data Figs. 5–6](https://doi.org/10.1038/s41559-024-02461-1).

## Historical fit and individual variation

The 700-genome training table contains 350 sampled archaeal and 350 bacterial genomes. Default R quadratic LOESS uses a span of 0.75. At the lower input count of 1,255, the mean interval starts at **2.494 Mb** and approximately **2,451 proteins**. At 1,340 the upper mean endpoint is **2.988 Mb** and approximately **2,855 proteins**. The fitted residual scales are **0.784 Mb** and **641 proteins**. An independent direct weighted quadratic fit at the focal count checks the historical surface interpolation within 0.005 Mb and five proteins. [Point fits](../evidence/genome-prediction-results.tsv) · [verification](../evidence/verification-results.tsv)

| Held-out split within ±150 KOs | Genome RMSE | Genome residual reference | Protein residual reference | Genome fitted-mean interval coverage of individuals |
|---|---:|---:|---:|---:|
| Stratified ten-fold | 0.608 Mb | 1.773–4.371 Mb | 1,803–4,063 | 17/129 |
| Order blocked | 0.615 Mb | 1.784–4.367 Mb | 1,815–4,085 | 15/129 |
| Phylum blocked | 0.623 Mb | 1.787–4.379 Mb | 1,801–4,085 | 16/129 |
| Domain blocked | 0.637 Mb | 1.635–4.128 Mb | 1,465–4,243 | 19/129 |

The residual references add the 2.5th and 97.5th held-out residual percentiles to the historical focal fit. Their empirical scope is nearby modern genomes. Of the 129 observed genomes in the same window, **57 fall below 2.49 Mb** and **60 fall below 2,451 proteins**. In ten-fold validation, the fitted-mean intervals cover 17/129 individual values for each response. This exercise measures the consequence of applying a fitted-mean interval to individuals. Its nominal 95% level refers to the fitted conditional mean. [Cross-validation](../evidence/genome-cross-validation.tsv)

Order and phylum blocks use deposited taxonomy, separately within each domain. Unclassified orders are grouped by phylum. The two extreme genomes outside the training interpolation range in ten-fold replay are excluded from the global residual summary. Local windows retain all 129 predictions. Fold membership is fixed by the stated random seed for the stratified design. [Fitting and validation code](../scripts/analysis/genome.R)

## Model, lineage and count sensitivity

Linear, natural cubic spline and LOESS fits at spans 0.50, 0.75 and 1.00 provide fit sensitivity. Training on each domain separately tests the genomic calibration across lineages. An order-cluster bootstrap gives a 2.604–2.874 Mb percentile interval for the fitted mean from 250 draws. This is a model sensitivity exercise using contemporary genomes. [Model fits](../evidence/genome-prediction-results.tsv) · [order bootstrap](../evidence/genome-order-bootstrap.tsv) · [residual diagnostics](../evidence/genome-residual-diagnostics.tsv)

An independent linear-spline quantile fit with 420 training, 140 calibration and 140 test observations gives 1.719–3.837 Mb at the focal count. Test coverage is 130/140 overall and 19/23 nearby. The calibration order statistic was zero in this split, so the interval remained the same. This single split illustrates limited local calibration and samples genomes as rows. Taxonomic distribution shifts are examined separately by blocking. [Quantile calibration](../evidence/genome-quantile-calibration.tsv)

Expected family counts from the deposited margins are **1,297.16 constrained KO**, **2,028.94 ML KO**, and **793.05 constrained COG**. The historical COG simulation point (790.37) produces **1.564 Mb**, while the ML KO expectation produces **4.748 Mb** under the KO fit. LOESS predictions at the count expectation and averages over an assumed count distribution are reported separately. Under comonotone dependence about **7.99%** of focal KO and **14.47%** of ML KO count mass falls outside the observed genome-fit domain. The reported prediction summaries in this scenario condition on in-range mass. No biological mixture weights are assigned to topologies or family definitions. [Count propagation](../evidence/genome-count-propagation.tsv) · [count uncertainty](gene-count-uncertainty.md)

LUCA could have had a genome size in the modern prokaryotic range. The historical point prediction, contemporary residual dispersion and method sensitivity support reassessment of the specific individual lower bound and its use as evidence for a particular degree of cellular complexity.
