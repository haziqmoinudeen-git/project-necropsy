# Acetogenesis and biochemical sufficiency

The carbonyl branch furnishes a carbonyl group and acetyl-CoA synthase couples it with a methyl donor and CoA. A viable physiology further needs available substrates and cofactors, electron transfer, a suitable acetate output reaction and sufficient usable energy. Support for the individual named hydrogenase components and for carbonyl assembly is uneven across methods. In the two KO configurations the archaeal carbonyl proxy has bounds **32.44–65.85%** and **91.84–97.77%**. [Joint evidence](../evidence/joint-probability-bounds.tsv)

| Conditional event | Focal KO upper | ML KO upper |
|---|---:|---:|
| Reference acetogen module M00618 | 1.50% | 1.56% |
| Archaeal methyl branch proxy | 8.59% | 9.56% |
| Canonical acetate kinase route | 7.46% | 1.56% |
| Rnf components | 1.56% | 13.93% |
| Ech components | 1.82% | 2.50% |
| Specified bacterial or archaeal WLP necessary subsets | 10.10% | 52.02% |
| WLP plus either acetate reaction plus Rnf or Ech | 3.38% | 16.43% |

The broader WLP branch union has lower zero under each topology. Treating ADP-forming acetate–CoA ligase as the heteromeric K01905+K22224 or fused K24012 alternative gives molecular lower bounds of **51.48%** and **88.45%**. K24012 is unobserved and therefore unconstrained in the upper-bound calculation. Including the acetate alternative leaves the WLP upper bounds at 10.10% and 52.02%. This is a documented route from acetyl-CoA to acetate and ATP. Its existence in extant organisms does not establish which donor, cofactor or energy regime applied to LUCA. [Alternative calculation](../evidence/acetogenesis-alternatives.tsv) · [Acetate metabolism in anaerobic Archaea](https://pmc.ncbi.nlm.nih.gov/articles/PMC4500148/) · [ADP-forming KEGG family](https://www.kegg.jp/entry/K24012)

The Rnf/Ech benchmark tests two documented ion-conserving approaches. A distinct methylene-THF reduction-associated mechanism has experimental support in a modern acetogen. Its ancestral orthology, electron-transfer partners and coupling event are unresolved here. The combination bounds describe the listed necessary subsets. Ancestral bypasses, cofactor acquisition and external methyl supply require separately specified evidence. [Rnf/Ech bioenergetics](https://www.nature.com/articles/nrmicro3365) · [Additional energy conservation mechanism](https://doi.org/10.1128/spectrum.01385-22)
