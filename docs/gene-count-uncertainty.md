# Ancestral gene-count uncertainty

If N counts present families, E[N] = Σp regardless of dependence. Unobserved margins are outside the corresponding observed-family sum. Focal KO margins sum to **1,297.1554**, ML KO to **2,028.9392** and constrained COG to **793.0463**.

For μ = E[N] and f its fractional part, the sharp minimum variance is f(1−f), attained on adjacent integers. The vector of marginals belongs to a polytope with constraints 0≤p≤1 and floor(μ)≤Σp≤ceil(μ). Its vertices are binary since two fractional entries can be perturbed oppositely, and a sole fractional entry cannot lie on an integer count boundary. A convex combination of vertices yields the desired coupled count. The sharp maximum follows by simultaneously attaining every pair intersection min(pᵢ,pⱼ) with a common uniform variate.

| Configuration | Minimum SD | Independent SD | Maximum SD |
|---|---:|---:|---:|
| Constrained KO | 0.36 | 22.03 | 977.43 |
| ML KO | 0.24 | 26.90 | 1,348.18 |
| Constrained COG | 0.21 | 15.77 | 467.69 |

The independent focal equal-tail reference is 1,254–1,340 families. Common-uniform dependence gives 75–4,048. Both and a probability mixture preserve the same marginal vector. The reported archive provides gene-family reconciliation results and marginal summaries. A cross-family joint sample with biologically meaningful dependence was not identified in the reviewed sources. Translating broad count distributions through a modern regression produces appreciable out-of-range mass. [Distributions](../evidence/gene-count-distributions.tsv) · [Propagation](../evidence/genome-count-propagation.tsv)
