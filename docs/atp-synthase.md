# The four named V/A ATPase components

| Role | KO | COG | Constrained KO | ML KO | Constrained COG |
|---|---|---|---:|---:|---:|
| Catalytic A | K02117 | COG1155 | 97.51% | 94.60% | 84.12% |
| Noncatalytic B | K02118 | COG1156 | 94.20% | 94.76% | 99.32% |
| Membrane stator I | K02123 | COG1269 | 98.80% | 98.56% | 99.41% |
| Membrane rotor K | K02124 | COG0636, broader rotor family | 82.13% | 11.20% | ≤1.34% conditional ceiling |

The named KO core gives **72.64–82.13%** under constrained KO and **0–11.20%** under ML KO. Allowing any member of the COG0636 rotor family as the fourth component gives **0–1.34%** for the permissive COG analog. The V/A-specific event is contained in that broad rotor event in the operational COG comparison. The V/A subset has no separate COG run, and the 1.34% ceiling is conditional on the deposited clustered-family event capturing that ancestry. A–B–I alone has a COG lower bound of approximately 82.85%, placing the broad rotor family at the bottleneck.

The A, B and I FASTA pairs match exactly by accession and sequence (376, 374 and 382 proteins). All **356/356** K02124 entries and **336/336** K02110 entries appear with identical sequence in the **664-member** COG0636 FASTA. Membership Jaccard between K02124 and COG0636 is **0.536**. K02124 has **271 archaeal and 85 bacterial** entries, compared with **275 and 389** in COG0636. Supplementary Data 1 reports 355 in one KO annotation-derived count field. These are raw deposited FASTA membership counts at a distinct processing stage. [Sequence comparison](../evidence/atp-membership.tsv) · [NCBI COG0636](https://www.ncbi.nlm.nih.gov/research/cog/cog/COG0636/) · [KEGG V/A-type module](https://www.kegg.jp/entry/M00159)

The two prokaryote-labelled KO files share 31 protein identifiers. Two K02155 proteins and one K03661 protein account for the remaining three COG members. Both are V-type proteolipid annotations without deposited KO reconciliation margins. The four modal KO files therefore cover all 664 archived COG0636 identifiers. This result describes harmonisation of the deposited family membership. It leaves possible remotely homologous or incompletely annotated families outside the deposited group unresolved. [Rotor membership census](../evidence/atp-rotor-groups.tsv)

The changed taxonomic composition and aggregation of F and V/A rotor homologs are demonstrated. Their separate effects on PP, and the contributions of gene-tree inference, rooting and reconciliation, require controlled reruns with aligned memberships. The constrained versus ML KO change holds with a fixed KO family definition. Ancient shared ATPase ancestry remains a separate line of evidence. The four components represent a named core rather than a full functional ATP synthase.
