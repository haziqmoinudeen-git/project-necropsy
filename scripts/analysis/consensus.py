"""Compare family tables, keeping mapping screens and functional judgments separate."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from probability import bounds, leaves, evaluate

THRESHOLDS = (0.5, 0.75, 0.9, 0.95)
KO = ["constrained_median", "ML_median"]
METHODS = ["focal", "ml", "cog"]
ATP = {"K02117": "COG1155", "K02118": "COG1156", "K02123": "COG1269"}
# Functional-level presence, with an explicitly delimited interpretation.
CURATED = ATP | dict([
    ("K02112", "COG0055"), ("K01878", "COG0752"), ("K01879", "COG0751"),
    ("K01880", "COG0423"), ("K03070", "COG0653"), ("K03076", "COG0201"),
    ("K03073", "COG0690"), ("K03106", "COG0541"), ("K03170", "COG1110"),
    ("K00925", "COG0282"), ("K01499", "COG3252"), ("K00958", "COG2046"),
    ("K19091", "COG1583"), ("K19075", "COG1857"), ("K19115", "COG3649"),
    ("K09002", "COG1337"), ("K19140", "COG1332"), ("K07061", "COG1367"),
])
NON_EQUIVALENT = {
    "K02124": "D: V/A rotor subset inside F and V/A rotor superfamily",
    "K02110": "D: F rotor subset inside F and V/A rotor superfamily",
    "K06281": "D: named large-subunit lineage inside broader NiFe family",
    "K14126": "D: named large-subunit lineage inside broader NiFe family",
    "K00366": "E: nitrite versus sulfite reductase substrate specificity",
    "K00392": "E: nitrite versus sulfite reductase substrate specificity",
    "K00957": "F: sulfate activation and PAPS reduction are different reactions",
    "K00367": "F: annotated nitrate reductase versus a broader dehydrogenase",
    "K01000": "E: related phosphotransferases with different substrates",
    "K01924": "D: MurC plus related Mpl ligases",
    "K03716": "F: deposited broad DNA repair label does not verify substrate",
    "K03569": "D: MreB and actin-like superfamily",
    "K00625": "D: broader phosphotransacetylase cluster",
    "K07016": "C: Cas10 aggregate of Csm1 and Cmr2 lineages",
    "K19076": "C: Cas10 aggregate of Csm1 and Cmr2 lineages",
}
NAMED = set("K06281 K14126 K00175 K00176 K00239 K02594 K02117 K02118 K02123 K02124 K02112 K00367 K00366 K00957 K00958 K00392 K00390 K07012 K07475 K07016 K19076 K07061 K09002 K19075 K19115 K19140 K01000 K01924 K03569 K03106 K03170 K03716".split())


def immutable(node):
    return tuple(map(immutable, node)) if isinstance(node, list) else node


def save(frame, target, name, index=False):
    frame.to_csv(target / f"{name}.tsv", sep="\t", index=index, na_rep="")


def read_sources(source):
    ko = pd.read_table(source / "MOESM4.tsv").set_index("KEGG_ko", verify_integrity=True)
    cog = pd.read_table(source / "MOESM5.tsv").set_index("COG", verify_integrity=True)
    return ko, cog


def mapping_table(ko, cog, fingerprints=None):
    x = ko.rename(columns=dict(zip(KO, METHODS))).join(
        cog[["PP", "Modal_KEGG_ko", "sequences_in_modal_KEGG",
             "arc_domain_prop", "bac_domain_prop"]].add_prefix("cog_"), on="COG")
    x["reciprocal"] = x.index == x.cog_Modal_KEGG_ko
    x["candidate_KOs_per_COG"] = x.COG.map(x.COG.value_counts()).astype("Int64")
    # This screen uses accessions only indirectly via published aggregate fields.
    # It is deliberately reported as a candidate screen, with a separate reviewed cohort.
    x["screen"] = (
        x.reciprocal & x.COG_perc.eq(1) & x.candidate_KOs_per_COG.eq(1)
        & x.sequences.eq(x.cog_sequences_in_modal_KEGG)
        & np.isclose(x.arc_domain_prop, x.cog_arc_domain_prop, rtol=0, atol=1e-12)
        & np.isclose(x.bac_domain_prop, x.cog_bac_domain_prop, rtol=0, atol=1e-12)
        & ~x.index.isin(NON_EQUIVALENT)
    )
    x["class"] = np.select(
        [x.COG.isna(), x.cog_PP.isna(), x.candidate_KOs_per_COG.fillna(0).gt(1), x.screen],
        ["G: unmapped", "F: modal COG probability unavailable",
         "C candidate: multiple KO modal assignments", "reciprocal overlap screen"],
        default="F: functional equivalence unresolved",
    )
    for key, label in NON_EQUIVALENT.items():
        x.loc[key, "class"] = label
    for key, value in CURATED.items():
        assert x.loc[key, "COG"] == value and pd.notna(x.loc[key, "cog_PP"]), (key, value)
        x.loc[key, "class"] = "A: reviewed functional component"
    x["reviewed"] = x.index.isin(CURATED)
    x["fasta_match"] = False
    if fingerprints is not None:
        identical = fingerprints[fingerprints.same_fingerprint].set_index("ko").cog
        x["fasta_match"] = (x.COG == identical.reindex(x.index)) & ~x.index.isin(NON_EQUIVALENT)
    x["comparable"] = x.reviewed | x.fasta_match
    promote = ~x.reviewed & x.fasta_match
    x.loc[promote, "class"] = "A: identical deposited FASTA fingerprint, homolog group"
    x["cog"] = x.cog_PP.where(x.comparable)
    x["cog_screen"] = x.cog_PP.where(x.screen)
    x["both_domains"] = x.arc_domain_prop.ge(.01) & x.bac_domain_prop.ge(.01)
    x["strict"] = x.Probable_and_sampling_threshold_met.astype(bool)
    x["named"] = x.index.isin(NAMED)
    x["change_ml_minus_focal"] = x.ml - x.focal
    change = x[METHODS].dropna()
    x["p_min"] = change.min(axis=1)
    x["p_max"] = change.max(axis=1)
    x["p_range"] = x.p_max - x.p_min
    return x


def consensus(x):
    output = []
    for cohort, group in {
        "all_KOs": x, "both_domains": x[x.both_domains], "main_text_named": x[x.named],
        "reviewed": x[x.reviewed], "fasta_identical": x[x.fasta_match], "reciprocal_overlap_screen": x[x.screen],
    }.items():
        pp = group[METHODS].copy()
        if cohort == "reciprocal_overlap_screen":
            pp["cog"] = group.cog_screen
        complete = pp.dropna()
        for threshold in THRESHOLDS:
            hit = pp.ge(threshold)
            all_three = complete.ge(threshold).all(axis=1)
            focal = int(hit.focal.sum())
            focal_complete = int(complete.focal.ge(threshold).sum())
            output.append(dict(
                cohort=cohort, threshold=threshold, n_rows=len(group),
                n_focal_observed=pp.focal.count(), n_focal_strong=focal,
                n_focal_ml_observed=pp[["focal", "ml"]].dropna().shape[0],
                n_focal_ml=int((hit.focal & hit.ml).sum()),
                n_focal_cog_observed=pp[["focal", "cog"]].dropna().shape[0],
                n_focal_cog=int((hit.focal & hit.cog).sum()),
                n_ml_cog=int((hit.ml & hit.cog).sum()),
                n_complete=len(complete), n_focal_complete_strong=focal_complete,
                n_focal_strong_incomplete=focal-focal_complete,
                one_complete=int(complete.ge(threshold).sum(axis=1).eq(1).sum()),
                two_complete=int(complete.ge(threshold).sum(axis=1).eq(2).sum()),
                n_three=int(all_three.sum()),
                three_pct_inclusive=100*all_three.sum()/focal if focal else np.nan,
                three_pct_complete=100*all_three.sum()/focal_complete if focal_complete else np.nan,
            ))
    return pd.DataFrame(output)


def topology(x, architectures):
    targeted = [immutable(row["tree"]) for key, row in architectures.items()
                if not key.startswith(("M0", "COG", "Organism"))]
    components = set().union(*(set(leaves(t)) for t in targeted))
    bottlenecks = {name for tree in targeted
                   for name in set(leaves(tree))
                   if not evaluate(tree, set(leaves(tree)) - {name})}
    rows = []
    strata = {"all_reconstructed": x.focal.notna() | x.ml.notna(), "focal_strict": x.strict,
              "main_text_named": x.named, "targeted_system_leaves": x.index.isin(components),
              "mandatory_in_a_targeted_event": x.index.isin(bottlenecks), "both_domains": x.both_domains}
    for label, mask in strata.items():
        d = x.loc[mask, ["focal", "ml"]].dropna()
        delta = d.ml - d.focal
        for threshold in THRESHOLDS:
            a, b = d.focal.ge(threshold), d.ml.ge(threshold)
            rows.append(dict(cohort=label, threshold=threshold, cohort_rows=int(mask.sum()), paired=len(d),
                             pearson=d.focal.corr(d.ml), spearman=d.focal.corr(d.ml, method="spearman"),
                             mean_abs=delta.abs().mean(), median_abs=delta.abs().median(),
                             rmse=np.sqrt(delta.pow(2).mean()), delta_q025=delta.quantile(.025),
                             delta_q975=delta.quantile(.975), retained=int((a & b).sum()),
                             union=int((a | b).sum()), down=int((a & ~b).sum()), up=int((~a & b).sum()),
                             down_to_below_half=int((a & d.ml.lt(.5)).sum()),
                             up_from_below_half=int((d.focal.lt(.5) & b).sum()),
                             jaccard=(a & b).sum()/(a | b).sum() if (a | b).any() else np.nan))
    d = x[x.both_domains]
    a, b = d.focal.ge(.75), d.ml.ge(.75)
    rows.append(dict(cohort="historical_strict", threshold=.75, retained=int((a&b).sum()),
                     union=int((a|b).sum()), down=int((a&~b).sum()), up=int((~a&b).sum()),
                     jaccard=(a&b).sum()/(a|b).sum()))
    reversals = x[x.index.isin(components | NAMED)].copy()
    reversals["mandatory_in_a_targeted_event"] = reversals.index.isin(bottlenecks)
    reversals["absolute_change"] = reversals.change_ml_minus_focal.abs()
    reversals["architectures"] = [
        ",".join(k for k, v in architectures.items() if not k.startswith("M0")
                 and ident in leaves(immutable(v["tree"]))) for ident in reversals.index]
    return pd.DataFrame(rows), reversals.sort_values("absolute_change", ascending=False)


def joint(x, cog, architectures):
    rows = []
    margins = {c: x[c].dropna().to_dict() for c in METHODS[:2]}
    cogs = cog.PP.dropna().to_dict()
    lookup = x.loc[x.comparable, "COG"].to_dict()
    assert len(lookup.values()) == len(set(lookup.values()))


    def map_tree(node):
        if isinstance(node, str):
            return lookup.get(node, "unresolved:" + node)
        return (node[0], *(map_tree(child) for child in node[1:]))

    for ident, architecture in architectures.items():
        tree = immutable(architecture["tree"])
        if ident.startswith("COG_"):
            configs = {"cog_analog": (tree, cogs)}
        else:
            mapped = map_tree(tree)
            configs = {mode: (tree, probabilities) for mode, probabilities in margins.items()}
            configs["cog"] = (mapped, cogs)
        for name, (event, pp) in configs.items():
            unknown = sorted(set(leaves(event)) - pp.keys())
            lower, upper, method, cert_lo, cert_hi = bounds(event, pp)
            rows.append(dict(architecture=ident, method=name, lower=lower, upper=upper,
                             unknown=len(unknown), unknown_families=",".join(unknown),
                             calculation=method, lower_certificate=cert_lo,
                             upper_certificate=cert_hi, event=json.dumps(event, separators=(",", ":"))))
    return pd.DataFrame(rows)


def aggregate_joint(j, inventory):
    d = j[j.method.isin(METHODS)].pivot(index="architecture", columns="method",
                                         values=["lower", "upper", "unknown"])
    d.columns = [f"{kind}_{method}" for kind, method in d.columns]
    d["cog_complete"] = d.unknown_cog.eq(0)
    d["three_complete"] = d[[f"unknown_{c}" for c in METHODS]].eq(0).all(axis=1)
    for kind in ("lower", "upper"):
        d[f"two_{kind}"] = d[[f"{kind}_{c}" for c in METHODS[:2]]].min(axis=1)
        d[f"three_{kind}_partial"] = d[[f"{kind}_{c}" for c in METHODS]].min(axis=1)
        d[f"three_{kind}_complete"] = d[f"three_{kind}_partial"].where(d.three_complete)
    claims = inventory.join(d, on="architecture_id")
    rows = []
    for key, group in claims[claims["class"] != "X"].groupby("class"):
        for t in THRESHOLDS:
            rows.append(dict(claim_class=key, threshold=t, all_claims=len(group),
                             two_ko_operational=int(group.lower_focal.notna().sum()),
                             complete_three=int(group.three_complete.eq(True).sum()),
                             strong_focal=int(group.lower_focal.ge(t).sum()),
                             strong_ml=int(group.lower_ml.ge(t).sum()),
                             strong_both_ko=int(group.two_lower.ge(t).sum()),
                             strong_focal_cog_partial=int((group.lower_focal.ge(t)&group.lower_cog.ge(t)).sum()),
                             strong_three_partial=int(group.three_lower_partial.ge(t).sum()),
                             strong_three_complete=int(group.three_lower_complete.ge(t).sum()),
                             focal_upper_le=int(group.upper_focal.le(t).sum()),
                             ml_upper_le=int(group.upper_ml.le(t).sum())))
    return d, claims, pd.DataFrame(rows)


def count_uncertainty(x, cog, target):
    rows, distribution = [], []
    for label, p in [("focal", x.focal), ("ml", x.ml), ("cog", cog.PP)]:
        p = np.sort(p.dropna().to_numpy())
        n = p.size
        mean = p.sum()
        fraction = mean % 1
        independent = np.array([1.0])
        for value in p:
            independent = np.convolve(independent, [1-value, value])
        common = np.diff(np.r_[0., p, 1.])[::-1]
        balanced = np.zeros(n+1)
        balanced[int(mean):int(mean)+2] = [1-fraction, fraction]
        for model, mass in {"independent": independent, "comonotone": common,
                            "balanced": balanced, "half_independent_half_comonotone": (independent+common)/2}.items():
            values = np.arange(n+1)
            quantiles = np.searchsorted(mass.cumsum(), [.025, .5, .975])
            rows.append(dict(method=label, dependence=model, families=n, mean=mean,
                             variance=mass @ (values-mean)**2, q025=quantiles[0],
                             median=quantiles[1], q975=quantiles[2]))
            distribution.extend(zip([label]*(n+1), [model]*(n+1), values, mass))
    save(pd.DataFrame(rows), target, "gene-count-summary")
    save(pd.DataFrame(distribution, columns=["method", "dependence", "count", "mass"]),
         target, "gene-count-distributions")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplements", type=Path)
    parser.add_argument("architectures", type=Path)
    parser.add_argument("claim_inventory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fingerprints", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    ko, cog = read_sources(args.supplements)
    x = mapping_table(ko, cog, pd.read_table(args.fingerprints) if args.fingerprints else None)
    architectures = json.loads(args.architectures.read_text())
    inventory = pd.read_table(args.claim_inventory)
    top, reversals = topology(x, architectures)
    save(top, args.output, "topology-sensitivity")
    columns = ["focal", "ml", "change_ml_minus_focal", "absolute_change", "mandatory_in_a_targeted_event",
               "named", "architectures", "strict"]
    save(reversals[columns], args.output, "ranked-reversals", index=True)
    cols = ["focal", "ml", "cog", "cog_screen", "COG", "class", "reviewed", "fasta_match", "comparable", "screen", "reciprocal",
            "candidate_KOs_per_COG", "COG_perc", "COG_freq", "alternative_COGs", "sequences",
            "cog_Modal_KEGG_ko", "cog_sequences_in_modal_KEGG", "arc_domain_prop", "bac_domain_prop",
            "cog_arc_domain_prop", "cog_bac_domain_prop", "both_domains", "strict", "named",
            "p_min", "p_max", "p_range"]
    save(x[cols], args.output, "harmonised-function-mappings", index=True)
    save(consensus(x), args.output, "consensus-support")
    count_uncertainty(x, cog, args.output)
    j = joint(x, cog, architectures)
    # The public numerical table omits bulk KEGG-derived definitions.
    archive_only = j.architecture.str.startswith(("M0", "Organism_")) | j.architecture.isin({
        "PPP_either", "Glycolysis_or_gluconeogenesis", "Purine_benchmark", "Pyrimidine_benchmark",
    })
    public = j.copy()
    public.loc[archive_only, ["event", "unknown_families", "lower_certificate", "upper_certificate"]] = ""
    save(public, args.output, "joint-probability-bounds")
    d, claims, census = aggregate_joint(j, inventory)
    save(d, args.output, "architecture-robustness", index=True)
    save(claims, args.output, "claim-evidence-matrix")
    save(census, args.output, "claim-census")


if __name__ == "__main__":
    main()
