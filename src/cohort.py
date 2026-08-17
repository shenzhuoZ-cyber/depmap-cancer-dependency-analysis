"""Genotype-cohort definitions (mutation anchors and ARID1A status)."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Mutation-anchor configuration (from the authoritative five-layer filter)
# ---------------------------------------------------------------------------
MIN_DP = 30
MIN_VAF = 0.05
MAX_GNOMAD_AF = 0.01
REVEL_THRESHOLD = 0.50
CADD_THRESHOLD = 20.0

ONCOGENES = {
    "KRAS", "NRAS", "HRAS", "BRAF", "EGFR", "ERBB2", "PIK3CA",
    "ALK", "ROS1", "RET", "MET", "MYC", "MYCN", "CDK4", "MDM2",
    "CTNNB1", "IDH1", "IDH2", "FGFR1", "FGFR2", "FGFR3",
}

TUMOR_SUPPRESSORS = {
    "TP53", "RB1", "APC", "PTEN", "NF1", "NF2", "SMAD4",
    "CDKN2A", "CDKN2B", "BRCA1", "BRCA2", "ARID1A", "ARID2",
    "STK11", "KEAP1", "VHL", "TSC1", "TSC2", "ATM", "ATRX",
    "BAP1", "FBXW7",
}

KNOWN_CANCER_GENES = ONCOGENES | TUMOR_SUPPRESSORS

HOTSPOT_PATTERNS: dict[str, list[str]] = {
    "KRAS": [r"p\.?G12[A-Z]", r"p\.?G13[A-Z]", r"p\.?Q61[A-Z]"],
    "NRAS": [r"p\.?G12[A-Z]", r"p\.?G13[A-Z]", r"p\.?Q61[A-Z]"],
    "HRAS": [r"p\.?G12[A-Z]", r"p\.?G13[A-Z]", r"p\.?Q61[A-Z]"],
    "BRAF": [r"p\.?V600E", r"p\.?V600K"],
    "EGFR": [r"p\.?L858R", r"p\.?T790M", r"p\.?G719[A-Z]", r"p\.?L861Q"],
    "PIK3CA": [r"p\.?E542K", r"p\.?E545K", r"p\.?H1047R", r"p\.?H1047L"],
    "IDH1": [r"p\.?R132[A-Z]"],
    "IDH2": [r"p\.?R140[A-Z]", r"p\.?R172[A-Z]"],
    "CTNNB1": [r"p\.?S33[A-Z]", r"p\.?S37[A-Z]", r"p\.?T41[A-Z]", r"p\.?S45[A-Z]"],
}

LOF_KEYWORDS = [
    "frameshift", "frame_shift", "stop_gained", "stop_lost", "start_lost",
    "splice_acceptor", "splice_donor", "splice_site", "nonsense",
    "translation_start_site",
]

MISSENSE_KEYWORDS = ["missense", "missense_mutation", "protein_altering"]


@dataclass
class AnchorConfig:
    min_dp: int = MIN_DP
    min_vaf: float = MIN_VAF
    max_gnomad_af: float = MAX_GNOMAD_AF
    revel_threshold: float = REVEL_THRESHOLD
    cadd_threshold: float = CADD_THRESHOLD
    keep_missing_gnomad: bool = True


def is_hotspot(gene: str, protein_change: str) -> bool:
    if not protein_change or pd.isna(protein_change):
        return False
    text = str(protein_change).replace(" ", "")
    for pat in HOTSPOT_PATTERNS.get(gene, []):
        if re.search(pat, text, re.IGNORECASE):
            return True
    return False


def is_lof(consequence: str) -> bool:
    if not consequence or pd.isna(consequence):
        return False
    text = str(consequence).lower()
    return any(k in text for k in LOF_KEYWORDS)


def is_missense(consequence: str) -> bool:
    if not consequence or pd.isna(consequence):
        return False
    text = str(consequence).lower()
    return any(k in text for k in MISSENSE_KEYWORDS)


def _parse_sift(value) -> bool:
    if value is None or pd.isna(value):
        return False
    text = str(value).lower()
    return text.startswith("deleterious")


def _parse_polyphen(value) -> bool:
    if value is None or pd.isna(value):
        return False
    text = str(value).lower()
    return text.startswith("probably_damaging") or text.startswith("possibly_damaging")


def classify_anchor(
    gene: str,
    consequence: str,
    protein_change: str,
    revel: float | None = None,
    cadd: float | None = None,
    sift: str | None = None,
    polyphen: str | None = None,
) -> str:
    """Return likely_effect following the authoritative infer_likely_effect order."""
    hotspot = is_hotspot(gene, protein_change)
    lof = is_lof(consequence)
    missense = is_missense(consequence)
    support = int(_parse_sift(sift)) + int(_parse_polyphen(polyphen))
    if revel is not None and revel >= REVEL_THRESHOLD:
        support += 1
    if cadd is not None and cadd >= CADD_THRESHOLD:
        support += 1
    layer3 = lof or (missense and support >= 1) or ((not missense) and support >= 1)
    if hotspot and gene in ONCOGENES:
        return "likely_GOF_hotspot_oncogene"
    if gene in TUMOR_SUPPRESSORS and lof:
        return "likely_LOF_tumor_suppressor"
    if hotspot:
        return "known_hotspot_effect_context_dependent"
    if gene in ONCOGENES and missense:
        return "oncogene_missense_candidate"
    if gene in TUMOR_SUPPRESSORS and layer3:
        return "tumor_suppressor_damaging_candidate"
    if layer3:
        return "functional_damaging_candidate"
    return "unknown"


def five_layer_filter(df: pd.DataFrame, config: AnchorConfig | None = None) -> pd.DataFrame:
    """Apply the five-layer strict filter to a variant table.

    Expected columns (aliases tolerated): sample_id/model id, gene, consequence,
    protein_change, dp, vaf, gnomad_af, revel, cadd.
    """
    cfg = config or AnchorConfig()
    out = df.copy()

    def col(*names: str) -> str:
        for n in names:
            if n in out.columns:
                return n
        default = names[0]
        if default not in out.columns:
            out[default] = np.nan
        return default

    c_conseq = col("consequence", "Consequence", "Variant_Classification", "variant_class")
    c_gene = col("gene", "HugoSymbol", "Gene", "SYMBOL")
    c_protein = col("protein_change", "ProteinChange", "HGVSp_Short", "protein_change_str")
    c_dp = col("dp", "DP", "t_depth", "total_depth")
    c_vaf = col("vaf", "VAF", "t_alt_freq", "variant_allele_fraction")
    c_gnomad = col("gnomad_af", "gnomAD_AF", "gnomAD_AF_adj", "gnomad_AF")
    c_revel = col("revel", "REVEL", "RevelScore", "revel_score")
    c_cadd = col("cadd", "CADD", "CADD_PHRED", "cadd_phred")
    c_sift = col("sift", "SIFT", "SIFT_score", "sift_score")
    c_polyphen = col("polyphen", "PolyPhen", "Polyphen", "polyphen_score")

    out["pass_layer1_technical_qc"] = (
        pd.to_numeric(out[c_dp], errors="coerce").fillna(0) >= cfg.min_dp
    ) & (
        pd.to_numeric(out[c_vaf], errors="coerce").fillna(0) >= cfg.min_vaf
    )
    out["pass_layer2_functional_impact"] = out[c_conseq].map(
        lambda s: is_lof(s) or is_missense(s)
    )
    sift = pd.to_numeric(out[c_sift], errors="coerce") if c_sift else pd.Series(np.nan, index=out.index)
    polyphen = pd.to_numeric(out[c_polyphen], errors="coerce") if c_polyphen else pd.Series(np.nan, index=out.index)
    revel = pd.to_numeric(out[c_revel], errors="coerce")
    cadd = pd.to_numeric(out[c_cadd], errors="coerce")
    out["is_lof_consequence"] = out[c_conseq].map(is_lof)
    out["is_missense_consequence"] = out[c_conseq].map(is_missense)
    out["sift_deleterious"] = out[c_sift].map(_parse_sift) if c_sift else False
    out["polyphen_damaging"] = out[c_polyphen].map(_parse_polyphen) if c_polyphen else False
    out["revel_deleterious"] = revel.ge(cfg.revel_threshold).fillna(False)
    out["cadd_deleterious"] = cadd.ge(cfg.cadd_threshold).fillna(False)
    out["deleterious_support_count"] = (
        out["sift_deleterious"].astype(int)
        + out["polyphen_damaging"].astype(int)
        + out["revel_deleterious"].astype(int)
        + out["cadd_deleterious"].astype(int)
    )
    out["pass_layer3_deleterious_prediction"] = (
        out["is_lof_consequence"]
        | (out["is_missense_consequence"] & out["deleterious_support_count"].ge(1))
        | ((~out["is_missense_consequence"]) & out["deleterious_support_count"].ge(1))
    )
    gnomad = pd.to_numeric(out[c_gnomad], errors="coerce")
    if cfg.keep_missing_gnomad:
        out["pass_layer4_population_rare"] = gnomad.isna() | gnomad.lt(cfg.max_gnomad_af)
    else:
        out["pass_layer4_population_rare"] = gnomad.notna() & gnomad.lt(cfg.max_gnomad_af)
    out["is_known_cancer_gene"] = out[c_gene].str.upper().isin(KNOWN_CANCER_GENES)
    out["is_known_hotspot"] = out.apply(
        lambda r: is_hotspot(str(r[c_gene]).upper(), str(r[c_protein])), axis=1
    )
    out["pass_layer5_cancer_knowledge"] = (
        out["is_known_cancer_gene"] | out["is_known_hotspot"]
    )
    out["pass_all_five_layers"] = (
        out["pass_layer1_technical_qc"]
        & out["pass_layer2_functional_impact"]
        & out["pass_layer3_deleterious_prediction"]
        & out["pass_layer4_population_rare"]
        & out["pass_layer5_cancer_knowledge"]
    )
    out["pass_functional_exploratory_candidate"] = (
        out["pass_layer1_technical_qc"]
        & out["pass_layer2_functional_impact"]
        & out["pass_layer3_deleterious_prediction"]
        & out["pass_layer4_population_rare"]
    )
    out["likely_effect"] = out.apply(
        lambda r: classify_anchor(
            str(r[c_gene]).upper(),
            str(r[c_conseq]),
            str(r[c_protein]),
            None if pd.isna(revel[r.name]) else float(revel[r.name]),
            None if pd.isna(cadd[r.name]) else float(cadd[r.name]),
            None if c_sift not in out.columns or pd.isna(out.loc[r.name, c_sift]) else str(out.loc[r.name, c_sift]),
            None if c_polyphen not in out.columns or pd.isna(out.loc[r.name, c_polyphen]) else str(out.loc[r.name, c_polyphen]),
        ),
        axis=1,
    )
    return out


def build_anchor_features(df: pd.DataFrame) -> pd.DataFrame:
    """Build anchor_feature labels (e.g., BRAF_pV600E, BRCA2_LOF) from filtered variants."""
    out = df.copy()
    c_gene = "gene" if "gene" in out.columns else "HugoSymbol"
    c_protein = "protein_change" if "protein_change" in out.columns else "HGVSp_Short"
    out["anchor_priority"] = np.select(
        [
            out["is_known_hotspot"],
            out["is_known_cancer_gene"] & out["pass_layer3_deleterious_prediction"],
            out["pass_layer3_deleterious_prediction"],
        ],
        ["tier1_known_hotspot", "tier2_functional_cancer_gene", "tier3_functional_candidate"],
        default="other",
    )
    gene = out[c_gene].astype(str).str.upper()
    protein = out[c_protein].astype(str).str.replace(r"\s+", "", regex=True)
    effect = out["likely_effect"]
    feature = np.where(
        out["is_known_hotspot"],
        gene + "_p" + protein.str.extract(r"p\.?([A-Za-z0-9]+)", expand=False).fillna(protein),
        np.where(effect.str.startswith("likely_LOF"), gene + "_LOF", gene + "_FUNCTIONAL_MUT"),
    )
    out["anchor_feature"] = feature
    return out


# ---------------------------------------------------------------------------
# ARID1A status definition (authoritative rules)
# ---------------------------------------------------------------------------
LOF_MUTATION_TERMS = [
    "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
    "damaging_splice_site", "frameshift", "frameshift_variant", "nonsense",
    "stop_gained", "start_lost", "Translation_Start_Site",
    "splice_acceptor_variant", "splice_donor_variant", "transcript_ablation",
]

AMBIGUOUS_MUTATION_TERMS = [
    "Missense_Mutation", "missense", "missense_variant", "In_Frame_Del",
    "In_Frame_Ins", "inframe_deletion", "inframe_insertion", "Nonstop_Mutation",
    "unknown", "splice_region",
]

NEUTRAL_MUTATION_TERMS = [
    "Silent", "synonymous", "synonymous_variant", "intron_variant",
    "3_prime_UTR_variant", "5_prime_UTR_variant", "UTR",
]


def assign_arid1a_status(
    mutation_df: pd.DataFrame,
    model_ids: list[str] | None = None,
    gene: str = "ARID1A",
) -> pd.DataFrame:
    """Assign loss / WT / ambiguous / missing status for one gene.

    Expected mutation columns: model id, gene, consequence (Variant_Classification).
    """
    if mutation_df.empty:
        return pd.DataFrame(columns=["cell_line_id", "ARID1A_status"])
    id_col = next((c for c in ["ModelID", "DepMap_ID", "model_id", "sample_id"] if c in mutation_df.columns), mutation_df.columns[0])
    gene_col = next((c for c in ["HugoSymbol", "gene", "Gene"] if c in mutation_df.columns), "gene")
    conseq_col = next(
        (c for c in ["Variant_Classification", "consequence", "Consequence", "variant_classification"] if c in mutation_df.columns),
        "consequence",
    )
    mut = mutation_df[mutation_df[gene_col].astype(str).str.upper().eq(gene)].copy()
    mut["_conseq"] = mut[conseq_col].astype(str)

    def status_for_conseq(s: str) -> str:
        if any(t.lower() in s.lower() for t in LOF_MUTATION_TERMS):
            return "loss"
        if any(t.lower() in s.lower() for t in AMBIGUOUS_MUTATION_TERMS):
            return "ambiguous"
        if any(t.lower() in s.lower() for t in NEUTRAL_MUTATION_TERMS):
            return "neutral"
        return "ambiguous"

    mut["_status"] = mut["_conseq"].map(status_for_conseq)
    per_model = (
        mut.groupby(id_col)["_status"]
        .agg(lambda s: "loss" if "loss" in set(s) else ("ambiguous" if "ambiguous" in set(s) else "neutral"))
        .rename("ARID1A_status")
        .reset_index()
    )
    per_model[id_col] = per_model[id_col].astype(str).str.strip()
    if model_ids is not None:
        all_models = pd.DataFrame({id_col: [str(m).strip() for m in model_ids]})
        merged = all_models.merge(per_model, on=id_col, how="left")
        merged["ARID1A_status"] = merged["ARID1A_status"].fillna("missing")
    else:
        merged = per_model.copy()
        merged["ARID1A_status"] = merged["ARID1A_status"].replace({"neutral": "WT"})
    merged = merged.rename(columns={id_col: "cell_line_id"})
    merged.loc[merged["ARID1A_status"].eq("neutral"), "ARID1A_status"] = "WT"
    return merged[["cell_line_id", "ARID1A_status"]]


def cohort_exclusivity(labels: pd.Series, positive: str, negative: str) -> bool:
    """Return True when positive and negative labels are mutually exclusive."""
    pos = set(labels[labels == positive])
    neg = set(labels[labels == negative])
    return pos.isdisjoint(neg)
