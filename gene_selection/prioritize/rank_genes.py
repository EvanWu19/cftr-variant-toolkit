"""Rank human genes for the order in which gene-variant-toolkit takes them on.

    python prioritize/rank_genes.py fetch            # download the five public inputs
    python prioritize/rank_genes.py rank             # write the ranking and its checks

The method is documented in docs/GENE_SELECTION.md; this file is its only implementation.
Every number that enters the score is measured for every gene from a public, dated file,
and is a count most genes have. Sparse resources -- a dedicated database, functional
assays, an expert panel -- exist for a few hundred genes at most; they decide WHAT is
built for a gene (the `truth_sets` column) and feed the pilot coverage rule, but they do
not move a gene up or down the order.

Inputs (all fetched by `fetch`, stamped in `inputs.release.json`):

    MANE.GRCh38.vX.summary.txt.gz   NCBI/EMBL-EBI   the gene universe, chromosome, strand
    variant_summary.txt.gz          NCBI ClinVar    per-variant classifications
    gene2pubmed.gz                  NCBI Gene       gene -> PubMed links
    target-genes (JSON)             MaveDB API      functional-assay score sets per gene
    resources.tsv                   this repo       dedicated databases, terms checked by hand

Outputs, in prioritize/out/:

    gene_ranking.tsv        one row per eligible gene, every measure and the final rank
    rank_changes.tsv        genes whose batch changed since the previous run (maintenance)
    sensitivity.tsv         how far the order moves under other weightings
    pilot_set.tsv           the first genes, chosen by the coverage rule
    inputs.release.json     URL, Last-Modified, size and sha256 of every input
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"          # gitignored: downloads
OUT = HERE / "out"          # committed: small, derived from public-domain / CC0 inputs
RESOURCES = HERE / "resources.tsv"

NCBI = "https://ftp.ncbi.nlm.nih.gov"
MANE_DIR = f"{NCBI}/refseq/MANE/MANE_human/current/"
INPUTS = {
    "variant_summary.txt.gz": f"{NCBI}/pub/clinvar/tab_delimited/variant_summary.txt.gz",
    "gene2pubmed.gz": f"{NCBI}/gene/DATA/gene2pubmed.gz",
    "mavedb_target_genes.json": "https://api.mavedb.org/api/v1/target-genes",
}

# ── The method's parameters. Changing any of these changes the published order, so a
# change here needs a METHOD_VERSION bump and a CHANGELOG entry (docs/GENE_SELECTION.md,
# "Maintenance rule"). ───────────────────────────────────────────────────────────────────
METHOD_VERSION = "1.0.0"
# A PubMed record linked to more genes than this is a bulk annotation (a genome paper, a
# large screen), not attention paid to any one gene, and is dropped before counting.
MAX_GENES_PER_PMID = 100
# Review statuses that mark a ClinVar record as curated by an expert panel.
EXPERT_STATUS = {"reviewed by expert panel", "practice guideline"}
# The three axes and the measures inside each. A gene's axis score is the mean percentile
# rank of that axis's measures; its priority is the weighted mean of the three axis scores.
AXES = {
    "demand":    ["n_submissions", "n_unresolved"],
    "attention": ["n_pubs"],
    "readiness": ["n_limiting_class"],
}
WEIGHTS = {"demand": 1.0, "attention": 1.0, "readiness": 1.0}
# Work batches, by final rank.
BATCHES = [(25, "batch 1"), (100, "batch 2"), (500, "batch 3"), (2000, "batch 4")]
# Pilot coverage rule: the cases the first genes must cover between them.
EXPERT_TIER_MIN = 50        # expert-panel records needed to call the tier usable
PRIMARY_CHROMS = {f"NC_0000{i:02d}" for i in range(1, 25)}   # 1-22, X, Y


# ── fetch ───────────────────────────────────────────────────────────────────────────────
def _download(url: str, dest: Path) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "gene-variant-toolkit"})
    h = hashlib.sha256()
    with urllib.request.urlopen(req, timeout=600) as r, open(dest, "wb") as f:
        modified = r.headers.get("Last-Modified", "")
        while chunk := r.read(1 << 20):
            f.write(chunk)
            h.update(chunk)
    return {"url": url, "last_modified": modified, "bytes": dest.stat().st_size,
            "sha256": h.hexdigest()}


def fetch() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    listing = urllib.request.urlopen(MANE_DIR, timeout=60).read().decode()
    names = sorted(set(re.findall(r"MANE\.GRCh38\.v[0-9.]+\.summary\.txt\.gz", listing)))
    if len(names) != 1:
        raise RuntimeError(f"expected one MANE summary in {MANE_DIR}, found {names}")
    stamps = {}
    for name, url in {names[0]: MANE_DIR + names[0], **INPUTS}.items():
        print(f"fetching {name} ...", flush=True)
        stamps[name] = _download(url, RAW / name)
    (RAW / "inputs.release.json").write_text(json.dumps(stamps, indent=2))


def _stamp_existing() -> dict:
    """Release stamps for inputs already in raw/, when `fetch` was not what put them there."""
    path = RAW / "inputs.release.json"
    if path.exists():
        return json.loads(path.read_text())
    stamps = {}
    for p in sorted(RAW.iterdir()):
        if p.name in INPUTS or p.name.startswith("MANE."):
            h = hashlib.sha256()
            with open(p, "rb") as f:
                while chunk := f.read(1 << 20):
                    h.update(chunk)
            stamps[p.name] = {"url": INPUTS.get(p.name, MANE_DIR + p.name),
                              "last_modified": "", "bytes": p.stat().st_size,
                              "sha256": h.hexdigest()}
    return stamps


# ── the gene universe ───────────────────────────────────────────────────────────────────
def load_mane() -> pd.DataFrame:
    """One row per gene with a MANE Select transcript on a primary GRCh38 chromosome."""
    path = next(RAW.glob("MANE.GRCh38.v*.summary.txt.gz"))
    m = pd.read_csv(path, sep="\t", dtype=str)
    m = m[m["MANE_status"] == "MANE Select"].copy()
    m = m[m["GRCh38_chr"].str.split(".").str[0].isin(PRIMARY_CHROMS)]
    m["gene_id"] = m["#NCBI_GeneID"].str.replace("GeneID:", "", regex=False)
    m["chrom"] = (m["GRCh38_chr"].str.extract(r"NC_0000(\d\d)")[0].astype(int)
                  .map(lambda n: {23: "X", 24: "Y"}.get(n, str(n))))
    m["gene_length"] = m["chr_end"].astype(int) - m["chr_start"].astype(int) + 1
    out = m[["symbol", "gene_id", "HGNC_ID", "chrom", "chr_strand", "gene_length",
             "Ensembl_Gene", "Ensembl_nuc", "RefSeq_nuc"]].rename(
        columns={"HGNC_ID": "hgnc_id", "chr_strand": "strand", "Ensembl_Gene": "ensembl_gene",
                 "Ensembl_nuc": "mane_ensembl", "RefSeq_nuc": "mane_refseq"})
    if out["symbol"].duplicated().any():
        raise ValueError("duplicate symbols in MANE Select")
    return out.reset_index(drop=True)


# ── ClinVar ─────────────────────────────────────────────────────────────────────────────
_NAME_GENE = re.compile(r"^[A-Z]{2}_\d+(?:\.\d+)?\(([^)]+)\):")
_MISSENSE = re.compile(r"\(p\.([A-Z][a-z]{2})\d+([A-Z][a-z]{2})\)$")


def classify(sig: str) -> str:
    """ClinVar's germline classification, collapsed to plp / blb / vus / conflict / other.

    Text after the first ';' is a modifier ("Pathogenic; risk factor") and is ignored.
    Low-penetrance pathogenic calls count as plp. Conflicting is its own class and is
    never counted as pathogenic or benign.
    """
    s = str(sig).split(";")[0].strip().lower()
    if s.startswith("conflicting"):
        return "conflict"
    if s.startswith(("pathogenic", "likely pathogenic")):
        return "plp"
    if s.startswith(("benign", "likely benign")):
        return "blb"
    if s.startswith("uncertain"):
        return "vus"
    return "other"


def clinvar_counts() -> tuple[pd.DataFrame, dict]:
    """Per-gene counts from variant_summary, GRCh38 rows, one row per allele.

    A variant is assigned to the gene its HGVS name is written against -- the symbol in
    'NM_000492.4(CFTR):c...' -- and not to every gene in GeneSymbol. ClinVar lists a variant
    under each gene whose span it falls in, so TTN's variants are also reported for
    TTN-AS1 and ATM's for C11orf65; counting by the name's gene assigns each once. A name
    without a transcript falls back to GeneSymbol when that names exactly one gene, and
    is otherwise left unassigned (multi-gene deletions and duplications).
    """
    cols = ["#AlleleID", "Name", "GeneSymbol", "ClinicalSignificance", "Assembly",
            "ReviewStatus", "NumberSubmitters"]
    parts, seen, n_rows, n_unassigned = [], 0, 0, 0
    for chunk in pd.read_csv(RAW / "variant_summary.txt.gz", sep="\t", usecols=cols,
                             dtype=str, chunksize=500_000):
        chunk = chunk[chunk["Assembly"] == "GRCh38"]
        n_rows += len(chunk)
        gene = chunk["Name"].str.extract(_NAME_GENE)[0]
        single = ~chunk["GeneSymbol"].str.contains(";", na=True) & (chunk["GeneSymbol"] != "-")
        gene = gene.fillna(chunk["GeneSymbol"].where(single))
        n_unassigned += int(gene.isna().sum())
        cls = chunk["ClinicalSignificance"].map(classify)
        mis = chunk["Name"].str.extract(_MISSENSE)
        missense = mis[0].notna() & (mis[1] != "Ter") & (mis[0] != mis[1])
        parts.append(pd.DataFrame({
            "allele_id": chunk["#AlleleID"], "symbol": gene, "cls": cls,
            "missense": missense,
            "expert": chunk["ReviewStatus"].str.strip().str.lower().isin(EXPERT_STATUS),
            "submitters": pd.to_numeric(chunk["NumberSubmitters"], errors="coerce").fillna(0),
        }).dropna(subset=["symbol"]))
        seen += 1
    v = pd.concat(parts, ignore_index=True).drop_duplicates("allele_id")
    classified = v["cls"] != "other"
    g = v.groupby("symbol")
    out = pd.DataFrame({
        "n_variants": g.size(),
        "n_submissions": g["submitters"].sum().astype(int),
        "n_plp": g["cls"].apply(lambda s: int((s == "plp").sum())),
        "n_blb": g["cls"].apply(lambda s: int((s == "blb").sum())),
        "n_vus": g["cls"].apply(lambda s: int((s == "vus").sum())),
        "n_conflict": g["cls"].apply(lambda s: int((s == "conflict").sum())),
        "n_expert": g["expert"].sum().astype(int),
    })
    mis = v[v["missense"]].groupby("symbol")["cls"]
    out["n_missense_plp"] = mis.apply(lambda s: int((s == "plp").sum()))
    out["n_missense_blb"] = mis.apply(lambda s: int((s == "blb").sum()))
    out = out.fillna(0).astype(int).reset_index()
    info = {"grch38_rows": n_rows, "alleles_assigned": int(len(v)),
            "rows_unassigned": n_unassigned, "alleles_classified": int(classified.sum())}
    return out, info


# ── PubMed ──────────────────────────────────────────────────────────────────────────────
def pubmed_counts() -> tuple[pd.DataFrame, dict]:
    """Distinct PubMed records per human gene, after dropping bulk-annotation records."""
    parts = []
    for chunk in pd.read_csv(RAW / "gene2pubmed.gz", sep="\t", dtype=str, chunksize=2_000_000):
        parts.append(chunk.loc[chunk["#tax_id"] == "9606", ["GeneID", "PubMed_ID"]])
    p = pd.concat(parts, ignore_index=True).drop_duplicates()
    per_pmid = p.groupby("PubMed_ID")["GeneID"].transform("size")
    kept = p[per_pmid <= MAX_GENES_PER_PMID]
    out = kept.groupby("GeneID").size().rename("n_pubs").reset_index().rename(
        columns={"GeneID": "gene_id"})
    info = {"human_links": int(len(p)), "links_kept": int(len(kept)),
            "pmids_dropped_as_bulk": int((p.groupby("PubMed_ID").size() > MAX_GENES_PER_PMID).sum())}
    return out, info


# ── MaveDB ──────────────────────────────────────────────────────────────────────────────
def mave_counts() -> pd.DataFrame:
    """Distinct MaveDB score sets per gene, using MaveDB's own HGNC mapping of each target."""
    rows = []
    for t in json.loads((RAW / "mavedb_target_genes.json").read_text(encoding="utf-8")):
        symbol = t.get("mappedHgncName") or (t.get("targetAccession") or {}).get("gene")
        if symbol and t.get("scoreSetUrn"):
            rows.append((symbol, t["scoreSetUrn"]))
    m = pd.DataFrame(rows, columns=["symbol", "urn"]).drop_duplicates()
    return m.groupby("symbol").size().rename("n_mave_scoresets").reset_index()


# ── score ───────────────────────────────────────────────────────────────────────────────
def percentile(s: pd.Series) -> pd.Series:
    """Percentile rank in [0, 1]; ties share their average rank."""
    return s.rank(method="average", pct=True)


def score(df: pd.DataFrame, weights: dict) -> pd.Series:
    total = sum(weights.values())
    return sum(weights[a] * df[f"axis_{a}"] for a in AXES) / total


def order(df: pd.DataFrame, col: str) -> pd.Series:
    """Rank 1 = first to work on. Ties break on submissions, then symbol, so the order is
    reproducible from the table alone."""
    idx = df.sort_values([col, "n_submissions", "symbol"],
                         ascending=[False, False, True]).index
    return pd.Series(np.arange(1, len(df) + 1), index=idx).reindex(df.index)


def build() -> tuple[pd.DataFrame, dict]:
    genes = load_mane()
    cv, cv_info = clinvar_counts()
    pm, pm_info = pubmed_counts()
    mv = mave_counts()

    df = genes.merge(cv, on="symbol", how="left").merge(pm, on="gene_id", how="left") \
              .merge(mv, on="symbol", how="left")
    counts = [c for c in df.columns if c.startswith("n_")]
    df[counts] = df[counts].fillna(0).astype(int)
    df["n_unresolved"] = df["n_vus"] + df["n_conflict"]
    df["n_limiting_class"] = df[["n_plp", "n_blb"]].min(axis=1)
    df["n_limiting_missense"] = df[["n_missense_plp", "n_missense_blb"]].min(axis=1)

    for axis, measures in AXES.items():
        for m in measures:
            df[f"pct_{m}"] = percentile(df[m])
        df[f"axis_{axis}"] = df[[f"pct_{m}" for m in measures]].mean(axis=1)
    df["priority"] = score(df, WEIGHTS)
    df["rank"] = order(df, "priority")

    res = pd.read_csv(RESOURCES, sep="\t", dtype=str, comment="#").fillna("")
    verified = res[res["terms_checked"] == "yes"].groupby("symbol")["resource"].agg("; ".join)
    candidate = res[res["terms_checked"] != "yes"].groupby("symbol")["resource"].agg("; ".join)
    df["dedicated_resource"] = df["symbol"].map(verified).fillna("")
    df["candidate_resource"] = df["symbol"].map(candidate).fillna("")

    # What gets built for the gene. ClinVar applies to every gene; the rest where present.
    def truth_sets(r: pd.Series) -> str:
        t = ["ClinVar"]
        if r["n_expert"] >= EXPERT_TIER_MIN:
            t.append("ClinVar expert-panel tier")
        if r["n_mave_scoresets"] > 0:
            t.append("MaveDB")
        if r["dedicated_resource"]:
            t.append(r["dedicated_resource"])
        return "; ".join(t)
    df["truth_sets"] = df.apply(truth_sets, axis=1)

    def batch(r: int) -> str:
        return next((name for top, name in BATCHES if r <= top), "on demand")
    df["batch"] = df["rank"].map(batch)

    info = {"genes_eligible": int(len(df)), "clinvar": cv_info, "pubmed": pm_info,
            "clinvar_genes_not_in_mane": int((~cv["symbol"].isin(genes["symbol"])).sum()),
            "mavedb_genes_matched": int((df["n_mave_scoresets"] > 0).sum())}
    return df.sort_values("rank").reset_index(drop=True), info


# ── sensitivity ─────────────────────────────────────────────────────────────────────────
ALTERNATIVES = {
    "published (1:1:1)":       {"demand": 1, "attention": 1, "readiness": 1},
    "demand only":             {"demand": 1, "attention": 0, "readiness": 0},
    "attention only":          {"demand": 0, "attention": 1, "readiness": 0},
    "readiness only":          {"demand": 0, "attention": 0, "readiness": 1},
    "demand doubled (2:1:1)":  {"demand": 2, "attention": 1, "readiness": 1},
    "readiness doubled (1:1:2)": {"demand": 1, "attention": 1, "readiness": 2},
    "no attention (1:0:1)":    {"demand": 1, "attention": 0, "readiness": 1},
}


def sensitivity(df: pd.DataFrame) -> pd.DataFrame:
    base = df.set_index("symbol")["rank"]
    rows = []
    for name, w in ALTERNATIVES.items():
        alt = df.assign(_s=score(df, w))
        r = order(alt, "_s")
        r.index = df["symbol"]
        top = lambda n: len(set(base[base <= n].index) & set(r[r <= n].index))
        rows.append({"weighting": name,
                     "spearman_vs_published": round(base.corr(r, method="spearman"), 4),
                     "top25_shared": top(25), "top100_shared": top(100),
                     "top500_shared": top(500),
                     "CFTR_rank": int(r["CFTR"])})
    return pd.DataFrame(rows)


# ── pilot set ───────────────────────────────────────────────────────────────────────────
def pilot_cases(row: pd.Series) -> set[str]:
    """The code paths and data situations a gene exercises."""
    c = set()
    if row["strand"] == "-":
        c.add("minus strand")
    if row["dedicated_resource"]:
        c.add("dedicated curated database")
    if row["n_mave_scoresets"] > 0:
        c.add("functional assay data")
    if row["n_expert"] >= EXPERT_TIER_MIN:
        c.add("expert-panel tier")
    if not row["dedicated_resource"] and row["n_mave_scoresets"] == 0 \
            and row["n_expert"] < EXPERT_TIER_MIN:
        c.add("generic path only")
    return c


def pilots(df: pd.DataFrame, reference: str = "CFTR") -> pd.DataFrame:
    """Greedy cover: walking down the ranking, take the gene that adds the most uncovered
    cases; ties go to the higher-ranked gene. The reference gene is already built, so the
    cases it covers do not need a pilot -- except that a second gene with a dedicated
    database is required, because one adapter does not show the interface is general."""
    need = {"minus strand", "dedicated curated database", "functional assay data",
            "expert-panel tier", "generic path only"}
    ranked = df[df["symbol"] != reference].sort_values("rank")
    cases = {r["symbol"]: pilot_cases(r) for _, r in ranked.iterrows()}
    rows = []
    while need:
        best = max(ranked["symbol"], key=lambda s: len(cases[s] & need), default=None)
        gain = cases[best] & need if best else set()
        if not gain:
            break
        r = ranked[ranked["symbol"] == best].iloc[0]
        rows.append({"symbol": best, "rank": int(r["rank"]), "strand": r["strand"],
                     "covers": "; ".join(sorted(gain)),
                     "all_cases": "; ".join(sorted(cases[best]))})
        need -= gain
    return pd.DataFrame(rows)


# ── main ────────────────────────────────────────────────────────────────────────────────
def rank() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df, info = build()
    if "CFTR" not in set(df["symbol"]):
        raise ValueError("CFTR is missing from the ranking: an input changed shape")
    previous = OUT / "gene_ranking.tsv"
    if previous.exists():
        old = pd.read_csv(previous, sep="\t", dtype=str, usecols=["symbol", "rank", "batch"])
        if abs(len(df) - len(old)) > 0.05 * len(old):
            raise ValueError(f"eligible genes moved {len(old)} -> {len(df)} (> 5%): "
                             "check the inputs before accepting this ranking")
        moved = old.merge(df[["symbol", "rank", "batch"]].astype(str), on="symbol",
                          how="outer", suffixes=("_old", "_new")).fillna("absent")
        moved = moved[moved["batch_old"] != moved["batch_new"]]
        moved.to_csv(OUT / "rank_changes.tsv", sep="\t", index=False, lineterminator="\n")
        print(f"{len(moved)} genes changed batch since the previous run")
    lead = ["rank", "symbol", "batch", "priority", "axis_demand", "axis_attention",
            "axis_readiness", "truth_sets"]
    df = df[lead + [c for c in df.columns if c not in lead]]
    # Checks run on the unrounded scores; rounding is for the written table only.
    sens, pilot = sensitivity(df), pilots(df)
    sens.to_csv(OUT / "sensitivity.tsv", sep="\t", index=False, lineterminator="\n")
    pilot.to_csv(OUT / "pilot_set.tsv", sep="\t", index=False, lineterminator="\n")
    num = df.select_dtypes("float").columns
    df[num] = df[num].round(6)
    df.to_csv(OUT / "gene_ranking.tsv", sep="\t", index=False, lineterminator="\n")
    stamp = {"method_version": METHOD_VERSION, "inputs": _stamp_existing(), "counts": info,
             "parameters": {"MAX_GENES_PER_PMID": MAX_GENES_PER_PMID,
                            "EXPERT_STATUS": sorted(EXPERT_STATUS), "AXES": AXES,
                            "WEIGHTS": WEIGHTS, "BATCHES": BATCHES,
                            "EXPERT_TIER_MIN": EXPERT_TIER_MIN}}
    (OUT / "inputs.release.json").write_text(json.dumps(stamp, indent=2) + "\n")
    print(json.dumps(info, indent=2))
    print(df.head(30)[["rank", "symbol", "priority", "strand", "n_submissions",
                       "n_unresolved", "n_pubs", "n_limiting_class", "n_expert",
                       "n_mave_scoresets"]].to_string(index=False))
    print(pilot.to_string(index=False))
    print(sens.to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("step", choices=["fetch", "rank"])
    step = ap.parse_args().step
    fetch() if step == "fetch" else rank()
