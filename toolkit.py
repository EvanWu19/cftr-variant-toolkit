"""
cftr_variant_toolkit / toolkit.py
=================================
The small set of constants and helpers genuinely SHARED across notebooks:
published thresholds, the tool/circularity registry, score->call logic, the
curated DEMO panel, and amino-acid key helpers — plus a thin load_<tool>()
reader per dataset (read data/<file>, tag source, DEMO fallback).

This file deliberately does NOT contain fetch/build logic anymore. Each
dataset's fetch-or-build code (how data/<file> gets created in the first
place — a live API call, a filtered download, or a locally-run model) lives
in the ONE notebook that owns that tool (tools/01-09, benchmark/00-01), right
next to the loader call and the license/provenance note for that source. That
used to be split across this file's docstrings, seven build_*.py scripts, and
two fetch_*.py scripts that were referenced everywhere but never committed —
opaque provenance masquerading as documentation. Read a tool's own notebook
to see exactly how its data was obtained; there is nowhere else to look.

Two deliberate exceptions, both for the splice tools: tools/spliceai_build.py
and tools/pangolin_build.py. SpliceAI's build needs a tabix index parsed by hand (pysam
does not build on Windows); Pangolin's needs model loading, one-hot encoding
and a vendored scoring routine. Inline, each is ~100 lines of machinery on top
of a four-step recipe. The plumbing therefore sits in a module beside its
notebook, which imports it and introduces every function in prose. Note what
makes that acceptable and the old build_*.py scripts not: these are COMMITTED
and read in the open. The recipe — which inputs, what to keep, what to write —
still lives in the notebook.

A third module, tools/cadd_build.py, is not plumbing for a notebook cell: it
is the CADD build itself, run from the command line in three steps (snv, vcf,
ingest) with a manual upload to CADD's scoring form between the last two.
tools/09 section 3 describes the steps; tools/09 and predict/09 also import
it, for the range guard and the GRCh38 reference check. Nothing similar exists
for any other dataset.

Design goals
------------
1.  **Honest about provenance.** Every DataFrame this module returns carries a
    ``source`` column whose value is either ``"REAL"`` (downloaded from the
    primary source / queried live) or ``"DEMO"`` (a small, hand-curated table of
    illustrative values baked into this file). Never mix them silently.

2.  **One data/ folder, no hidden cache.** Every dataset — whether pulled live
    from an API, filtered from a bulk download, or produced by running a model
    locally — lands in ``data/`` once its owning notebook's fetch cell (for
    CADD, tools/cadd_build.py) has run.
    There is no separate ``_tmp_fetch/`` cache; a loader either finds its file
    in ``data/`` or falls back to DEMO (or raises, for the three live-queried
    sources that have no DEMO fallback; CADD's returns an empty table and
    warns).

3.  **Beginner-readable.** Each function documents *what the tool is*, *what the
    score means*, *the threshold and why*, and *the primary reference*.

Real vs demo — and what a fresh clone actually ships
----------------------------------------------------
    IMPORTANT: this repo ships CODE + NOTEBOOKS + manifest ONLY. ``data/`` and
    ``outputs/`` are gitignored, so a fresh clone contains NONE of the datasets
    below. "REAL" describes what a loader returns *once its owning notebook's
    fetch cell has been run* — not what is in the box.

    On a fresh clone, each loader behaves as:
      REAL only after you run the fetch cell in its notebook (else FileNotFoundError):
        gnomAD v4 missense + non-coding (tools/01), AlphaMissense (tools/02),
        ClinVar (benchmark/00) — each queries/downloads live, no DEMO fallback
      REAL only after you run the build cell in its notebook, else DEMO fallback:
        CFTR2 (~2,097, benchmark/01), EVE (~26,809, tools/03),
        ESM1b (~28,120 saturation, tools/04), REVEL (~10,127 unique coordinates,
        non-commercial, tools/05), PrimateAI (~1,976, dbNSFP ClinVar subset,
        non-commercial, tools/06), SpliceAI (~2.08M records = 566k SNVs +
        1.51M indels; CC BY-NC 4.0, tools/07), Pangolin (1,892 of the 2,097
        CFTR2 targets scored by running the model locally; non-commercial,
        tools/08)
      REAL only after you run tools/cadd_build.py, else an EMPTY table with a
      warning (no DEMO fallback):
        CADD v1.7 (6,523 of the 6,589 distinct ClinVar and CFTR2 variants
        scored, through CADD's range API and its online scoring; non-commercial,
        read by tools/09 section 3 and predict/09). tools/09 sections 1-2 score
        single variants straight from the live API, which needs no local file.

    => The seven build-locally loaders fall back to a tiny DEMO table when their
       extract is missing. Pass ``strict=True`` to raise instead of silently
       degrading; the default emits a warning. See ``data/README.md`` for the
       provenance summary and ``data_manifest.json`` for exact hashes/licenses.

References
----------
    AlphaMissense : Cheng et al. 2023   Science    PMID 37733863
    EVE           : Frazer et al. 2021  Nature     PMID 34707284
    ESM1b         : Brandes et al. 2023 Nat Genet  PMID 37563329
    REVEL         : Ioannidis et al. 2016 AJHG     PMID 27666373
    PrimateAI     : Sundaram et al. 2018 Nat Genet PMID 30038395
    SpliceAI      : Jaganathan et al. 2019 Cell    PMID 30661751
    Pangolin      : Zeng & Li 2022  Genome Biol PMID 35449021 (github.com/tkzeng/Pangolin)
    CADD v1.7     : Schubach et al. 2024 NAR      PMID 38183205 (released 2024-01-05)
    CADD-Splice   : Rentzsch et al. 2021 Genome Med  PMID 33618777 (this is v1.6, NOT v1.7)
    REVEL thresholds : Pejaver et al. 2022 AJHG (ACMG calibration) PMID 36413997
"""
from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

# ─────────────────────────────────────────────────────────────────────────────
# Paths — ONE data/ folder for every dataset (no _tmp_fetch/ cache anymore)
# ─────────────────────────────────────────────────────────────────────────────
PKG_DIR  = Path(__file__).resolve().parent
DATA_DIR = PKG_DIR / "data"           # gitignored; built by each notebook's fetch/build cell
PUBLISHABLE_DIR = DATA_DIR / "publishable"   # the 4 extracts whose licenses allow shipping
OUT_DIR  = PKG_DIR / "outputs"        # gitignored; results, regenerated never committed
# Not created on import -- a module import should not touch the filesystem. The
# notebooks that write here call OUT_DIR.mkdir(exist_ok=True) themselves.


def _extract(path: Path) -> Path:
    """Resolve an extract path: a locally built data/<name> wins, else the shipped
    data/publishable/<name>.

    Four extracts (gnomAD, AlphaMissense, EVE, ClinVar) are license-verified and ship
    with the repo, so a fresh clone loads them as REAL with no setup. A local build
    always takes precedence -- re-running a fetch cell writes data/<name> and that is
    what you get back, so a newer local copy is never shadowed by the shipped snapshot.
    Resolution happens per call, not at import, so a file built mid-session is picked
    up without reimporting. Returns the canonical data/<name> when neither exists, so
    error messages point at where the file is supposed to go.
    """
    if path.exists():
        return path
    shipped = PUBLISHABLE_DIR / path.name
    return shipped if shipped.exists() else path

CFTR2_CSV     = DATA_DIR / "cftr2_cftr.csv"                 # benchmark/01
CFTR2_HIST_CSV = DATA_DIR / "cftr2_history.csv"              # benchmark/01
CLINVAR_HIST_CSV = DATA_DIR / "clinvar_history.csv"          # benchmark/00
CFTR2_HIST_LONG_CSV   = DATA_DIR / "cftr2_history_long.csv"   # benchmark/01
CLINVAR_HIST_LONG_CSV = DATA_DIR / "clinvar_history_long.csv" # benchmark/00
EVE_CSV       = DATA_DIR / "eve_cftr_2021-08.csv"            # tools/03
SPLICEAI_CSV  = DATA_DIR / "spliceai_cftr_2021_v1.3.csv"     # tools/07
ESM1B_CSV     = DATA_DIR / "esm1b_cftr.csv"                  # tools/04
REVEL_CSV     = DATA_DIR / "revel_cftr_v1.3.csv"              # tools/05
PRIMATEAI_CSV = DATA_DIR / "primateai_cftr.csv"               # tools/06
PANGOLIN_CSV  = DATA_DIR / "pangolin_cftr.csv"                # tools/08
CADD_CSV      = DATA_DIR / "cadd_cftr.csv"                    # tools/09 (tools/cadd_build.py)

# CFTR locus, GRCh38. CFTR is on the PLUS (forward) strand of chromosome 7 (7q31.2),
# so cDNA/coding alleles read the same as the genomic ref/alt — no complementing.
CFTR_CHR, CFTR_START, CFTR_END = "7", 117_470_098, 117_667_108
CFTR_UNIPROT = "P13569"            # AlphaMissense protein key
CFTR_MANE_TX = "NM_000492.4"       # MANE Select transcript


# ─────────────────────────────────────────────────────────────────────────────
# Published decision thresholds (one binary cut per tool)
# ─────────────────────────────────────────────────────────────────────────────
# NB: these are deliberately *simple* single cut-points taken from each tool's
# calibration paper. Real ACMG use (esp. REVEL) applies GRADED thresholds for
# different evidence strengths — see tools/05 and Pejaver 2022.
THRESHOLDS = {
    # higher score = more pathogenic
    "am":         {"path": 0.564, "benign": 0.340},   # AlphaMissense class cuts
    # EVE score midpoint. This is NOT the rule behind the stored `eve_class`, which is the
    # release's own three-way label with an Uncertain band (see load_eve); predict/03
    # compares the two.
    "eve":        {"path": 0.500, "benign": 0.500},
    "revel":      {"path": 0.750, "benign": 0.290},   # REVEL (ACMG moderate / BP4)
    "primate_ai": {"path": 0.803, "benign": 0.483},   # PrimateAI
    # LOWER (more negative) = more damaging
    "esm1b":      {"path": -7.5,  "benign": -7.5},    # ESM1b LLR cut
    # splice deltas: higher = more impact
    "spliceai":   {"high": 0.5,   "moderate": 0.2},   # SpliceAI DS_max
    "pangolin":   {"high": 0.5,   "moderate": 0.2},   # Pangolin
    # CADD PHRED. CADD publishes no calibrated classification cut: its own guidance
    # (cadd.gs.washington.edu/info) suggests a cut between 10 and 20, perhaps 15, and warns
    # that any choice is arbitrary. 15 is the top ~3.2% of all possible SNVs. One cut on
    # both sides, so the stored call is binary -- there is no uncertain band.
    "cadd":       {"path": 15.0, "benign": 15.0},
    # Allele frequency is the ONE-DIRECTIONAL baseline: common => benign, rare => nothing.
    # 0.05 is ACMG/AMP 2015's BA1 stand-alone-benign cut (Richards 2015, PMID 25741868).
    # It is the general threshold, not a CFTR-specific one -- ClinGen's variant curation
    # expert panels refine BA1/BS1 per gene, and a real CFTR curation should use the CFTR
    # VCEP's number and gnomAD's Grpmax filtering AF rather than this joint AF.
    "gnomad":     {"benign": 0.05},
}

# Which direction is "more damaging", per tool. Used by call_from_score().
HIGHER_IS_WORSE = {"am": True, "eve": True, "revel": True, "primate_ai": True,
                   "esm1b": False}

# ─────────────────────────────────────────────────────────────────────────────
# Tool registry — metadata for circularity reasoning and cross-tool benchmarking
# ─────────────────────────────────────────────────────────────────────────────
# `learning` is the key field for circularity reasoning:
#   "unsupervised"  — trained only on sequences/MSAs, NEVER on clinical labels
#                     → safe(ish) to benchmark against ClinVar
#   "semi"          — trained on a proxy for benignity (e.g. common variants)
#   "supervised"    — trained on curated pathogenic/benign labels (HGMD/ClinVar
#                     lineage) → benchmarking against ClinVar is PARTLY CIRCULAR
TOOL_REGISTRY = {
    "AlphaMissense": dict(kind="missense", learning="unsupervised",
        signal="protein language model + structure (AlphaFold), weakly calibrated on population frequency",
        circularity="low", pmid="37733863"),
    "EVE": dict(kind="missense", learning="unsupervised",
        signal="deep generative model over the multiple-sequence alignment (evolutionary constraint)",
        circularity="low", pmid="34707284"),
    "ESM1b": dict(kind="missense", learning="unsupervised",
        signal="protein language model log-likelihood ratio (variant vs wild-type)",
        circularity="low", pmid="37563329"),
    "PrimateAI": dict(kind="missense", learning="semi-supervised",
        signal="deep net trained on common human/primate missense as a benign proxy",
        circularity="medium", pmid="30038395"),
    "REVEL": dict(kind="missense", learning="supervised",
        signal="random-forest ENSEMBLE of 13 scores, trained on curated pathogenic/benign labels",
        circularity="HIGH (label lineage overlaps ClinVar/HGMD)", pmid="27666373"),
    "SpliceAI": dict(kind="splice", learning="supervised (on GTEx splice junctions, not clinical labels)",
        signal="deep net predicting acceptor/donor gain/loss probability from sequence",
        circularity="low-for-clinvar", pmid="30661751"),
    "Pangolin": dict(kind="splice", learning="supervised (on splice usage across species/tissues)",
        signal="deep net predicting splice-site usage change",
        circularity="low-for-clinvar", pmid="35449021"),
    "CADD": dict(kind="general", learning="semi-supervised",
        signal="logistic model over ~120 annotations; trained on human-derived vs simulated variants",
        circularity="medium (a META-model: v1.7's features include masked SpliceAI's four "
                    "deltas and ESM-1v, so it partly contains other tools in this series)",
        pmid="38183205"),
}

# Publication / training-freeze year per tool — the anchor for the temporal-leakage
# reference (tools/05_revel.ipynb section 2). A variant's clinical label can only leak into a
# tool's training data postdates the variant's first pathogenic report AND the tool
# learned from clinical labels. `label_supervised` marks the tools where a post-report
# training year is a *direct* leakage risk (REVEL); unsupervised/proxy tools carry only
# INDIRECT risk (benchmarks/frequency calibration), so a date flag there is weaker.
# NOTE: CADD is NOT trained on clinical labels — it contrasts human-derived vs simulated
# variants (proxy). It is however a META-model: CADD v1.7's feature set includes masked
# SpliceAI's four deltas and ESM-1v scores, so it is not independent of tools/04 or 07 —
# see tools/09 section 3. Its 2024 date is the latest here, giving it the widest window.
# CFTR2 is NOT independent of ClinVar (they cross-cite) -- see the
# Circularity section of README.md and tools/05_revel.ipynb section 2.
TOOL_YEAR = {
    "AlphaMissense": 2023, "EVE": 2021, "ESM1b": 2023, "PrimateAI": 2018,
    "REVEL": 2016, "SpliceAI": 2019, "Pangolin": 2022, "CADD": 2024,  # CADD v1.7, released 2024-01-05
}
LABEL_SUPERVISED = {  # trained directly on curated clinical pathogenic/benign labels?
    "AlphaMissense": False, "EVE": False, "ESM1b": False, "PrimateAI": False,
    "REVEL": True, "SpliceAI": False, "Pangolin": False, "CADD": False,
}


# =============================================================================
# 1. gnomAD — population allele frequencies (REAL, cached)
# =============================================================================
def load_gnomad_all() -> pd.DataFrame:
    """Every CFTR variant gnomAD v4.1.1 reports, classified (REAL).

    gnomAD (Genome Aggregation Database) is a reference set of human variation
    from a joint call of ~730k exomes + ~76k genomes. Allele frequency (AF) is
    a classification method in its own right, independent of any protein
    structure/sequence model: a truly CF-causing recessive allele should be
    rare (AF typically < 1e-3), so a "pathogenic" prediction on a common
    variant is a red flag (ACMG BS1/BA1).

    Returns one row per CFTR variant (~7,577), with `gnomad_class` one of:
    "missense" (scorable by AlphaMissense/EVE/REVEL/ESM1b/PrimateAI),
    "noncoding" (intron/synonymous/UTR/splice-region — outside what a
    missense predictor models at all), "other_coding" (stop_gained,
    frameshift, inframe indel, start/stop lost/retained — protein-coding but
    not a single-residue substitution, so missense predictors don't apply;
    typically evaluated via ACMG PVS1 instead), or "noncanonical" (gnomAD
    reports no consequence for it on the canonical transcript).

    `consequence`, `hgvs_c` and `hgvs_p` are relative to the canonical
    transcript, ENST00000003084 = NM_000492.4, which is what every other
    table in this toolkit is keyed to. That has to be arranged, because
    gnomAD's per-gene query does not do it: it reports each variant against
    whichever CFTR transcript gives the most severe consequence, so a variant
    that is intronic in the canonical transcript can arrive as
    `missense_variant` with a p. name numbered on a minor isoform. What gnomAD
    reported is kept verbatim in `reported_transcript_id`,
    `reported_consequence`, `reported_hgvs_c` and `reported_hgvs_p`, and
    `canonical_source` says where the canonical annotation came from:
    'gene_query' (the reported transcript was already the canonical one),
    'transcript_query' (taken from gnomAD's query of the canonical transcript)
    or 'none' (gnomAD offers no canonical annotation; the three canonical
    columns are empty and the class is "noncanonical").

    `gnomad_af` is gnomAD v4.1's *joint* allele frequency (`joint.ac /
    joint.an`), which sums allele counts across the exome and genome cohorts
    before dividing — a real combined-cohort estimate, not the larger of two
    independently-normalized proportions.

    `gnomad_call` is the stored interpretation, and it is deliberately
    one-directional. Frequency evidence only ever argues for benignity: ACMG
    BA1 makes a common allele stand-alone benign, but nothing makes a rare one
    pathogenic — most of the genome is rare. So the three values are
      'benign'        AF >= 0.05, ACMG BA1 (Richards 2015, PMID 25741868)
      'uninformative' AF < 0.05 — rarity is not evidence of anything
      'na'            no AF at all (joint_an == 0)
    Note what this means for CF specifically: a recessive allele can be common
    and still fully pathogenic. F508del sits near AF 1e-2, an order of
    magnitude under BA1 — the cut is not tuned for recessive disease, and
    treating 'uninformative' as 'not benign' would be a misreading.

    `gnomad_release` carries what the fetch could actually establish. gnomAD's
    API exposes no version for its own data (its `meta` field returns only
    `clinvar_release_date`) and `gnomad_r4` is a dataset family covering v4.0,
    v4.1 and v4.1.1 alike, so this is the requested dataset id plus fetch
    timestamp, not a resolved release. Archive the extract if you need a run
    pinned; the API only ever serves current.

    Thin reader only: the gnomAD GraphQL fetch that builds
    data/gnomad_cftr_all.tsv lives in tools/01_gnomad.ipynb (no precomputed
    per-gene download exists, so the notebook queries the live API directly).
    """
    fp = _extract(DATA_DIR / "gnomad_cftr_all.tsv")
    if not fp.exists():
        raise FileNotFoundError(
            f"{fp} missing. Run the fetch cell in tools/01_gnomad.ipynb "
            "(queries the gnomAD GraphQL API live; no download needed).")
    df = pd.read_csv(fp, sep="\t", low_memory=False)
    if "reported_transcript_id" not in df.columns:
        raise KeyError(
            f"{fp} has no 'reported_transcript_id' column: it predates the "
            "canonical-transcript annotation, so its consequence and hgvs columns mix "
            "transcripts and its 'missense' class includes variants that are intronic in "
            "the canonical transcript. Delete it and gnomad_cftr.release.json, then "
            "re-run the fetch cell in tools/01_gnomad.ipynb.")
    stray = df[(df["gnomad_class"] == "missense") & (df["canonical_source"] == "none")]
    if len(stray):
        raise ValueError(f"{len(stray)} gnomAD rows are classed missense without a "
                         "canonical-transcript annotation")
    df["protein_variant"] = df["hgvs_p"].apply(hgvsp_to_short)
    df["gnomad_call"] = df["gnomad_af"].apply(
        lambda af: "na" if pd.isna(af)
        else ("benign" if af >= THRESHOLDS["gnomad"]["benign"] else "uninformative"))
    release_fp = _extract(DATA_DIR / "gnomad_cftr.release.json")
    if release_fp.exists():
        import json
        meta = json.loads(release_fp.read_text())
        df["gnomad_release"] = f"{meta['dataset_id']} fetched {meta['fetched_at_utc'][:10]}"
    else:
        df["gnomad_release"] = "unknown (pre-dates release tracking; re-run the fetch cell)"
    df["source"] = "REAL"
    return df


def load_gnomad_missense() -> pd.DataFrame:
    """CFTR missense variants + allele frequency from gnomAD v4.1.1 (REAL).

    Thin filter over load_gnomad_all() (gnomad_class == "missense"), kept as
    its own loader because it's the join key every missense-predictor notebook
    (tools/02, 05, 07 and the shared worked-example panel) uses.

    Returns columns: variant_id, hgvs_c, hgvs_p, protein_variant, consequence,
    gnomad_af, gnomad_call, gnomad_release, source. One row per variant that is
    a missense change in the canonical transcript (~2,432).
    """
    df = load_gnomad_all()
    df = df[df["gnomad_class"] == "missense"]
    return df[["variant_id", "hgvs_c", "hgvs_p", "protein_variant", "consequence",
               "gnomad_af", "gnomad_call", "gnomad_release", "source"]].reset_index(drop=True)


def load_gnomad_noncoding() -> pd.DataFrame:
    """CFTR non-coding / synonymous / splice-region variants from gnomAD v4.1.1 (REAL).

    Thin filter over load_gnomad_all() (gnomad_class == "noncoding") — the
    consequence classes a missense predictor can't reach at all: intronic,
    synonymous, UTR, splice-region. These are the substrate for the A2 splice
    analysis. One row per variant that is non-coding in the canonical transcript (~4,614).
    """
    df = load_gnomad_all()
    return df[df["gnomad_class"] == "noncoding"].reset_index(drop=True)


# =============================================================================
# 2. AlphaMissense — the one REAL genome-wide missense predictor here
# =============================================================================
def load_alphamissense() -> pd.DataFrame:
    """AlphaMissense pathogenicity for every possible CFTR missense change (REAL).

    AlphaMissense (Cheng 2023, DeepMind) adapts AlphaFold into a variant-effect
    predictor. It is *unsupervised* w.r.t. clinical labels — trained on protein
    sequences/structures plus weak population-frequency calibration, NOT on
    ClinVar pathogenic/benign labels. That is why it is a good tool to compare
    *against* ClinVar without circular reasoning (see tools/05_revel.ipynb section 2).

    Score `am_pathogenicity` in [0,1]; AlphaMissense's own calibrated cut-points:
        >= 0.564  -> pathogenic
        <= 0.340  -> benign
        else      -> ambiguous
    (`am_class` here carries the source file's own label text, "pathogenic" /
    "benign" / "ambiguous" — DeepMind's other AlphaMissense release file, the
    genomic-coordinate-keyed one, spells the same 3 classes "likely_pathogenic"
    / "likely_benign"; same score, same cut-points, different label string.)

    Returns: protein_variant, am_score, am_class, am_release, source. True
    saturation: every one of CFTR's 1,480 residues x 19 alternate amino acids
    (28,120 rows, zero gaps) — this is DeepMind's protein-keyed release
    (AlphaMissense_aa_substitutions.tsv.gz), not the genomic-SNV-keyed one,
    specifically because a single-nucleotide-keyed file can only reach ~5.8 of
    the 19 alternate amino acids per residue (one DNA base change can't reach
    every codon), which undercounts "every possible missense change."
    Thin reader only: the fetch (streams DeepMind's genome-wide, protein-keyed
    release and filters to UniProt P13569) lives in tools/02_alphamissense.ipynb
    -> data/alphamissense_cftr.tsv + data/alphamissense_cftr.release.json.
    """
    fp = _extract(DATA_DIR / "alphamissense_cftr.tsv")
    if not fp.exists():
        raise FileNotFoundError(
            f"{fp} missing. Run the fetch cell in tools/02_alphamissense.ipynb.")
    df = pd.read_csv(fp, sep="\t", low_memory=False)
    df = df.rename(columns={"am_pathogenicity": "am_score"})
    release_fp = _extract(DATA_DIR / "alphamissense_cftr.release.json")
    if release_fp.exists():
        import json
        df["am_release"] = json.loads(release_fp.read_text())["last_modified"]
    else:
        df["am_release"] = "unknown (pre-dates release tracking; re-run the fetch cell)"
    df["source"] = "REAL"
    return df[["protein_variant", "am_score", "am_class", "am_release", "source"]]


# =============================================================================
# 3. ClinVar — clinical assertions (REAL, cached)
# =============================================================================
def load_clinvar() -> pd.DataFrame:
    """ClinVar clinical significance for CFTR variants (REAL).

    ClinVar aggregates clinical assertions (Pathogenic / Benign / Uncertain /
    Conflicting) submitted by labs. It is the de-facto clinical "truth" set —
    but treat it with care: assertions vary in review status (star rating) and,
    crucially, some predictors were TRAINED on ClinVar-lineage labels, so
    comparing those predictors to ClinVar is partly circular (tools/05_revel.ipynb section 2).

    Returns EVERY CFTR/GRCh38 row ClinVar has (~6,100+, not just the ones with
    a simple missense name) — protein_variant is '' for anything that doesn't
    reduce to a single-residue missense change. Columns:
      allele_id       ClinVar's #AlleleID — the only identifier present in every
                      archived release, so this is what joins
                      load_clinvar_history() (VariationID starts at 2018-12)
      variation_id    ClinVar's own stable ID (dedup key)
      hgvs_name        the raw combined HGVS Name, e.g.
                       'NM_000492.4(CFTR):c.1521_1523del (p.Phe508del)'
      cdna_name       the c. part parsed back out of hgvs_name, e.g.
                      'c.1521_1523del'. A CORROBORATING key, never an
                      authoritative one: it is a string, transcript versions
                      vary within the file (NM_000492.4 vs .3), and HGVS
                      normalisation differs between sources. Join on
                      chrom/pos/ref/alt where both sides have coordinates and
                      use this to check that join, not to replace it.
      chrom, pos, ref, alt   GRCh38 VCF-style coordinates (Chromosome,
                      PositionVCF, ReferenceAlleleVCF, AlternateAlleleVCF) — the
                      authoritative key for every coordinate-keyed predictor
                      (REVEL, PrimateAI, SpliceAI, CADD). Missing (<NA>) in all
                      three of pos/ref/alt for the rows ClinVar gives no VCF
                      form: the file marks those with a sentinel
                      (PositionVCF = -1, alleles 'na'), which reads as a valid
                      integer and a valid string unless it is removed here.
                      Count them with ``pos.isna()``; benchmark/00 section 1
                      does. ``pos`` is nullable Int64 for that reason.
      protein_variant 1-letter missense key (e.g. 'G551D'), '' if not applicable
      clinvar_sig      RAW ClinicalSignificance text — no collapsing/interpretation
      clinsig_simple   ClinVar's OWN simplified flag (not ours): 1 = has >=1
                       Pathogenic/Likely pathogenic (or risk-allele) submission,
                       0 = no such submission, -1 = no clinical significance data
                       at all. NOT a 3-way split — 0 covers Benign, VUS, and
                       "not provided" alike; see the notebook for why we do not
                       collapse these ourselves.
      variant_type     ClinVar's structural Type (SNV/Deletion/Insertion/...) --
                       structural, not molecular consequence; see benchmark/00
                       for deriving missense/nonsense/splice/etc from hgvs_name.
      review_status, clinvar_release, source
    Thin reader only: the fetch (streams NCBI's variant_summary.txt.gz, with a
    pinnable release, and filters to GeneSymbol=='CFTR', Assembly=='GRCh38')
    lives in benchmark/00_clinvar.ipynb -> data/clinvar_cftr.tsv +
    data/clinvar_cftr.release.json.
    """
    fp = _extract(DATA_DIR / "clinvar_cftr.tsv")
    if not fp.exists():
        raise FileNotFoundError(f"{fp} missing. Run the fetch cell in benchmark/00_clinvar.ipynb.")
    df = pd.read_csv(fp, sep="\t", low_memory=False,
                     dtype={"#AlleleID": "string", "VariationID": "string",
                            "Chromosome": "string", "ReferenceAlleleVCF": "string",
                            "AlternateAlleleVCF": "string"})
    for col in ("#AlleleID", "Chromosome", "PositionVCF"):
        if col not in df.columns:
            raise KeyError(
                f"{fp.name} has no {col!r} column — it predates the coordinate/allele-id "
                "columns. Delete it and data/clinvar_cftr.release.json, then re-run the "
                "fetch cell in benchmark/00_clinvar.ipynb.")
    df["protein_variant"] = df["Name"].apply(extract_hgvsp_from_name).fillna("")
    out = pd.DataFrame({
        "allele_id":      df["#AlleleID"],
        "variation_id":   df["VariationID"],
        "hgvs_name":      df["Name"],
        "cdna_name":      df["Name"].apply(extract_hgvsc_from_name).fillna(""),
        "chrom":          df["Chromosome"],
        "pos":            pd.to_numeric(df["PositionVCF"], errors="coerce"),
        "ref":            df["ReferenceAlleleVCF"],
        "alt":            df["AlternateAlleleVCF"],
        "protein_variant": df["protein_variant"],
        "clinvar_sig":    df["ClinicalSignificance"],
        "clinsig_simple": df.get("ClinSigSimple"),
        "variant_type":   df.get("Type"),
        "review_status":  df.get("ReviewStatus"),
    })
    release_fp = _extract(DATA_DIR / "clinvar_cftr.release.json")
    if release_fp.exists():
        import json
        out["clinvar_release"] = json.loads(release_fp.read_text())["resolved_version"]
    else:
        out["clinvar_release"] = "unknown (pre-dates release tracking; re-run the fetch cell)"
    out["source"] = "REAL"
    # ClinVar's "no VCF form" sentinel must not survive as a coordinate. A row is either a
    # complete coordinate or none; anything in between means the file changed convention.
    pos = out["pos"].astype("Int64")
    no_pos = (pos.isna() | (pos < 0)).fillna(True)
    no_ref = out["ref"].isna() | out["ref"].str.lower().isin(["na", ""]).fillna(False)
    no_alt = out["alt"].isna() | out["alt"].str.lower().isin(["na", ""]).fillna(False)
    if not ((no_pos == no_ref) & (no_pos == no_alt)).all():
        raise ValueError(
            "some ClinVar rows carry part of a VCF coordinate but not all of it; the "
            "'PositionVCF = -1, alleles na' sentinel no longer describes this file.")
    out["pos"] = pos.mask(no_pos)
    out.loc[no_pos, ["ref", "alt"]] = pd.NA
    return out.reset_index(drop=True)


def load_clinvar_history(strict: bool = False) -> pd.DataFrame:
    """When ClinVar first called each CFTR variant pathogenic, from its own archive (REAL).

    The temporal-leakage answer for the ClinVar truth set. ``variant_summary`` is a
    snapshot, not a history -- ``LastEvaluated`` is the most recent review, which points
    the wrong way in time -- but NCBI archives the snapshot monthly back to 2015, so the
    history is reconstructed by reading the archive. Built by the history section of
    benchmark/00_clinvar.ipynb via benchmark/clinvar_history.py ->
    data/clinvar_history.csv. Columns:
      allele_id       ClinVar's #AlleleID -- the walk's join key, the only identifier
                      present in every archived release (VariationID starts at 2018-12)
      variation_id    carried from the newest release so this joins to load_clinvar()
      clinvar_first_pathogenic  first archived release whose aggregate classification is
                      a clean Pathogenic / Likely pathogenic / Pathogenic-Likely
                      pathogenic call. Empty if ClinVar has never called it pathogenic.
      clinvar_pathogenic_date_basis  how to read that date, as a stored column rather
                      than something each caller re-derives:
                        'observed'         a real date from the archive
                        'left_censored'    already pathogenic at the earliest archived
                                           release, so the value is a BOUND, not a date
                        'never_pathogenic' ClinVar has never called it pathogenic
      clinvar_first_benign      the same, for the BENIGN side: first release whose
                      aggregate is benign / likely benign / benign-likely benign. Without
                      it a hold-out keeps every positive and drops every negative, leaving
                      specificity and AUROC undefined while sensitivity still computes.
      clinvar_benign_date_basis  'observed' / 'left_censored' / 'never_benign'. Its own
                      never-marker, so a basis column always says which label it describes.
                      'conflicting', 'uncertain significance' and 'not provided' are in
                      NEITHER column -- a VUS is the unsolved case, not a benign call.
      clinvar_first_seen        first archived release the variant appears in at all
      clinvar_class_changes     how many times the canonical classification changed
      clinvar_ever_withdrawn    was pathogenic at one release and not at a later one
                                (a round trip counts -- pair with the current column)
      clinvar_current_significance  canonical classification at the newest release
      clinvar_in_current_release, clinvar_history_release, source

    ⚠ **'Conflicting' is not counted as pathogenic.** Labs disagreeing is not a clean
    label a model could have trained on, and folding it in would inflate every hold-out --
    the same argument benchmark/00 section 4 makes about not resolving conflicts yourself.

    ⚠ **Annual sampling.** One release per year, matching TOOL_YEAR's year granularity,
    so a variant dated to a release became pathogenic sometime in the preceding twelve
    months. ⚠ **Left-censored** at the earliest archived release in the series.

    Missing extract -> warns and returns empty (strict=True raises). ClinVar is public
    domain; the extract is kept local only because it is bulky and trivially rebuilt.
    """
    if CLINVAR_HIST_CSV.exists():
        df = pd.read_csv(CLINVAR_HIST_CSV, dtype={"allele_id": "string",
                                                  "variation_id": "string"})
        df["source"] = "REAL"
        return df
    _missing_extract("ClinVar history", CLINVAR_HIST_CSV, strict)
    return pd.DataFrame(columns=[
        "allele_id", "variation_id", "clinvar_first_pathogenic",
        "clinvar_pathogenic_date_basis", "clinvar_first_benign",
        "clinvar_benign_date_basis", "clinvar_first_seen",
        "clinvar_class_changes", "clinvar_ever_withdrawn",
        "clinvar_current_significance", "clinvar_in_current_release",
        "clinvar_history_release", "source"])


def load_cftr2_history_long(strict: bool = False) -> pd.DataFrame:
    """CFTR2's per-variant determination at EVERY release (REAL) — the uncollapsed table.

    One row per variant per release: ``variant_key``, ``release_date``,
    ``determination_raw`` (CFTR2's exact string) and ``determination`` (normalised), plus
    ``cdna_name`` and ``censored_observation``. ``load_cftr2_history()`` is the per-variant
    summary derived from this; read this one when a summary column would hide the thing you
    are looking at — an individual reclassification, or what a variant was called at a
    specific release.

    Built alongside the summary by benchmark/01_cftr2.ipynb section 2. Gitignored: a
    per-variant table of CFTR2 determinations is exactly what its terms forbid
    republishing, so aggregate before printing. Missing extract -> warns and returns empty
    (strict=True raises). Cite CFTR2 (cftr2.org) if you use it.
    """
    if CFTR2_HIST_LONG_CSV.exists():
        df = pd.read_csv(CFTR2_HIST_LONG_CSV, dtype={"variant_key": "string"})
        df["source"] = "REAL"
        return df
    _missing_extract("CFTR2 history (long)", CFTR2_HIST_LONG_CSV, strict)
    return pd.DataFrame(columns=[
        "variant_key", "release_date", "determination_raw", "determination",
        "cdna_name", "censored_observation", "source"])


def load_clinvar_history_long(strict: bool = False) -> pd.DataFrame:
    """ClinVar's aggregate classification at EVERY archived release (REAL) — uncollapsed.

    One row per variant per release: ``release``, ``allele_id``, ``name``,
    ``significance`` (ClinVar's exact aggregate string), ``significance_canon``
    (normalised), ``review_status`` and ``is_pathogenic``. The star rating moves too, so a
    variant can keep its call and change how much that call is worth.
    ``load_clinvar_history()`` is the per-variant summary derived from this.

    Built alongside the summary by benchmark/00_clinvar.ipynb section 5. ClinVar is public
    domain, so this could ship; it is kept local only because it is bulky and rebuilt by
    running that cell. Missing extract -> warns and returns empty (strict=True raises).
    """
    if CLINVAR_HIST_LONG_CSV.exists():
        df = pd.read_csv(CLINVAR_HIST_LONG_CSV, dtype={"allele_id": "string"})
        df["source"] = "REAL"
        return df
    _missing_extract("ClinVar history (long)", CLINVAR_HIST_LONG_CSV, strict)
    return pd.DataFrame(columns=[
        "release", "allele_id", "name", "significance", "significance_canon",
        "review_status", "is_pathogenic", "source"])


# =============================================================================
# 4. Missense predictors — EVE / ESM1b / REVEL / PrimateAI
#    REAL when the data/*.csv extract exists; DEMO fallback otherwise.
# =============================================================================
# Each loader returns REAL scores once you have run its owning notebook's build
# cell to produce `data/<tool>.csv` locally (see data/README.md). None of those CSVs ship in
# the repo (data/ is gitignored), so on a fresh clone every loader falls back to
# the small curated DEMO table below. The returned `source` column ("REAL"/"DEMO")
# always tells you which you got; pass strict=True to raise instead of falling back.
#
# demo columns: protein_variant, eve_score, esm1b_score, revel_score, primate_ai_score
_DEMO_MISSENSE = [
    # protein_variant, am, eve, esm1b, revel, primate_ai, cftr2_class, clinvar_sig, gnomad_af
    ("G551D", 0.999, 0.98, -12.1, 0.94, 0.93, "CF-causing",  "Pathogenic",             1.3e-4),
    ("F508del", None, None, None,  None, None, "CF-causing",  "Pathogenic",             None ),  # not a missense
    ("R117H", 0.34, 0.42, -4.1,  0.52, 0.44, "CF-causing (mild)", "Pathogenic",         2.5e-3),
    ("R334W", 0.92, 0.90, -9.2,  0.88, 0.85, "CF-causing",  "Pathogenic",               1.1e-4),
    ("G85E",  0.95, 0.93, -10.1, 0.90, 0.88, "CF-causing",  "Pathogenic",               8.0e-5),
    ("D1152H",0.695,0.61, -5.4,  0.672,0.60, "VUS",         "Conflicting interpretations", 4.2e-5),
    ("R668C", 0.20, 0.18, -3.1,  0.22, 0.28, "Not CF-causing","Benign",                 3.0e-3),
    ("Tyr161Cys", 0.891, 0.832, -7.2, 0.872, 0.841, "VUS", "Uncertain significance",    6.4e-6),
    ("Gly970Asp", 0.831, 0.773, -6.4, 0.812, 0.782, "VUS", "Uncertain significance",    4.1e-6),
    ("Ser912Leu", 0.805, 0.742, -6.2, 0.782, 0.751, "VUS", "Uncertain significance",    2.3e-6),
    ("Val520Phe", 0.778, 0.718, -6.0, 0.755, 0.731, "VUS", "Uncertain significance",    5.4e-6),
    ("His949Tyr", 0.762, 0.741, -5.6, 0.741, 0.700, "VUS", "Uncertain significance",    1.1e-5),
    ("Pro205Ser", 0.741, 0.700, -5.1, 0.719, 0.660, "VUS", "Uncertain significance",    8.7e-6),
    ("M470V", 0.09, 0.12, -1.8, 0.10, 0.30, "Not CF-causing", "Benign",                 0.45  ),
]
_DEMO_COLS = ["protein_variant", "am_score", "eve_score", "esm1b_score",
              "revel_score", "primate_ai_score", "cftr2_class", "clinvar_sig", "gnomad_af"]


def _demo_frame() -> pd.DataFrame:
    df = pd.DataFrame(_DEMO_MISSENSE, columns=_DEMO_COLS)
    df["source"] = "DEMO"
    return df


def _missing_extract(name: str, path: Path, strict: bool) -> None:
    """Signal that a REAL extract CSV is absent, before falling back to DEMO.

    Under ``strict=True`` this raises FileNotFoundError; otherwise it warns so the
    silent demo fallback becomes visible. Keeps the teaching convenience (the repo
    ships no data, so a fresh clone still runs) without letting a broken/missing
    extract masquerade as a successful REAL load.
    """
    msg = (f"{name}: real extract not found at {path} — returning the DEMO "
           f"fallback table (source='DEMO'). Run the build cell in that tool's "
           f"own notebook (see data/README.md), or pass strict=True to raise.")
    if strict:
        raise FileNotFoundError(msg)
    warnings.warn(msg, stacklevel=3)


_AA3TO1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V",
}
_THREE_RE = re.compile(r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")


def three_to_one(protein_variant: str) -> str:
    """Normalise a missense key to the 1-letter form used by the REAL tables.

    'Tyr161Cys' -> 'Y161C'. Already-1-letter keys (e.g. 'G551D') and anything that
    isn't a simple 3-letter missense are returned unchanged. Use this to join the
    curated DEMO variants (some keyed 3-letter) onto REAL EVE/AlphaMissense/ClinVar,
    which use 1-letter keys — the "join hygiene" issue the README's key table covers.
    """
    if not isinstance(protein_variant, str):
        return protein_variant
    m = _THREE_RE.match(protein_variant.strip())
    if not m:
        return protein_variant
    wt, pos, mt = m.group(1), m.group(2), m.group(3)
    if wt in _AA3TO1 and mt in _AA3TO1:
        return f"{_AA3TO1[wt]}{pos}{_AA3TO1[mt]}"
    return protein_variant


def load_eve(demo: bool = False, strict: bool = False) -> pd.DataFrame:
    """EVE score per CFTR missense variant.

    EVE (Evolutionary model of Variant Effect, Frazer 2021) is an UNSUPERVISED
    deep generative model trained on the multiple-sequence alignment of the
    protein family — it scores how well a variant fits evolutionary constraint.
    Score in [0,1], higher = more damaging. No clinical labels used → low
    circularity vs ClinVar.

    Two interpretations of the score exist and they are not the same line:
      * `eve_class` — the label EVE ships (`EVE_classes_75_pct_retained_ASM`): the same
        0.5 midpoint, with the variants whose binary entropy is highest set to Uncertain.
        Entropy is symmetric in the score, so the Uncertain band is centred on 0.5: across
        the 26,809 CFTR variants it runs from about 0.359 to 0.641 and holds 20.6% of them.
      * `call_from_score(score, "eve")` — the 0.5 midpoint in THRESHOLDS with no
        abstention.
    The two agree on every variant `eve_class` decides; they differ only inside the band,
    where the first says Uncertain and the second still picks a side.

    REAL if the extract exists (`data/eve_cftr_2021-08.csv`, ~26,809 scored
    variants), built by the manual-download build cell in tools/03_eve.ipynb
    from the EVE release (evemodel.org, CFTR = UniProt P13569); keyed by the
    1-letter protein_variant. Columns:
    protein_variant, eve_score, eve_class, eve_release, source. `eve_release` is
    the timestamp EVE's own team embedded in the release zip when they packaged
    CFTR_HUMAN.csv (read from the zip's internal metadata, not a download date) —
    see data/eve_cftr_2021-08.release.json. The extract is gitignored, so on a
    fresh clone this falls back to the tiny curated DEMO table (source='DEMO')
    with a warning — pass strict=True to raise instead, or demo=True to request the
    DEMO table silently.
    """
    eve_fp = _extract(EVE_CSV)
    if not demo and eve_fp.exists():
        df = pd.read_csv(eve_fp, dtype={"protein_variant": "string"})
        df["source"] = "REAL"
        release_fp = _extract(EVE_CSV.with_suffix("").with_suffix(".release.json"))
        if release_fp.exists():
            import json
            df["eve_release"] = json.loads(release_fp.read_text())["zip_member_packaged_at"]
        else:
            df["eve_release"] = "unknown (pre-dates release tracking; re-run the build cell)"
        return df[["protein_variant", "eve_score", "eve_class", "eve_release", "source"]]
    if not demo:
        _missing_extract("EVE", EVE_CSV, strict)
    d = _demo_frame()
    return d[["protein_variant", "eve_score", "source"]].dropna(subset=["eve_score"])


def load_esm1b(demo: bool = False, strict: bool = False) -> pd.DataFrame:
    """ESM1b LLR per CFTR missense variant — REAL if the extract exists.

    ESM1b (Brandes 2023) is a protein LANGUAGE model. It scores a variant by the
    log-likelihood ratio (LLR) of the mutant vs wild-type amino acid — a more
    NEGATIVE LLR means the model finds the mutation more surprising/damaging.
    Cut: LLR <= -7.5 ~ pathogenic. Unsupervised → low circularity.

    REAL if the extract exists: full CFTR **saturation** LLR (~28,120 variants, all
    1,480 residues) from `data/esm1b_cftr.csv`, built by the manual-download build
    cell in tools/04_esm1b.ipynb from the ntranoslab esm_variants release
    (canonical UniProt **P13569**). protein_variant
    keyed. Columns: protein_variant, esm1b_score, esm1b_release, source.
    `esm1b_release` is the timestamp the ntranoslab release zip embeds for
    P13569_LLR.csv (read from the zip's own internal metadata, not a download
    date) — see data/esm1b_cftr.release.json. The extract is gitignored → fresh
    clone falls back to the DEMO table (source='DEMO') with a warning;
    strict=True raises, demo=True is silent.
    """
    if not demo and ESM1B_CSV.exists():
        df = pd.read_csv(ESM1B_CSV, dtype={"protein_variant": "string"})
        df["source"] = "REAL"
        release_fp = DATA_DIR / "esm1b_cftr.release.json"
        if release_fp.exists():
            import json
            df["esm1b_release"] = json.loads(release_fp.read_text())["zip_member_packaged_at"]
        else:
            df["esm1b_release"] = "unknown (pre-dates release tracking; re-run the build cell)"
        df["esm1b_call"] = df["esm1b_score"].apply(lambda s: call_from_score(s, "esm1b"))
        return df[["protein_variant", "esm1b_score", "esm1b_call", "esm1b_release", "source"]]
    if not demo:
        _missing_extract("ESM1b", ESM1B_CSV, strict)
    d = _demo_frame()
    return d[["protein_variant", "esm1b_score", "source"]].dropna(subset=["esm1b_score"])


def load_revel(demo: bool = False, strict: bool = False) -> pd.DataFrame:
    """REVEL score per CFTR missense variant — REAL if the extract exists.

    REVEL (Ioannidis 2016) is a SUPERVISED random-forest ENSEMBLE of 13 other
    predictors, trained on curated pathogenic/benign variants. Score in [0,1];
    the ACMG calibration (Pejaver 2022) gives GRADED cut-points, of which 0.75
    is a common single 'likely pathogenic' point.

    ⚠ CIRCULARITY: REVEL's training labels share lineage with ClinVar/HGMD, so
    'REVEL disagrees with ClinVar' can partly reflect label leakage, not
    independent evidence. See tools/05_revel.ipynb section 2.

    REAL if the extract exists: genome-wide REVEL v1.3 for CFTR (~9,730 variants)
    from `data/revel_cftr_v1.3.csv`, built by the manual-download build cell in
    tools/05_revel.ipynb. **Keyed by genomic
    coordinate** (chrom,pos,ref,alt) — the REVEL table has no protein position, so
    join it onto observed variants by coordinate, not protein_variant. (CFTR is
    plus-strand, so the coding alleles match the genomic ref/alt directly.)

    REVEL's raw file tags each row with the Ensembl transcript ID(s) that share
    that exact amino-acid call at that site. This loader keeps ONLY rows tagged
    with CFTR's canonical transcript (ENST00000003084, matching MANE NM_000492.4
    — the same transcript every other join in this toolkit assumes). Raw rows
    tagged only with other CFTR transcripts are dropped: verified against live
    Ensembl VEP (tools/05_revel.ipynb) that REVEL's non-canonical-only rows here
    don't match current transcript annotation at all (0/1096 agreement) and sit
    on a transcript Ensembl itself flags as CDS-start-unconfirmed — not a second
    opinion about CFTR biology, just stale/unreliable data.

    `revel_release` is the timestamp the release zip embeds for its one member,
    `revel_with_transcript_ids` (read from the zip's own internal metadata, not a
    download date) — see data/revel_cftr_v1.3.release.json. Non-commercial
    license. The extract is gitignored → fresh clone falls back to the DEMO table
    (source='DEMO') with a warning; strict=True raises, demo=True is silent.
    """
    CANONICAL_TRANSCRIPT = "ENST00000003084"  # MANE-matching CFTR transcript, same as every join in this toolkit
    if not demo and REVEL_CSV.exists():
        df = pd.read_csv(REVEL_CSV)
        df["chrom"] = df["chrom"].astype(str)
        is_canonical = df["ensembl_transcriptid"].apply(
            lambda t: CANONICAL_TRANSCRIPT in str(t).split(";"))
        df = (df[is_canonical]
                .drop_duplicates(["chrom", "pos", "ref", "alt"]).reset_index(drop=True))
        df["source"] = "REAL"
        release_fp = DATA_DIR / "revel_cftr_v1.3.release.json"
        if release_fp.exists():
            import json
            df["revel_release"] = json.loads(release_fp.read_text())["zip_member_packaged_at"]
        else:
            df["revel_release"] = "unknown (pre-dates release tracking; re-run the build cell)"
        df["revel_call"] = df["revel_score"].apply(lambda s: call_from_score(s, "revel"))
        return df
    if not demo:
        _missing_extract("REVEL", REVEL_CSV, strict)
    d = _demo_frame()
    return d[["protein_variant", "revel_score", "source"]].dropna(subset=["revel_score"])


def load_primateai(demo: bool = False, strict: bool = False) -> pd.DataFrame:
    """PrimateAI score per CFTR missense variant — REAL if the extract exists.

    PrimateAI (Sundaram 2018) is a deep net trained SEMI-supervised on common
    human & non-human primate missense variants as a proxy for benignity.
    Score in [0,1]; >= 0.803 ~ pathogenic. Medium circularity.

    REAL if the extract exists: **PrimateAI's own native genome-wide release**
    (Sundaram et al. 2018, Illumina BaseSpace, v0.2, hg38) for CFTR, from
    `data/primateai_cftr.csv`, built by the manual-download build cell in
    tools/06_primateai.ipynb. **Coordinate-keyed** (chrom,pos,ref,alt) — no
    protein-position column in the source file, so bridge to protein_variant via
    gnomAD when needed (see the worked-example panel in tools/06 for the
    pattern). Near-saturating for CFTR: ~9,722 of the gene's 9,730 true possible
    missense SNVs (verified in tools/05), scored under a single UCSC transcript
    (`uc003vjd`) confirmed to be CFTR's canonical transcript (matches
    ENST00000003084 / MANE NM_000492.4) — no multi-transcript ambiguity.
    **Research use only** (Illumina, 2018 — see `data_manifest.json`; more
    restrictive than a generic "non-commercial" note). `primateai_release` is
    the release file's own embedded gzip timestamp (2018-09-04) — see
    data/primateai_cftr.release.json. The extract is
    gitignored → fresh clone falls back to the DEMO table (source='DEMO') with a
    warning; strict=True raises, demo=True is silent.
    """
    if not demo and PRIMATEAI_CSV.exists():
        df = pd.read_csv(PRIMATEAI_CSV)
        df["chrom"] = df["chrom"].astype(str)
        df["source"] = "REAL"
        release_fp = DATA_DIR / "primateai_cftr.release.json"
        if release_fp.exists():
            import json
            df["primateai_release"] = json.loads(release_fp.read_text())["gzip_embedded_date"]
        else:
            df["primateai_release"] = "unknown (pre-dates release tracking; re-run the build cell)"
        df["primate_ai_call"] = df["primate_ai_score"].apply(
            lambda s: call_from_score(s, "primate_ai"))
        return df
    if not demo:
        _missing_extract("PrimateAI", PRIMATEAI_CSV, strict)
    d = _demo_frame()
    return d[["protein_variant", "primate_ai_score", "source"]].dropna(subset=["primate_ai_score"])


def load_cftr2(demo: bool = False, strict: bool = False) -> pd.DataFrame:
    """CFTR2 clinical-functional class per CFTR variant — REAL if the extract exists.

    CFTR2 (cftr2.org) is the clinical-functional reference for CF: it labels
    variants as 'CF-causing', 'Varying clinical consequence', 'Non CF-causing',
    or 'No interpretation available', based on patient data + in-vitro CFTR
    function. Its *in-vitro functional-assay* axis is evidence ClinVar largely
    lacks, so CFTR2 is **partially** more orthogonal than ClinVar for benchmarking.
    ⚠ It is NOT an independent gold standard: CFTR2 and ClinVar share clinical/
    patient evidence, ClinVar entries cite CFTR2, and CFTR2 informs the ACMG CFTR
    guidance that ClinVar submitters follow — so benchmarking against it is not
    circularity-free (tools/05_revel.ipynb section 2).

    The full public CFTR2 variant list, built from a manually-downloaded cftr2.org
    workbook by the build cell in benchmark/01_cftr2.ipynb into ``data/cftr2_cftr.csv``.
    The extract mirrors the sheet: 2,097 rows = the 2,092 variants CFTR2's header counts
    plus five trailing footnote lines, which carry no ``cftr2_class``. Filter on
    ``cftr2_class.notna()`` before counting variants.

    Coordinates (``grch38_chr/pos/ref/alt``) are missing for the variants CFTR2 gives none
    for; ``cftr2_coord_note`` holds the workbook's own reason. ``grch38_chr`` reads as
    float (7.0) because of those gaps, so cast through a nullable integer before building
    a string key. ``cftr2_n_coords`` counts the distinct alleles behind the row's cDNA
    name: a pipe-combined name (``c.3845G>A|c.3846G>A``) stands for two or three, and the
    row carries only the first one's coordinate. Returns a 1-letter
    ``protein_variant`` key (e.g. 'G551D') for the ~780 simple-missense variants
    so it joins onto the AlphaMissense/gnomAD tables; non-missense rows carry an
    empty key but keep their legacy/cDNA names and genomic coordinates. Also
    returns ``cftr2_release``: the release date embedded in whichever workbook
    was actually used to build the extract (from ``data/cftr2_cftr.release.json``,
    written alongside it). Past releases stay downloadable from cftr2.org at
    ``sites/default/files/CFTR2_<DDMonthYYYY>.xlsx`` (verified: all 12 in the
    series fetch byte-identical to local copies), so pinning a past run means
    pointing the build cell at that release's workbook.

    The extract is gitignored (CFTR2's data-use terms allow local use; rebuild it
    yourself from cftr2.org — see data/README.md), so a fresh clone falls back to
    the tiny embedded curated set (source='DEMO') with a warning; strict=True
    raises, demo=True is silent. Please cite CFTR2 (cftr2.org) if you use it.
    """
    if not demo and CFTR2_CSV.exists():
        df = pd.read_csv(CFTR2_CSV, dtype={"protein_variant": "string"})
        df["protein_variant"] = df["protein_variant"].fillna("")
        release_fp = DATA_DIR / "cftr2_cftr.release.json"
        if release_fp.exists():
            import json
            df["cftr2_release"] = json.loads(release_fp.read_text())["release_date"]
        else:
            df["cftr2_release"] = "unknown (pre-dates release tracking; re-run the build cell)"
        df["source"] = "REAL"
        return df
    if not demo:
        _missing_extract("CFTR2", CFTR2_CSV, strict)
    d = _demo_frame()
    return d[["protein_variant", "cftr2_class", "source"]]


def load_cftr2_alleles() -> pd.DataFrame:
    """CFTR2 at allele level: one row per name in a variant's cDNA field (REAL, local only).

    ``load_cftr2()`` has one row per CFTR2 variant, and a variant whose cDNA name is
    pipe-combined (``c.3845G>A|c.3846G>A``) stands for two or three alleles of which that
    row carries one coordinate. This table carries all of them, which is what a join
    against an allele-level source (ClinVar, any VCF-keyed predictor) needs. Columns:
      legacy_name   CFTR2's stable variant key — joins load_cftr2() for class and counts
      cdna_name     the variant's full cDNA field, as in load_cftr2()
      allele_cdna   this allele's own cDNA name
      allele_n, n_alleles   position of this allele among the variant's, and how many
      chrom, pos, ref, alt  GRCh38 VCF-style coordinate, same names and types as
                    load_clinvar() (chrom is text, pos nullable Int64); missing where
                    CFTR2 gives none
      cftr2_coord_note      the workbook's reason for a missing coordinate
      cftr2_release, source
    Every one of the release's variants appears at least once, with or without a
    coordinate. Built by the build cell in benchmark/01_cftr2.ipynb; never committed.
    """
    fp = DATA_DIR / "cftr2_cftr_alleles.csv"
    if not fp.exists():
        raise FileNotFoundError(f"{fp} missing. Run the build cell in benchmark/01_cftr2.ipynb.")
    df = pd.read_csv(fp, dtype={"legacy_name": "string", "cdna_name": "string",
                                "allele_cdna": "string", "chrom": "string", "pos": "Int64",
                                "ref": "string", "alt": "string", "cftr2_coord_note": "string"})
    import json
    df["cftr2_release"] = json.loads((DATA_DIR / "cftr2_cftr.release.json").read_text())["release_date"]
    df["source"] = "REAL"
    return df


def load_benchmark_alignment() -> pd.DataFrame:
    """ClinVar's rows lined up with CFTR2's variants (REAL, local only).

    Built by benchmark/02_clinvar_cftr2.ipynb. Three kinds of row in one table: a matched
    (CFTR2 allele, ClinVar row) pair, a CFTR2 variant ClinVar does not have, and a ClinVar
    row CFTR2 does not have. Columns:
      legacy_name, allele_cdna   the CFTR2 variant and which of its alleles (missing on a
                                 ClinVar-only row)
      allele_id, clinvar_cdna    the ClinVar row (missing on a CFTR2-only row)
      basis          how the pair was found: 'coordinate, names agree', 'coordinate, names
                     differ', 'cDNA name only', or 'not found'
      shared_clinvar_row   True for a name match that lands on a ClinVar row another CFTR2
                     variant owns by coordinate; exclude these to count ClinVar rows once
      why_not        for a CFTR2-only variant, why no ClinVar row was found
      cftr2_class, clinvar_sig, review_status   both sources' own labels, side by side —
                     never merged into one call
      clinvar_release, cftr2_release, source
    One CFTR2 variant can match several ClinVar rows (a pipe-combined cDNA name stands for
    several alleles), so count variants with ``legacy_name.nunique()``, not ``len``.
    """
    fp = DATA_DIR / "cftr2_cftr_clinvar_alignment.csv"
    if not fp.exists():
        raise FileNotFoundError(f"{fp} missing. Run benchmark/02_clinvar_cftr2.ipynb.")
    df = pd.read_csv(fp, dtype={"legacy_name": "string", "allele_cdna": "string",
                                "allele_id": "string", "clinvar_cdna": "string",
                                "why_not": "string"})
    df["source"] = "REAL"
    return df


def load_cftr2_demo() -> pd.DataFrame:
    """Tiny embedded CFTR2 class table (DEMO). Prefer load_cftr2() for the full
    REAL list; kept for the early teaching cells that predate the real loader."""
    d = _demo_frame()
    return d[["protein_variant", "cftr2_class", "source"]]


def load_cftr2_history(strict: bool = False) -> pd.DataFrame:
    """When CFTR2 first called each variant CF-causing, from its own release series (REAL).

    The temporal-leakage answer for the CFTR2 truth set. CFTR2's workbook has no
    per-variant date field, but every release carries a *previous version* determination
    column naming the preceding release, so twelve archived workbooks chain into a
    per-variant trajectory. Built by the history section of benchmark/01_cftr2.ipynb via
    benchmark/cftr2_history.py -> data/cftr2_history.csv. Columns:
      cdna_name        CFTR2's cDNA name at the most recent release ('' if the variant
                       has since been dropped from the list)
      variant_key      CFTR2's legacy name -- the join key, because it is the only name
                       stable across all twelve releases. CFTR2 Content: use it to join,
                       never print it (see data_manifest.json).
      cftr2_first_cf_causing   first release whose determination reads CF-causing
      cftr2_date_basis  how to read that date, NOT collapsed into it:
                        'observed'         a real date from the release series
                        'left_censored'    already CF-causing at the 2015-08-13 floor,
                                           so the value is a BOUND, not a date
                        'never_cf_causing' CFTR2 has never called it CF-causing
      cftr2_first_non_cf_causing  the same, for the BENIGN side: first release whose
                      determination reads 'Non CF-causing'. A hold-out filtered only on
                      the CF-causing date keeps every positive and drops every negative,
                      which leaves specificity and AUROC undefined while sensitivity still
                      computes and reads like accuracy.
      cftr2_non_cf_date_basis  'observed' / 'left_censored' / 'never_non_cf_causing'.
                      Its own never-marker, so a basis column always says which label it
                      describes. 'Varying clinical consequence' is NOT a negative and is
                      in neither column.
      cftr2_first_seen  first release the variant appears at all, any class
      cftr2_class_changes       how many times the determination changed
      cftr2_ever_withdrawn      was CF-causing at one release and not at a later one
                                (true for a round trip too -- pair it with
                                cftr2_current_determination to tell those apart)
      cftr2_current_determination  normalised class at the most recent release
      cftr2_in_current_release, cftr2_history_release, source

    ⚠ **Left-censored at 2015-08-13.** CFTR2's archive starts there, so F508del and 237
    other long-known alleles carry that date as a bound. It is not when they were
    discovered — F508del was reported in 1989. Every tool in TOOL_YEAR postdates the
    floor (REVEL 2016 is earliest), so training-cutoff hold-outs are still constructible;
    the censored bucket is simply "known before all of them".

    Reproducible: cftr2.org keeps every past release at a stable public path, and the
    notebook's build cell downloads any that are missing. Missing extract -> warns and
    returns empty (strict=True raises). Please cite CFTR2 (cftr2.org) if you use it.
    """
    if CFTR2_HIST_CSV.exists():
        df = pd.read_csv(CFTR2_HIST_CSV, dtype={"cdna_name": "string", "variant_key": "string"})
        df["cdna_name"] = df["cdna_name"].fillna("")
        df["source"] = "REAL"
        return df
    _missing_extract("CFTR2 history", CFTR2_HIST_CSV, strict)
    return pd.DataFrame(columns=[
        "cdna_name", "variant_key", "cftr2_first_cf_causing", "cftr2_date_basis",
        "cftr2_first_non_cf_causing", "cftr2_non_cf_date_basis",
        "cftr2_first_seen", "cftr2_class_changes", "cftr2_ever_withdrawn",
        "cftr2_current_determination", "cftr2_in_current_release",
        "cftr2_history_release", "source"])


# =============================================================================
# 5. SpliceAI / Pangolin — DEMO curated splice variants
# =============================================================================
# 9 hand-curated CFTR splice variants. The SpliceAI/Pangolin numbers below are
# ILLUSTRATIVE (source='DEMO'), NOT the output of a real SpliceAI/Pangolin run.
# The 6 CF-causing ones are genuine, well-known splice alleles; the 3 VUS
# (incl. the deep-intronic c.2657+120C>T) are teaching examples — do not treat
# c.2657+120C>T as a confirmed real observation.
#
# tuple: (variant_id, hgvs_c, legacy, type, cftr2_class, clinvar_sig,
#         chrom, pos, ref, alt, DS_AG, DS_AL, DS_DG, DS_DL, pangolin, cadd, note)
KNOWN_CF_SPLICE_VARIANTS = [
    ("7-117645994-C-T","c.3849+10246C>T","3849+10kb C>T","deep_intronic","CF-causing","Pathogenic",
     "7",117_645_994,"C","T", 0.81,0.03,0.02,0.01, 0.79, 24.2,
     "Creates cryptic exon 6b; 10.2 kb downstream of exon 22. Common in UK/N-European."),
    ("7-117587799-G-A","c.2657+5G>A","2789+5G>A","splice_site","CF-causing","Pathogenic",
     "7",117_587_799,"G","A", 0.02,0.01,0.91,0.05, 0.88, 27.8,
     "IVS14b+5G>A; weakens intron-14b donor. 5th most common CF variant in some populations."),
    ("7-117616814-A-G","c.3140-26A>G","3272-26A>G","deep_intronic","CF-causing","Pathogenic",
     "7",117_616_814,"A","G", 0.76,0.02,0.03,0.01, 0.73, 22.4,
     "New acceptor 26 bp upstream of exon 20. Common in Hispanic/Latino."),
    ("7-117587800-T-C","c.2657+3A>G","2657+3A>G","splice_site","CF-causing","Pathogenic",
     "7",117_587_800,"T","C", 0.02,0.01,0.88,0.04, 0.85, 26.1,
     "Donor splice-site variant intron 14b. Less common than 2657+5."),
    ("7-117548628-G-A","c.1210-34TG(12)T(5)","IVS8_5T","deep_intronic","VUS","Uncertain significance",
     "7",117_548_628,"G","A", 0.28,0.12,0.31,0.08, 0.22, 14.1,
     "Poly-T tract (5T/7T/9T) affects exon 9 skipping. 5T alone insufficient; 5T+TG12 raises risk."),
    ("7-117592260-C-T","c.2988+1G>A","2988+1G>A","splice_site","CF-causing","Pathogenic",
     "7",117_592_260,"C","T", 0.02,0.01,0.97,0.03, 0.96, 32.1,
     "Canonical +1 donor site, intron 16. Abolishes splicing."),
    ("7-117559590-G-A","c.1680-886A>G","1811+1.6kbA>G","deep_intronic","CF-causing","Pathogenic",
     "7",117_559_590,"G","A", 0.68,0.04,0.02,0.01, 0.65, 20.8,
     "New acceptor in intron 11, 1.6 kb from canonical donor."),
    ("7-117548735-A-G","c.1210A>G","syn context","synonymous","VUS","Uncertain significance",
     "7",117_548_735,"A","G", 0.18,0.05,0.14,0.06, 0.12, 11.3,
     "Coding synonymous near exon-intron boundary; possible ESR disruption."),
    ("7-117588032-C-T","c.2657+120C>T","c.2657+120C>T","deep_intronic","VUS","Uncertain significance",
     "7",117_588_032,"C","T", 0.54,0.03,0.02,0.01, 0.51, 17.9,
     "TEACHING EXAMPLE (synthetic): illustrative deep-intronic VUS. Not a confirmed real observation."),
]
_SPLICE_COLS = ["variant_id","hgvs_c","legacy_name","variant_type","cftr2_class","clinvar_sig",
                "chrom","pos","ref","alt","DS_AG","DS_AL","DS_DG","DS_DL",
                "pangolin_score","cadd_phred","note"]


def load_splice_demo() -> pd.DataFrame:
    """Curated CFTR splice variants with DEMO SpliceAI/Pangolin/CADD scores.

    SpliceAI (Jaganathan 2019) predicts, per position, the probability that a
    variant creates/destroys an acceptor or donor site: four deltas DS_AG
    (acceptor gain), DS_AL (acceptor loss), DS_DG (donor gain), DS_DL
    (donor loss), each 0–1. DS_max = max of the four. DS_max >= 0.5 = high
    impact, >= 0.2 = moderate. Pangolin (Zeng & Li 2022) is a similar model giving
    one 0–1 score.

    ⚠ The DS_/pangolin numbers here are DEMO (hand-authored). For real scores:
    SpliceAI — precomputed VCF from Illumina BaseSpace (login, see tools/07) or the
    Broad SpliceAI-lookup app; Pangolin — run the model locally (tools/08).

    ⚠ The COORDINATES here are hand-entered and several do not match GRCh38 — checked
    against CFTR2's authoritative columns and live Ensembl VEP: of the 9 rows, 5 name
    real CF splice alleles whose true positions differ from these by 5-30 kb (two also
    name the wrong ref/alt), and the other 4 cannot be resolved at all (a poly-T
    haplotype with no ref/alt, one variant labelled synthetic above, and two whose HGVS
    names Ensembl rejects because the reference base they claim is not what GRCh38 has).
    So this table is a teaching fixture, not data: do not join it to anything and do not
    quote a value from it. tools/07 scores the same alleles at authoritative coordinates.
    """
    df = pd.DataFrame(KNOWN_CF_SPLICE_VARIANTS, columns=_SPLICE_COLS)
    df["spliceai_ds_max"] = df[["DS_AG", "DS_AL", "DS_DG", "DS_DL"]].max(axis=1)
    df["source"] = "DEMO"
    return df


def load_spliceai(demo: bool = False, strict: bool = False) -> pd.DataFrame:
    """SpliceAI delta scores for CFTR — REAL if the extract exists.

    REAL if the extract exists: the precomputed Illumina **SpliceAI v1.3** scores for
    the whole CFTR region (`data/spliceai_cftr_2021_v1.3.csv`, 2,075,730 records),
    built by the manual-download build cell in tools/07_spliceai.ipynb (a hand-rolled
    .tbi seek, since pysam doesn't build on Windows). Keyed by genomic coordinate
    (chrom,pos,ref,alt); columns DS_AG/DS_AL/DS_DG/DS_DL and spliceai_ds_max
    (>= 0.5 high, >= 0.2 moderate). Join onto observed variants (e.g. gnomAD
    non-coding) by coordinate to build the real splice worklist.

    **The four deltas are the raw model output and are kept**; spliceai_ds_max is
    just their max, computed by the build cell and stored beside them, so the collapse
    is always reversible. The type of change is the biology (a high DS_DL means a real
    donor is being lost, a high DS_AG means a cryptic exon may be forming) — DS_max
    alone only says how alarming, so read the deltas, not just the headline. `symbol`
    carries the gene the release annotated the score against, kept so the CFTR filter
    is auditable rather than assumed.

    **SNVs *and* indels** (566,106 + 1,509,624). The indels matter: no missense
    predictor can score one, so without them every CFTR2 deletion/insertion would be
    invisible to every tool here — including F508del, which SpliceAI scores
    DS_max = 0.00 (correct: it is a folding defect, not a splice one).

    Built from the **masked** release of both classes, per Illumina's recommendation for
    variant interpretation. Each row still carries `score_type` ('masked'/'raw') and
    `variant_class` ('snv'/'indel'), because the build cell falls back to the raw file
    of whichever class you have not downloaded — so a mixed extract is possible and must
    stay visible rather than assumed. Masking is an annotation filter applied after the
    model runs: it zeroes gains at annotated splice sites and losses at unannotated
    positions, all-or-nothing (never a partial shrink), so raw >= masked always.
    Measured across all 2,075,730 CFTR records with all four files downloaded, DS_max
    agrees exactly 95.48% of the time (mean |diff| 0.0021) and 450 cross the 0.5 cut —
    but only one observed gnomAD non-coding variant and none of the 1,728 scored CFTR2
    variants. Don't compare a masked score against a raw one and call it biology.

    `spliceai_release` is the version the source VCFs state about *themselves* — the
    `##fileDate` and the SpliceAI annotation version in their own `##INFO` header line,
    not a download date — read from data/spliceai_cftr_2021_v1.3.release.json. The build
    cell writes that sidecar only when it actually builds the extract, from the exact
    files it scanned: stamping an extract that already exists would describe whatever is
    in data/ at that moment, which can differ from what produced it. An unstamped extract
    therefore reports "unknown" rather than a guess.

    The extract is gitignored (CC BY-NC 4.0) → fresh clone falls back to the 9
    curated variants (load_splice_demo) with a warning; strict=True raises,
    demo=True is silent. Note those hand-entered coordinates mostly do NOT
    reproduce against real precomputed SpliceAI (coordinate errors + limited
    deep-intronic coverage in the precomputed release).

    LICENSE: SpliceAI scores are CC BY-NC 4.0 (Jaganathan et al. 2019, PMID
    30661751). The ~26.6 GB + ~64.1 GB source VCFs stay external; cite SpliceAI + Illumina.
    """
    fp = _extract(SPLICEAI_CSV)
    if not demo and fp.exists():
        df = pd.read_csv(fp)
        release_fp = _extract(DATA_DIR / "spliceai_cftr_2021_v1.3.release.json")
        if release_fp.exists():
            import json
            df["spliceai_release"] = json.loads(release_fp.read_text())["resolved_version"]
        else:
            df["spliceai_release"] = "unknown (pre-dates release tracking; re-run the build cell)"
        df["spliceai_call"] = df["spliceai_ds_max"].apply(
            lambda s: call_from_score(s, "spliceai"))
        df["source"] = "REAL"
        return df
    if not demo:
        _missing_extract("SpliceAI", SPLICEAI_CSV, strict)
    return load_splice_demo()


def load_pangolin(demo: bool = False, strict: bool = False) -> pd.DataFrame:
    """Pangolin splice scores for CFTR — REAL if you have run the model.

    Pangolin (Zeng & Li 2022, Genome Biol 23:103, PMID 35449021,
    github.com/tkzeng/Pangolin) has no precomputed per-gene release and is not in
    dbNSFP, so real scores require RUNNING the model locally (weights bundled with the
    pip package; only the ~215 kb CFTR reference region is needed, no whole-genome
    download) — the build cell in tools/08_pangolin.ipynb does exactly that.
    Score 0-1, >= 0.5 high, >= 0.2 moderate; keyed by genomic coordinate.

    REAL if the extract exists (``data/pangolin_cftr.csv``). The build cell's default
    ``SCOPE = "cftr2"`` scores the CFTR2 variant list: 2,097 rows, of which 1,893 carry
    GRCh38 coordinates and 1,892 are scored (one event exceeds the aggregation window).
    ``SCOPE = "curated"`` scores just the 5 classic splice alleles as a fast check that
    the install works. **Both are ``source='REAL'``** — running the model over fewer
    variants narrows the coverage, not the authenticity, and ``DEMO`` in this module
    means hand-authored illustrative numbers, which model output never is. Rows that
    could not be scored are kept with an empty score and a ``skip_reason``, so coverage
    stays auditable instead of silently short.

    ⚠ ``pangolin_score`` IS a collapse, unlike SpliceAI's four retained deltas. The
    model emits two signals per position — the largest splice-usage *increase* (gain)
    and the largest *decrease* (loss) across the +/-50 bp window — and the build cell
    stores only ``max(gain, |loss|)``. So a 0.86 tells you the magnitude but not
    whether a site is being created or destroyed, and the extract cannot answer that
    without re-running the model. SpliceAI (tools/07) keeps its four deltas and can.

    Because Pangolin is run locally it reaches variant classes the precomputed
    masked-SNV SpliceAI release cannot (notably indels) — but note: a
    Pangolin score on a frameshift is a *splice* verdict, and "no splice impact" is
    usually correct and rarely the reason the variant is pathogenic.

    ``pangolin_release`` records two things, because they answer different questions.
    The **model's release** (Zeng & Li 2022) is the temporal anchor: it bounds what could
    have informed the model, which is what makes a hold-out by first-report date
    meaningful when this score is later used as evidence — see TOOL_YEAR and the
    circularity discussion in tools/05 section 2. The **run provenance** — pangolin
    package version, SHA-256 of the twelve weight files actually loaded, torch build and
    device, and the reference region — is what a rerun has to match to reproduce a score.
    Read from data/pangolin_cftr.release.json, which the build cell writes *while the
    model runs*, since neither survives in a finished CSV.

    If the file is absent this falls back to the hand-authored splice-demo pangolin
    values (with a warning; strict=True raises).
    """
    fp = _extract(PANGOLIN_CSV)
    if not demo and fp.exists():
        df = pd.read_csv(fp)
        release_fp = _extract(DATA_DIR / "pangolin_cftr.release.json")
        if release_fp.exists():
            import json
            df["pangolin_release"] = json.loads(release_fp.read_text())["resolved_version"]
        else:
            df["pangolin_release"] = "unknown (pre-dates release tracking; re-run the build cell)"
        df["pangolin_call"] = df["pangolin_score"].apply(
            lambda s: call_from_score(s, "pangolin"))
        return df  # source column set by the build cell (DEMO for curated scope)
    if not demo:
        _missing_extract("Pangolin", PANGOLIN_CSV, strict)
    d = load_splice_demo()
    return d[["variant_id", "hgvs_c", "legacy_name", "pangolin_score", "source"]]


def load_cadd(strict: bool = False) -> pd.DataFrame:
    """CADD v1.7 PHRED scores for every ClinVar / CFTR2 variant in CFTR — REAL or empty.

    CADD ships no per-gene file. ``tools/cadd_build.py`` caches one,
    ``data/cadd_cftr.csv``, over the union of both benchmarks' GRCh38 variants, by the
    two routes CADD itself offers:

    * ``cadd_route == "api_snv"`` — pre-scored SNVs from the range API. That endpoint
      truncates silently past 100 bases; the build never asks for more and asserts every
      requested position came back.
    * ``cadd_route == "online_scoring"`` — indels and multi-nucleotide substitutions,
      which the API does not serve, scored from scratch by CADD's own online pipeline
      from an uploaded VCF.

    One row per requested variant, scored or not: an unscored row keeps a
    ``skip_reason`` (``pending_online_scoring``, ``ref_equals_alt``, ...), so coverage is
    auditable. Keyed by genomic coordinate (chrom, pos, ref, alt). ``cadd_phred`` is the
    score to cut on — PHRED-scaled against all ~8.6e9 possible SNVs, so 10 = top 10%,
    20 = top 1% — and ``cadd_raw`` is the one CADD recommends for rank tests between sets.

    ``cadd_call`` is binary at PHRED 15 (see THRESHOLDS). ``cadd_release`` is the model's
    release — v1.7, 2024-01-05 — which is the temporal anchor (TOOL_YEAR); the run's own
    provenance is in data/cadd_cftr.release.json.

    There is no DEMO fallback: CADD has no hand-authored table in this module (the
    splice-demo panel carries a few illustrative ``cadd_phred`` values, which are not a
    substitute). If the extract is absent this warns and returns an EMPTY frame with the
    right columns; strict=True raises.

    LICENSE: free for non-commercial use; cite Schubach et al. 2024 (PMID 38183205).
    Do not republish the extract.
    """
    cols = ["chrom", "pos", "ref", "alt", "variant_class", "cadd_raw", "cadd_phred",
            "cadd_route", "skip_reason", "source", "cadd_release", "cadd_call"]
    fp = _extract(CADD_CSV)
    if not fp.exists():
        msg = (f"CADD: extract not found at {CADD_CSV} — returning an EMPTY table. Build it "
               f"with `python tools/cadd_build.py snv` (see data/README.md), or pass "
               f"strict=True to raise.")
        if strict:
            raise FileNotFoundError(msg)
        warnings.warn(msg, stacklevel=2)
        return pd.DataFrame(columns=cols)
    df = pd.read_csv(fp, dtype={"chrom": str, "ref": str, "alt": str,
                                "cadd_route": str, "skip_reason": str},
                     keep_default_na=False,
                     na_values={"cadd_raw": [""], "cadd_phred": [""]})
    release_fp = _extract(DATA_DIR / "cadd_cftr.release.json")
    if release_fp.exists():
        import json
        df["cadd_release"] = json.loads(release_fp.read_text())["resolved_version"]
    else:
        df["cadd_release"] = "unknown (no release stamp; re-run tools/cadd_build.py)"
    df["cadd_call"] = df["cadd_phred"].apply(lambda s: call_from_score(s, "cadd"))
    return df[cols]


# =============================================================================
# 6. Shared curated "worked-example" panel (splice)
# =============================================================================
# Known CF splice alleles for the splice-tool worked-example panel — looked up by
# CFTR2 cDNA name so each notebook can use the AUTHORITATIVE GRCh38 coordinates
# (not hand-entered ones). Each notebook scores this panel itself, inline, with
# its own loader, rather than this module holding scores for them.
A2_KNOWN_CDNA = ["c.2988+1G>A", "c.2657+5G>A", "c.3718-2477C>T", "c.3140-26A>G", "c.1680-886A>G"]

# The same five alleles under the legacy (pre-HGVS) CFTR numbering the older literature
# uses. Written out here from that published nomenclature, deliberately NOT read out of
# the CFTR2 extract: CFTR2's terms forbid republishing any portion of its content, and a
# notebook that printed its legacy-name column would be doing exactly that. Legacy
# numbering counts from an older cDNA start, so it does NOT line up with HGVS c. --
# '3120+1G>A' and 'c.2988+1G>A' are one variant. Display only; never a join key.
A2_KNOWN_LEGACY = {
    "c.2988+1G>A":    "3120+1G>A",
    "c.2657+5G>A":    "2789+5G>A",
    "c.3718-2477C>T": "3849+10kbC>T",
    "c.3140-26A>G":   "3272-26A>G",
    "c.1680-886A>G":  "1811+1634A>G",
}


# =============================================================================
# 7. Scoring helpers — turn a raw score into a 3-class call
# =============================================================================
def call_from_score(score, tool: str) -> str:
    """Map a raw score to {'pathogenic','uncertain','benign'} using THRESHOLDS.

    Respects each tool's direction (ESM1b: lower = worse). Returns 'na' if the
    score is missing. This is the single place the binary cut-points live, so a
    notebook can change a threshold and re-score consistently.
    """
    if score is None or (isinstance(score, float) and np.isnan(score)):
        return "na"
    t = THRESHOLDS[tool]
    if "high" in t:
        # SpliceAI / Pangolin publish impact tiers, not a pathogenic/benign cut: >= 0.5
        # "high impact", >= 0.2 "moderate". Mapped onto the same three words the other
        # tools use so one vocabulary runs through the predict/ series -- but read it as
        # "predicted to disrupt splicing", which is a mechanism claim, not a clinical
        # one. A splice model says nothing about a variant whose mechanism is not
        # splicing; predict/ restricts each tool to its own domain before scoring it.
        if score >= t["high"]:
            return "pathogenic"
        return "uncertain" if score >= t["moderate"] else "benign"
    if HIGHER_IS_WORSE.get(tool, True):
        if score >= t["path"]:
            return "pathogenic"
        if score < t["benign"]:
            return "benign"
        return "uncertain"
    else:                                   # lower = worse (ESM1b)
        if score <= t["path"]:
            return "pathogenic"
        return "benign" if score > t["benign"] else "uncertain"


# ─────────────────────────────────────────────────────────────────────────────
# Threshold-free metrics — AUROC / AUPRC, numpy only
# ─────────────────────────────────────────────────────────────────────────────
# The predict/ notebooks need these on hold-out sets small enough (17 CFTR2 negatives
# for a 2023 tool) that sensitivity/specificity at a single cut-point swing between 0
# and 1 on one variant. Written out rather than imported so the tie handling is visible
# and so the toolkit keeps its four-package dependency footprint (no scikit-learn).
def auroc(scores, labels) -> float:
    """Area under the ROC curve, via the rank identity. NaN if either class is empty.

    ``labels`` is boolean-like, True = the positive class. Uses the Mann-Whitney U
    form -- AUROC = P(score of a random positive > score of a random negative), with
    ties counted as half -- which is exact and needs no threshold sweep. Average ranks
    handle tied scores, which matter here: allele frequency has thousands of exact ties
    at the same low AC/AN.
    """
    s = pd.Series(scores).astype(float)
    y = pd.Series(labels).astype(bool).reindex(s.index)
    ok = s.notna()
    s, y = s[ok], y[ok]
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = s.rank(method="average")
    return float((ranks[y].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def auprc(scores, labels) -> float:
    """Average precision — area under the precision/recall curve. NaN if no positives.

    The honest metric when the positive class is rare: AUROC's denominator is dominated
    by the majority class, so a model can post a high AUROC while its top-ranked calls
    are mostly wrong. Reported alongside the positive-class base rate, which is what
    AUPRC must be compared against (a random ranker scores the base rate, not 0.5).

    Computed as sum((R_k - R_k-1) * P_k) over descending score, with all rows sharing a
    score collapsed into one step so tied scores cannot be ordered favourably.
    """
    s = pd.Series(scores).astype(float)
    y = pd.Series(labels).astype(bool).reindex(s.index)
    ok = s.notna()
    s, y = s[ok], y[ok]
    n_pos = int(y.sum())
    if n_pos == 0 or len(s) == 0:
        return float("nan")
    order = s.sort_values(ascending=False).index
    y_sorted = y.loc[order]
    # Collapse ties: one step per distinct score, not per row.
    grp = s.loc[order].reset_index(drop=True)
    last_of_tie = grp.ne(grp.shift(-1)).to_numpy()
    tp = y_sorted.cumsum().to_numpy()[last_of_tie]
    seen = np.arange(1, len(y_sorted) + 1)[last_of_tie]
    precision = tp / seen
    recall = tp / n_pos
    d_recall = np.diff(recall, prepend=0.0)
    return float((precision * d_recall).sum())


def binary_metrics(y_true, y_pred_positive) -> dict:
    """TP/FP/FN/TN plus sensitivity and specificity for two boolean arrays.

    Sensitivity/specificity come back as NaN when their denominator is empty, rather
    than 0 — an undefined rate and a rate of zero are different claims, and on the
    date-filtered hold-outs the negative class gets small enough that the difference
    decides whether a number should be reported at all.
    """
    y = pd.Series(y_true).astype(bool)
    p = pd.Series(y_pred_positive).astype(bool).reindex(y.index)
    tp = int((y & p).sum())
    fp = int((~y & p).sum())
    fn = int((y & ~p).sum())
    tn = int((~y & ~p).sum())
    return {"TP": tp, "FP": fp, "FN": fn, "TN": tn,
            "n_pos": tp + fn, "n_neg": tn + fp,
            "sensitivity": tp / (tp + fn) if (tp + fn) else float("nan"),
            "specificity": tn / (tn + fp) if (tn + fp) else float("nan")}


# ─────────────────────────────────────────────────────────────────────────────
# Amino-acid helpers (HGVS 3-letter → 1-letter short key, e.g. p.Gly551Asp→G551D)
# ─────────────────────────────────────────────────────────────────────────────
_AA3_TO_1 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Glu":"E","Gln":"Q",
             "Gly":"G","His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F",
             "Pro":"P","Ser":"S","Thr":"T","Trp":"W","Tyr":"Y","Val":"V","Ter":"*"}


def hgvsp_to_short(hgvsp) -> str | None:
    """p.Gly551Asp -> G551D  (the join key AlphaMissense/EVE/ESM1b use)."""
    if not hgvsp or (isinstance(hgvsp, float) and np.isnan(hgvsp)):
        return None
    s = str(hgvsp).replace("p.", "").replace("(", "").replace(")", "")
    for three, one in _AA3_TO_1.items():
        s = s.replace(three, one)
    return s or None


def extract_hgvsp_from_name(name) -> str | None:
    """Pull the protein change out of a ClinVar 'Name' field → short key.

    Only a complete substitution or stop is a key. The closing parenthesis is part of
    the match so that a longer description cannot be read by its first three tokens:
    'p.Glu726Argfs' is a frameshift, and without the anchor it returns 'E726R', which is
    a real AlphaMissense key for a different event.
    """
    import re
    if name is None:
        return None
    m = re.search(r"p\.([A-Z][a-z]{2}\d+[A-Z][a-z]{2}|[A-Z][a-z]{2}\d+Ter)\)", str(name))
    return hgvsp_to_short("p." + m.group(1)) if m else None


def extract_hgvsc_from_name(name) -> str | None:
    """Pull the cDNA change out of a ClinVar 'Name' field.

    'NM_000492.4(CFTR):c.1521_1523del (p.Phe508del)' -> 'c.1521_1523del'

    Corroboration only, never an authoritative join key. The transcript version
    is deliberately dropped so rows on NM_000492.3 compare against .4 ones, and
    that is exactly the kind of silent coercion that makes a string key unsafe:
    join on coordinates and use this to check the result. Returns None for the
    rows named on a genomic accession (NC_/NG_), which carry no c. at all.
    """
    import re
    if name is None:
        return None
    m = re.search(r":(c\.[^ ]+)", str(name))
    return m.group(1) if m else None


if __name__ == "__main__":
    # smoke test — prints each loader's row count and its ACTUAL source column
    # (REAL when the extract/cache exists, DEMO fallback otherwise), so the label
    # can never disagree with what was loaded. The three live-fetched loaders
    # (gnomAD, AlphaMissense, ClinVar) raise if data/ is missing; catch that so
    # the smoke test still completes.
    def _src(df):
        return df["source"].iloc[0] if len(df) and "source" in df else "n/a"

    def _try(label, fn):
        try:
            df = fn()
            print(f"{label:16}: {len(df):>7} rows  source={_src(df)}")
        except FileNotFoundError as exc:
            print(f"{label:16}: MISSING — {str(exc).splitlines()[0]}")

    _try("gnomAD all", load_gnomad_all)
    _try("gnomAD missense", load_gnomad_missense)
    _try("gnomAD noncoding", load_gnomad_noncoding)
    _try("AlphaMissense", load_alphamissense)
    _try("ClinVar", load_clinvar)
    _try("EVE", load_eve)          # REAL if data/eve_cftr_2021-08.csv exists, else DEMO
    _try("ESM1b", load_esm1b)
    _try("REVEL", load_revel)
    _try("PrimateAI", load_primateai)
    _try("CFTR2", load_cftr2)
    _try("SpliceAI", load_spliceai)
    _try("Pangolin", load_pangolin)
    _try("splice demo", load_splice_demo)
    _try("CADD", load_cadd)        # REAL if data/cadd_cftr.csv exists, else empty
