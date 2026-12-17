"""Shared machinery for the `predict/NN_<tool>.ipynb` series.

Every notebook in the series cross-checks one tool against both truth sets in the same
shape, so the alignment, coverage, description and scoring code lives here and each
notebook supplies only its own parameters. Identical code on both benchmarks is what
makes a difference in the results attributable to the data rather than to the method.

Nothing here knows about a particular tool: score and call columns, label vocabularies
and thresholds all arrive as arguments.

Functions, in the order a notebook uses them:

    coord_key             normalise any source onto one GRCh38 coordinate key
    join_coord            join a tool onto a benchmark by coordinate (the authoritative key)
    join_cdna             the same join by cDNA name (corroboration only)
    cdna_agreement        of the coordinate matches, how many carry the same cDNA name
    coverage              in-both / benchmark-only / tool-only, with the reason for each miss
    describe_by_category  per-category descriptive statistics of the tool's score
    violin                the score distribution per category, log axis
    evaluate              TP/FP/FN/TN, sensitivity, specificity, AUROC, AUPRC
    not_applicable        the same metrics row for a subset that is undefined for a tool
    rows_for              the per-variant output table in the series' shared schema
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# The coordinate join key, GRCh38 throughout. Every benchmark and tool in this repo is
# filtered or queried to GRCh38 at its own fetch (see the module docstring in
# benchmark/clinvar_history.py and the build cell of benchmark/01), so this is a shared
# frame of reference rather than an assumption made here.
KEY = ["chrom", "pos", "ref", "alt"]

# Display-only abbreviations for violin axes. The analysis always uses the full label.
SHORT_LABELS = {
    "Pathogenic": "Pathogenic",
    "Likely pathogenic": "Likely path.",
    "Pathogenic/Likely pathogenic": "Path./Likely path.",
    "Uncertain significance": "VUS",
    "Conflicting classifications of pathogenicity": "Conflicting",
    "Likely benign": "Likely benign",
    "Benign": "Benign",
    "Benign/Likely benign": "Benign/Likely ben.",
    "CF-causing": "CF-causing",
    "Non CF-causing": "Non CF-causing",
    "Varying clinical consequence": "Varying",
    "No interpretation available": "No interp.",
}


def coord_key(df: pd.DataFrame, chrom: str, pos: str, ref: str, alt: str) -> pd.DataFrame:
    """Normalise a source's coordinate columns onto `KEY`, as chrom/pos/ref/alt.

    Two source quirks are handled here rather than at each call site, because both
    produce a wrong answer silently rather than an error:

    1. **CFTR2's `grch38_chr` is float64.** A bare ``.astype(str)`` renders chromosome 7
       as ``"7.0"``, which matches nothing; ``pandas.merge`` does not object, it just
       returns zero rows and a coverage table full of honest-looking zeroes. Routing
       through a nullable integer first is what prevents that.
    2. **ClinVar writes a sentinel, not a coordinate, when a variant has no VCF form.**
       ``PositionVCF = -1`` with ``ReferenceAlleleVCF``/``AlternateAlleleVCF`` = ``"na"``
       marks large deletions and duplications whose endpoints are imprecise
       (``NC_000007.14:g.(?_117504233)_(117509162_?)del``) and interval-notation alleles.
       Those rows are not a coordinate and not duplicates of each other; they are
       *missing* a coordinate, and are set to NA so they count as such.
    """
    out = df.copy()
    num = pd.to_numeric(out[chrom], errors="coerce").astype("Int64").astype("string")
    out["chrom"] = num.fillna(out[chrom].astype("string").str.replace("chr", "", regex=False))
    out["pos"] = pd.to_numeric(out[pos], errors="coerce")
    out["ref"] = out[ref].astype("string").str.upper()
    out["alt"] = out[alt].astype("string").str.upper()

    sentinel = (out["pos"] < 0) | out["ref"].isin(["NA", ""]) | out["alt"].isin(["NA", ""])
    out.loc[sentinel, KEY] = pd.NA
    out["pos"] = pd.to_numeric(out["pos"], errors="coerce")
    return out


def join_coord(bench: pd.DataFrame, tool: pd.DataFrame, cols) -> pd.DataFrame:
    """Left-join `tool` onto `bench` on the GRCh38 coordinate. One row out per row in.

    `cols` are the tool columns to carry across (score, stored call, ...). A benchmark
    row with no coordinate stays in the result with no match, which is the honest
    outcome: the tool was never asked about it, and it still belongs in every
    denominator. Those rows are kept out of the merge itself because pandas matches a
    missing key to a missing key, and are appended afterwards.
    """
    has = bench["pos"].notna()
    t = tool[KEY + list(cols)].drop_duplicates(KEY)
    out = pd.concat([bench[has].merge(t, on=KEY, how="left"), bench[~has]],
                    ignore_index=True)
    if len(out) != len(bench):
        raise ValueError(f"join_coord changed the row count: {len(bench):,} in, {len(out):,} out")
    return out


PROTEIN_KEY = "protein_variant"


def join_protein(bench: pd.DataFrame, tool: pd.DataFrame, cols,
                 key: str = PROTEIN_KEY, keep_unkeyed: bool = False) -> pd.DataFrame:
    """Left-join a protein-keyed tool (AlphaMissense, EVE, ESM1b) onto a benchmark.

    The protein change — `G551D` — only exists for a variant that reduces to a single
    amino-acid substitution, so this key reaches missense and nothing else. That is not
    a shortcoming of the join: those tools model a substituted residue and have nothing
    to say about a frameshift or a deep-intronic change. The rows it cannot reach are
    counted honestly by `coverage` rather than quietly dropped.

    An empty key is a missing key, never a match: benchmark rows whose protein_variant
    is '' are excluded before the merge, so they cannot all collide on one blank value.

    `keep_unkeyed=True` appends those rows back afterwards, unmatched, so the result
    carries one row per benchmark variant — what the series' per-variant output schema
    requires, and what `join_coord` does by default. Leave it False for the analysis
    frame, where the domain restriction is the point; set it True for the frame handed
    to `rows_for`, so no denominator silently shrinks.
    """
    has = bench[key].astype("string").fillna("") != ""
    t = (tool[tool[key].astype("string").fillna("") != ""]
         [[key] + list(cols)].drop_duplicates(key))
    out = bench[has].merge(t, on=key, how="left")
    if keep_unkeyed:
        out = pd.concat([out, bench[~has]], ignore_index=True)
        if len(out) != len(bench):
            raise ValueError(
                f"join_protein changed the row count: {len(bench):,} in, {len(out):,} out")
    return out


def cdna_agreement(joined: pd.DataFrame, bench_col: str, tool: pd.DataFrame,
                   tool_col: str, score_col: str) -> tuple[int, int]:
    """(coordinate matches, of those the number whose two cDNA names are identical).

    The check a match count cannot make for itself. A population database is dense
    enough that a wrong coordinate still lands on *some* variant, so a broken key
    returns a plausible number of matches rather than none. The names say whether the
    matches are the right ones: at a correct address the two sources mostly spell the
    variant the same way, at a wrong one they almost never do.
    """
    t = tool[KEY + [tool_col]].drop_duplicates(KEY)
    m = joined[joined[score_col].notna()].merge(t, on=KEY, how="inner")
    same = m[bench_col].astype("string") == m[tool_col].astype("string")
    return len(m), int(same.fillna(False).sum())


def join_cdna(bench: pd.DataFrame, bench_col: str, tool: pd.DataFrame,
              tool_col: str, score_col: str) -> pd.DataFrame:
    """The second, independent join, on the cDNA name. Corroboration only.

    Never the authoritative key: HGVS is a description and admits several legal spellings
    of one event, so a mismatch here is usually two valid names rather than two variants.
    Used to check the coordinate join, not to replace it.
    """
    b = bench[bench[bench_col].astype("string").fillna("") != ""].copy()
    b["_cdna"] = b[bench_col].astype("string")
    t = (tool[[tool_col, score_col]].dropna(subset=[tool_col])
         .drop_duplicates(tool_col)
         .rename(columns={tool_col: "_cdna", score_col: score_col + "_cdna"}))
    return b.merge(t, on="_cdna", how="left")


def coverage(bench_k: pd.DataFrame, tool: pd.DataFrame, name: str,
             key: str = "coordinate") -> pd.Series:
    """Mutually exclusive coverage buckets, plus why each unmatched row is unmatched.

    The tool-only count means different things for different tools and must be read with
    that tool's universe in mind: a saturated predictor scores everything in its domain,
    a precomputed release covers the genome, and a model we ran ourselves covers only
    what we chose to feed it.

    `key` is "coordinate" or "protein". The unreachable bucket differs accordingly: a
    benchmark row with no VCF position, or one that is not a single-residue substitution
    and so has no protein key at all.
    """
    if key == "protein":
        has = bench_k[PROTEIN_KEY].astype("string").fillna("") != ""
        bset = set(bench_k.loc[has, PROTEIN_KEY].astype(str))
        tset = set(tool[PROTEIN_KEY].astype("string").fillna("").loc[
            lambda s: s != ""].astype(str))
        missing, missing_label = int((~has).sum()), "benchmark only — no protein key (not missense)"
    else:
        b = bench_k[bench_k["pos"].notna()]
        bset = set(map(tuple, b[KEY].dropna().to_numpy()))
        tset = set(map(tuple, tool[KEY].dropna().to_numpy()))
        missing = int(bench_k["pos"].isna().sum())
        missing_label = "benchmark only — no usable coordinate"
    # dtype=object so the counts print as counts; one float in the Series would
    # otherwise turn every row into 6174.0.
    return pd.Series({
        "benchmark variants": len(bench_k),
        "in both": len(bset & tset),
        "benchmark only — absent from the tool": len(bset - tset),
        missing_label: missing,
        "tool only": len(tset - bset),
        "% of benchmark reached": round(100 * len(bset & tset) / len(bench_k), 1),
    }, name=name, dtype=object)


def describe_by_category(joined: pd.DataFrame, cat_col: str, score_col: str,
                         call_col: str, call_value: str) -> pd.DataFrame:
    """Descriptive statistics of the tool's score within each benchmark category.

    Categories stay raw and uncollapsed — the binary reduction belongs to `evaluate`,
    which reports what it drops. `n_called` counts rows where the tool's *stored* call
    equals `call_value`, so the table shows the threshold's reach next to the
    distribution it was applied to.

    **Every category present in `joined` gets a row, including one the tool scores not
    at all.** Grouping the scored rows alone would drop those silently, and they are
    frequently the result: ClinVar's `Benign` tier is 74 CFTR variants of which a
    missense predictor scores zero, so a table that omits it reads as though the tier
    did not exist rather than as though the tool cannot see it. Such a row comes back
    with `n_scored` 0 and NaN statistics.
    """
    cats = joined[cat_col].dropna().unique()
    d = joined[joined[score_col].notna()]
    g = d.groupby(cat_col)[score_col]
    out = pd.DataFrame({
        "n_scored": g.size(),
        "median": g.median(),
        "IQR_low": g.quantile(0.25),
        "IQR_high": g.quantile(0.75),
        "max": g.max(),
        f"n_called_{call_value}": d[d[call_col] == call_value].groupby(cat_col).size(),
    })
    out = out.reindex(cats)                      # categories the tool scores not at all
    out["n_scored"] = out["n_scored"].fillna(0).astype(int)
    out[f"n_called_{call_value}"] = out[f"n_called_{call_value}"].fillna(0).astype(int)
    out["n_unscored"] = joined[joined[score_col].isna()].groupby(cat_col).size()
    out["n_unscored"] = out["n_unscored"].fillna(0).astype(int)
    out.index.name = cat_col
    return out.sort_values("n_scored", ascending=False)


def violin(ax, joined: pd.DataFrame, cat_col: str, order, score_col: str,
           threshold: float, title: str, log: bool = True,
           threshold_label: str = "threshold") -> int:
    """Draw the score distribution per category and return the rows the axis dropped.

    Violins rather than boxes because the shape is the point: whether the mass is
    bimodal, and where it sits relative to the cut-point. `log=True` suits a score
    spanning orders of magnitude (allele frequency); it cannot show zeroes, so the count
    of dropped rows comes back for the caller to report rather than leaving the plotted
    n silently below the table's.
    """
    scored = joined[joined[score_col].notna()]
    d = scored[scored[score_col] > 0] if log else scored
    groups = [g for g in order if (d[cat_col] == g).sum() >= 3]
    values = [d.loc[d[cat_col] == g, score_col].astype(float) for g in groups]
    data = [np.log10(v) for v in values] if log else values

    parts = ax.violinplot(data, showmedians=True, widths=0.85)
    for body in parts["bodies"]:
        body.set_alpha(0.55)
    ax.set_xticks(range(1, len(groups) + 1))
    ax.set_xticklabels([SHORT_LABELS.get(g, g) + chr(10) + f"(n={int((d[cat_col] == g).sum())})"
                        for g in groups], fontsize=8)
    line = np.log10(threshold) if log else threshold
    ax.axhline(line, ls="--", lw=1.2, color="crimson")
    ax.text(0.02, line + 0.15, threshold_label, color="crimson",
            transform=ax.get_yaxis_transform(), fontsize=9)
    ax.set_ylabel(f"log10({score_col})" if log else score_col)
    ax.set_title(title)
    return len(scored) - len(d)


def evaluate(joined: pd.DataFrame, cat_col: str, positive_labels, negative_labels,
             score_col: str, call_col: str, positive_call: str,
             subset: str, benchmark: str, positive_class: str,
             higher_is_positive: bool = True, min_n: int = 20) -> dict:
    """Metrics for one (benchmark x subset), at the cut-point and threshold-free.

    `positive_labels` is whichever class the tool actually claims to detect — benign for
    a frequency baseline, pathogenic for a missense predictor — so `positive_class`
    records which, and the row stays comparable across the series.

    AUROC and AUPRC accompany sensitivity/specificity because a cut-point metric conflates
    the score with the threshold: a tool can rank well and still fire on almost nothing.
    AUPRC is returned next to `base_rate`, which is what it must be judged against — a
    random ranker scores the base rate, not 0.5.

    `higher_is_positive=False` flips the score before ranking, for tools where a lower
    score means more of the positive class (ESM1b's log-likelihood ratio, for instance).
    """
    import toolkit as tk

    d = joined[joined[score_col].notna()]
    d = d[d[cat_col].isin(list(positive_labels) + list(negative_labels))]
    is_pos = d[cat_col].isin(positive_labels)
    base = {"benchmark": benchmark, "subset": subset, "positive_class": positive_class,
            "n": len(d), "n_pos": int(is_pos.sum()), "n_neg": int((~is_pos).sum())}
    if len(d) == 0 or is_pos.nunique() < 2:
        return {**base, "TP": 0, "FP": 0, "FN": 0, "TN": 0,
                "sensitivity": np.nan, "specificity": np.nan,
                "AUROC": np.nan, "AUPRC": np.nan, "base_rate": np.nan,
                "note": "one class empty — nothing to score"}

    score = d[score_col] if higher_is_positive else -d[score_col]
    m = tk.binary_metrics(is_pos, d[call_col] == positive_call)
    small = min(m["n_pos"], m["n_neg"]) < min_n
    return {**base,
            "TP": m["TP"], "FP": m["FP"], "FN": m["FN"], "TN": m["TN"],
            "sensitivity": m["sensitivity"], "specificity": m["specificity"],
            "AUROC": tk.auroc(score, is_pos), "AUPRC": tk.auprc(score, is_pos),
            "base_rate": is_pos.mean(),
            "note": "" if not small else f"n < {min_n} in one class — do not rank on this"}


def not_applicable(benchmark: str, subset: str, positive_class: str, reason: str) -> dict:
    """The metrics row for a subset that does not exist for this tool.

    Every notebook in the series writes the same (benchmark x subset) rows so the
    metrics files concatenate. Where a subset is undefined rather than empty — a
    training-cutoff hold-out for a tool with no training cut-off — the row is still
    written, with every number missing and the reason in `note`. Missing, not zero: a
    hold-out of zero variants and a hold-out that cannot be constructed are different
    claims.
    """
    return {"benchmark": benchmark, "subset": subset, "positive_class": positive_class,
            "n": pd.NA, "n_pos": pd.NA, "n_neg": pd.NA,
            "TP": pd.NA, "FP": pd.NA, "FN": pd.NA, "TN": pd.NA,
            "sensitivity": np.nan, "specificity": np.nan,
            "AUROC": np.nan, "AUPRC": np.nan, "base_rate": np.nan,
            "note": f"not applicable — {reason}"}


def rows_for(joined: pd.DataFrame, benchmark: str, key_col: str, cat_col: str,
             hist: pd.DataFrame, hist_key: str, bench_key_col: str,
             date_cols: dict, positive_labels, negative_labels,
             tool_name: str, score_col: str, call_col: str, tool_release: str,
             label_release: str, positive_call: str, key: str = "coordinate",
             in_domain=True, in_holdout=False, label_predates_tool=True) -> pd.DataFrame:
    """The per-variant output table, in the schema every notebook in the series shares.

    `date_cols` maps the four history columns that carry each label's first-seen date and
    how to read it: ``{"pos_first", "pos_basis", "neg_first", "neg_basis"}``. Which pair
    applies depends on the row's current label, because a history table dates the
    transition into a class, not the row.
    """
    if hist[hist_key].duplicated().any():
        raise ValueError(f"history key {hist_key!r} is not unique — the merge would duplicate rows")
    d = joined.merge(hist, left_on=bench_key_col, right_on=hist_key, how="left")
    is_neg = d[cat_col].isin(negative_labels)
    out = pd.DataFrame({
        "benchmark": benchmark,
        "benchmark_key": d[key_col].astype("string"),
        "cdna_name": d.get("cdna_name", pd.Series(index=d.index, dtype="string")),
        "join_key_used": key,
        "join_key_value": (d[PROTEIN_KEY].astype("string") if key == "protein" else
                           (d["chrom"].astype("string") + "-"
                            + d["pos"].astype("Int64").astype("string") + "-"
                            + d["ref"].astype("string") + "-" + d["alt"].astype("string"))),
        "benchmark_label_current": d[cat_col],
        "benchmark_label_release": label_release,
        "label_first_date": np.where(is_neg, d[date_cols["neg_first"]], d[date_cols["pos_first"]]),
        "label_date_basis": np.where(is_neg, d[date_cols["neg_basis"]], d[date_cols["pos_basis"]]),
        "tool": tool_name,
        "tool_score": d[score_col],
        "tool_call": d[call_col],
        "tool_release": tool_release,
        "in_domain": in_domain,
        "label_predates_tool": label_predates_tool,
        "in_holdout": in_holdout,
    })
    known = d[cat_col].isin(list(positive_labels) + list(negative_labels))
    agree = (d[call_col] == positive_call) == d[cat_col].isin(positive_labels)
    out["concordant"] = np.where(out["tool_score"].isna() | ~known, "na",
                                 agree.map({True: "yes", False: "no"}))
    return out

# ─────────────────────────────────────────────────────────────────────────────
# The leakage hold-out
# ─────────────────────────────────────────────────────────────────────────────
def label_dates(joined: pd.DataFrame, cat_col: str, negative_labels,
                hist: pd.DataFrame, hist_key: str, bench_key_col: str,
                date_cols: dict) -> pd.DataFrame:
    """Attach `label_first_date` and `label_date_basis` to a joined benchmark frame.

    A history table dates the *transition into a class*, not the row, so which pair of
    history columns applies depends on the row's current label: a variant ClinVar now
    calls benign is dated by `clinvar_first_benign`, one it calls pathogenic by
    `clinvar_first_pathogenic`. `date_cols` supplies both pairs, as in `rows_for`.

    The merge is left-on-a-unique-key, so row count and order are preserved: a mask
    computed on the result stays aligned to `joined`, which is what lets `rows_for`
    accept it as `in_holdout`.
    """
    if hist[hist_key].duplicated().any():
        raise ValueError(f"history key {hist_key!r} is not unique — the merge would duplicate rows")
    d = joined.merge(hist, left_on=bench_key_col, right_on=hist_key, how="left")
    if len(d) != len(joined):
        raise ValueError("history merge changed the row count — the key is not 1:1")
    is_neg = d[cat_col].isin(negative_labels)
    out = joined.copy()
    out["label_first_date"] = np.where(is_neg, d[date_cols["neg_first"]], d[date_cols["pos_first"]])
    out["label_date_basis"] = np.where(is_neg, d[date_cols["neg_basis"]], d[date_cols["pos_basis"]])
    return out


def holdout_mask(dated: pd.DataFrame, tool_year: int,
                 date_col: str = "label_first_date",
                 basis_col: str = "label_date_basis") -> pd.Series:
    """Rows whose benchmark label was first made in a year STRICTLY after `tool_year`.

    Those are the variants a tool could not have been trained on with their current
    label, so a correct score there is evidence of skill rather than recall.

    Two deliberate exclusions, both erring the same way — toward dropping a variant that
    might have been usable rather than admitting one that was not:

    * **`basis` must be `observed`.** A `left_censored` row was already carrying the
      label at the earliest archived release, which is a bound rather than a date, and a
      `never_*` row never carried it at all.
    * **Strictly after, by year.** `TOOL_YEAR` is year-granular and both archives are
      sampled annually or coarser, so a same-year label is excluded rather than guessed
      at. This matches `benchmark/00` §5 and `benchmark/01` §2 exactly; changing it here
      would make the series disagree with the notebooks that built the dates.

    Both benchmarks are followers — a variant is reported in the literature before either
    adopts the call — so the date is an upper bound on when the label became learnable.
    That is the safe direction: it can wrongly exclude, it will not wrongly admit.
    """
    basis = dated[basis_col].astype("string")
    year = pd.to_datetime(dated[date_col], errors="coerce").dt.year
    return (basis == "observed") & (year > tool_year)


def predates_tool(dated: pd.DataFrame, tool_year: int,
                  date_col: str = "label_first_date",
                  basis_col: str = "label_date_basis") -> pd.Series:
    """Did the benchmark's label exist before the tool shipped? Nullable boolean.

    The complement of `holdout_mask` only for rows that carry a date. The three states
    are distinct and collapsing them loses the distinction the hold-out depends on:

    * `observed` — compare the year to `tool_year`; True if the label is no later.
    * `left_censored` — the label was already there at the archive floor, and every
      floor precedes every tool in the series, so True.
    * anything else (`never_*`, or no history row at all) — there is no date, so the
      question has no answer. NA, never False: "the label did not predate the tool" and
      "there is no label to date" are different claims, and False would assert the first
      while meaning the second.
    """
    basis = dated[basis_col].astype("string")
    year = pd.to_datetime(dated[date_col], errors="coerce").dt.year
    out = pd.Series(pd.NA, index=dated.index, dtype="boolean")
    out[basis == "left_censored"] = True
    out[basis == "observed"] = (year[basis == "observed"] <= tool_year)
    return out


def degradation(full: dict, held: dict, metrics=("sensitivity", "specificity",
                                                 "AUROC", "AUPRC")) -> pd.DataFrame:
    """Full-set vs hold-out, one row per metric, with the drop.

    `delta` is hold-out minus full, so a negative number means the tool did worse on
    variants it cannot have memorised. Read it with the caveat that belongs beside every
    such table: **the hold-out is not a random subsample.** Later labels skew rarer, more
    indel and non-coding, and more often expert-panel reviewed, so a drop is confounded
    by composition as well as by leakage. A per-variant-class breakdown is what separates
    the two; this table alone cannot.
    """
    rows = []
    for m in metrics:
        a, b = full.get(m, np.nan), held.get(m, np.nan)
        rows.append({"metric": m, "full": a, "holdout": b,
                     "delta": (b - a) if pd.notna(a) and pd.notna(b) else np.nan})
    out = pd.DataFrame(rows)
    out.attrs["n_full"] = full.get("n")
    out.attrs["n_holdout"] = held.get("n")
    return out
