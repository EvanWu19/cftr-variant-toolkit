"""
benchmark/alignment.py — lining ClinVar's rows up with CFTR2's variants
======================================================================

Plumbing for ``benchmark/02_clinvar_cftr2.ipynb`` and for the "who called it first"
sections of ``benchmark/00`` and ``benchmark/01``. The notebooks keep the argument; this
module holds the join, the checks that the join is the right one, and the comparison of
the two histories.

The unit is the allele
----------------------
ClinVar has one row per allele. CFTR2 has one row per *variant*, and 70 of its variants
are listed under a pipe-combined cDNA name that stands for two or three alleles
(``c.3845G>A|c.3846G>A``). So the CFTR2 side is ``toolkit.load_cftr2_alleles()``, one row
per allele, and a CFTR2 variant can match more than one ClinVar row. The reverse must
never happen — one ClinVar allele belonging to two CFTR2 variants — and
:func:`align` raises if it does.

Two keys, used differently
--------------------------
The GRCh38 coordinate (chrom, pos, ref, alt) is the join key. The cDNA name is not a
second key of equal standing: it is a string, the two sources may spell the same change
differently, and it is used for two narrower jobs — corroborating a coordinate match
(:func:`align` records whether the names agree) and reaching the CFTR2 alleles that have
no coordinate at all.

What would return a plausible wrong answer
------------------------------------------
1. **An indel written at a different position.** The same deletion in a repeat can be
   anchored at more than one base, and two sources that chose differently share no key.
   A VCF record has exactly one normalised form (Tan, Abecasis & Kang 2015, PMID
   25701572): its alleles end in different nucleotides, and start with different
   nucleotides unless the shorter one has length 1. That test needs no reference
   sequence, so :func:`check_normalised` runs it on both sides before any join and raises
   on a record that fails.
2. **A key that matches the wrong thing.** A shifted or mistyped coordinate still lands on
   *some* allele in a gene this densely catalogued. The match count cannot show that; the
   share of matches whose cDNA names agree can, and :func:`name_agreement` returns it.
3. **A variant silently lost.** Every CFTR2 variant and every ClinVar row comes back from
   :func:`align` exactly once on its own side, matched or not, and an unmatched one
   carries a reason.
"""
from __future__ import annotations

import pandas as pd

KEY = ["chrom", "pos", "ref", "alt"]

# How a CFTR2 variant / a ClinVar row was found on the other side.
COORD_NAME = "coordinate, names agree"
COORD_ONLY = "coordinate, names differ"
NAME_ONLY = "cDNA name only"
NOT_FOUND = "not found"
BASES = [COORD_NAME, COORD_ONLY, NAME_ONLY, NOT_FOUND]


class AlignmentError(RuntimeError):
    """The two tables cannot be aligned as assumed. Never caught inside this module."""


# --------------------------------------------------------------------------- normalisation
def is_normalised(ref: str, alt: str) -> bool:
    """True if a biallelic VCF record is left-aligned and parsimonious.

    The reference-free condition of Tan et al. 2015: the alleles end with different
    nucleotides, and they start with different nucleotides unless the shorter has
    length 1.
    """
    if not ref or not alt:
        return False
    if ref[-1] == alt[-1]:
        return False
    return ref[0] != alt[0] or min(len(ref), len(alt)) == 1


def is_reference_record(df: pd.DataFrame) -> pd.Series:
    """Rows whose ref and alt alleles are identical: a statement about the reference
    allele (HGVS ``=``, as in ``c.1408=``), not a change. They have a coordinate and can
    match nothing that is a variant."""
    return (df["pos"].notna() & (df["ref"] == df["alt"])).fillna(False)


def check_normalised(df: pd.DataFrame, source: str) -> dict:
    """Raise if any variant record with a coordinate is not in normalised VCF form.

    Returns how many records were checked and how many reference-allele records were set
    aside, so the caller can report that the check ran rather than leaving it implied.
    """
    reference = is_reference_record(df)
    placed = df[df["pos"].notna() & ~reference]
    bad = placed[[not is_normalised(r, a) for r, a in zip(placed["ref"], placed["alt"])]]
    if len(bad):
        raise AlignmentError(
            f"{len(bad)} of {len(placed):,} {source} records are not in normalised VCF form "
            "(alleles share a trailing base, or a leading base with both alleles longer than "
            "one). They can be written at another position and would miss a join on "
            "coordinates; left-align them against the reference before aligning.")
    return {"checked": len(placed), "reference_records": int(reference.sum())}


# --------------------------------------------------------------------------------- the join
def _keyed(df: pd.DataFrame) -> pd.DataFrame:
    out = df.dropna(subset=["pos"]).copy()
    out["chrom"] = out["chrom"].astype("string").str.replace("chr", "", regex=False)
    out["pos"] = out["pos"].astype("int64")
    out["ref"] = out["ref"].astype("string").str.upper()
    out["alt"] = out["alt"].astype("string").str.upper()
    return out


def coordinate_pairs(clinvar: pd.DataFrame, alleles: pd.DataFrame) -> pd.DataFrame:
    """Allele-level matches on the GRCh38 coordinate. One row per (CFTR2 allele, ClinVar row)."""
    cv = _keyed(clinvar[~is_reference_record(clinvar)])[KEY + ["allele_id", "cdna_name"]].rename(columns={"cdna_name": "clinvar_cdna"})
    c2 = _keyed(alleles)[KEY + ["legacy_name", "allele_cdna", "allele_n"]]
    for name, side in (("ClinVar", cv), ("CFTR2", c2)):
        if side.duplicated(KEY).any():
            raise AlignmentError(f"{name} has two rows at one coordinate; the key is not unique.")
    pairs = c2.merge(cv, on=KEY, how="inner")
    pairs["names_agree"] = pairs["allele_cdna"].str.strip() == pairs["clinvar_cdna"].str.strip()
    pairs["basis"] = pairs["names_agree"].map({True: COORD_NAME, False: COORD_ONLY})
    return pairs


def name_agreement(pairs: pd.DataFrame) -> tuple[int, float]:
    """(number of coordinate matches, share of them whose cDNA names are identical)."""
    n = len(pairs)
    return n, (float(pairs["names_agree"].mean()) if n else float("nan"))


def align(clinvar: pd.DataFrame, cftr2: pd.DataFrame, alleles: pd.DataFrame) -> dict:
    """Align the two truth sets. Returns ``pairs``, ``cftr2_side`` and ``clinvar_side``.

    ``cftr2`` is ``load_cftr2()`` restricted to the rows with a determination; ``alleles``
    is ``load_cftr2_alleles()``; ``clinvar`` is ``load_clinvar()``.

    pairs         one row per matched (CFTR2 allele, ClinVar row), with its ``basis``
    cftr2_side    one row per CFTR2 variant: ``basis`` (the best its alleles achieved),
                  ``n_clinvar_rows``, and ``why_not`` for the unmatched
    clinvar_side  one row per ClinVar row: ``basis`` and the CFTR2 ``legacy_name``
    """
    if cftr2["cftr2_class"].isna().any():
        raise AlignmentError("pass CFTR2 variants only: drop the rows with no determination.")
    if set(alleles["legacy_name"]) != set(cftr2["legacy_name"]):
        raise AlignmentError("the allele table and the variant table list different variants.")

    by_coord = coordinate_pairs(clinvar, alleles)

    # cDNA name, for the CFTR2 alleles that have no coordinate to join on. An allele that
    # HAS a coordinate and found nothing there is not retried by name: if a name then
    # matched, the two sources would be placing one name at two addresses, and that is
    # reported below rather than counted as a match.
    cv_named = clinvar[clinvar["cdna_name"].fillna("") != ""]
    if cv_named["cdna_name"].duplicated().any():
        raise AlignmentError("a ClinVar cDNA name is not unique; it cannot serve as a fallback key.")
    unplaced = alleles[alleles["pos"].isna()]
    by_name = unplaced.merge(
        cv_named[["allele_id", "cdna_name"]].rename(columns={"cdna_name": "clinvar_cdna"}),
        left_on="allele_cdna", right_on="clinvar_cdna", how="inner")
    by_name = by_name[["legacy_name", "allele_cdna", "allele_n", "allele_id", "clinvar_cdna"]].copy()
    by_name["names_agree"], by_name["basis"] = True, NAME_ONLY

    placed_unmatched = alleles.dropna(subset=["pos"]).merge(
        by_coord[["legacy_name", "allele_n"]], on=["legacy_name", "allele_n"], how="left", indicator=True)
    placed_unmatched = placed_unmatched[placed_unmatched["_merge"] == "left_only"]
    conflicting = placed_unmatched[placed_unmatched["allele_cdna"].isin(set(cv_named["cdna_name"]))]

    # One ClinVar row belongs to at most one CFTR2 variant. A coordinate match is that
    # ownership. A name match may land on a row another variant already owns by coordinate
    # (CFTR2 lists a tract allele both on its own and in combination); that pair is kept,
    # flagged as shared, and the ClinVar side stays with the coordinate owner.
    by_coord["shared_clinvar_row"] = False
    by_name["shared_clinvar_row"] = by_name["allele_id"].isin(set(by_coord["allele_id"]))
    pairs = pd.concat([by_coord, by_name], ignore_index=True)
    owners = pairs[~pairs["shared_clinvar_row"]].groupby("allele_id")["legacy_name"].nunique()
    if (owners > 1).any():
        raise AlignmentError(
            f"{int((owners > 1).sum())} ClinVar alleles are owned by more than one CFTR2 "
            "variant; the alignment is not many-to-one and its counts would double up.")

    rank = {b: i for i, b in enumerate(BASES)}
    best = (pairs.assign(_r=pairs["basis"].map(rank)).sort_values("_r")
            .groupby("legacy_name").agg(basis=("basis", "first"), n_clinvar_rows=("allele_id", "nunique")))
    c2_side = cftr2[["legacy_name", "cftr2_class", "cftr2_alleles", "cftr2_n_coords",
                     "cftr2_coord_note"]].merge(best, on="legacy_name", how="left")
    c2_side["basis"] = c2_side["basis"].fillna(NOT_FOUND)
    c2_side["n_clinvar_rows"] = c2_side["n_clinvar_rows"].fillna(0).astype(int)
    c2_side["why_not"] = pd.NA
    missing = c2_side["basis"] == NOT_FOUND
    c2_side.loc[missing & (c2_side["cftr2_n_coords"] > 0), "why_not"] = "has a coordinate; ClinVar has no row there"
    c2_side.loc[missing & (c2_side["cftr2_n_coords"] == 0), "why_not"] = "CFTR2 gives no coordinate, and ClinVar has no such name"

    owned = pairs[~pairs["shared_clinvar_row"]]
    cv_side = clinvar.merge(owned[["allele_id", "legacy_name", "basis"]], on="allele_id", how="left")
    cv_side["basis"] = cv_side["basis"].fillna(NOT_FOUND)
    cv_side["reference_record"] = is_reference_record(cv_side)

    # Nothing lost, nothing doubled, nothing unexplained.
    if len(c2_side) != len(cftr2) or c2_side["legacy_name"].duplicated().any():
        raise AlignmentError("the CFTR2 side does not have exactly one row per variant.")
    if len(cv_side) != len(clinvar):
        raise AlignmentError("the ClinVar side does not have exactly one row per ClinVar row.")
    if c2_side.loc[missing, "why_not"].isna().any():
        raise AlignmentError("an unmatched CFTR2 variant has no reason recorded.")
    return {"pairs": pairs, "cftr2_side": c2_side, "clinvar_side": cv_side,
            "conflicting_names": len(conflicting),
            "shared_clinvar_rows": int(pairs["shared_clinvar_row"].sum())}


# ------------------------------------------------------------------- who called it first
FLOOR = "both already called at the floor — order unknown"
CLINVAR_FIRST = "ClinVar first"
CFTR2_FIRST = "CFTR2 first"
SAME_WINDOW = "same window — order unknown"
ONLY_CLINVAR = "pathogenic in ClinVar, never CF-causing in CFTR2"
ONLY_CFTR2 = "CF-causing in CFTR2, never pathogenic in ClinVar"
NEITHER = "neither"
ORDER = [CLINVAR_FIRST, CFTR2_FIRST, SAME_WINDOW, FLOOR, ONLY_CLINVAR, ONLY_CFTR2, NEITHER]


def _windows(dates: list[pd.Timestamp]) -> dict:
    """Map each release date to the (earliest, latest) moment a call first seen there was made.

    A call first seen at a release was made after the previous release and no later than
    this one. A call already present at the first release has no lower bound.
    """
    dates = sorted(dates)
    return {d: (dates[i - 1] if i else pd.Timestamp.min, d) for i, d in enumerate(dates)}


def first_call_order(pairs: pd.DataFrame, cv_hist: pd.DataFrame, c2_hist: pd.DataFrame,
                     cv_releases, c2_release_dates) -> pd.DataFrame:
    """For each CFTR2 variant found in ClinVar: which source made the disease call first?

    ClinVar's call is its first clean Pathogenic / Likely pathogenic aggregate; CFTR2's is
    its first CF-causing determination. Neither history gives a date, only the first
    release a call appears in, so each call is a *window* — after the previous release, up
    to this one — and an order is declared only when the two windows do not overlap.
    A ClinVar release label ``YYYY-MM`` is taken as the last day of that month, the latest
    the file can have been cut, which widens ClinVar's windows and so errs toward
    "order unknown". A variant with several ClinVar alleles takes the earliest of them.
    """
    month_end = lambda label: pd.Timestamp(label + "-01") + pd.offsets.MonthEnd(0)
    cv_win = _windows([month_end(r) for r in cv_releases])
    c2_win = _windows([pd.Timestamp(d) for d in c2_release_dates])

    cv = cv_hist.set_index("allele_id")[["clinvar_first_pathogenic", "clinvar_pathogenic_date_basis"]]
    c2 = c2_hist.set_index("variant_key")[["cftr2_first_cf_causing", "cftr2_date_basis"]]

    rows = []
    for legacy, grp in pairs.groupby("legacy_name"):
        firsts = [month_end(cv.at[a, "clinvar_first_pathogenic"])
                  for a in grp["allele_id"].unique()
                  if a in cv.index and pd.notna(cv.at[a, "clinvar_first_pathogenic"])]
        cv_date = min(firsts) if firsts else None
        key = str(legacy).strip()
        c2_raw = c2.at[key, "cftr2_first_cf_causing"] if key in c2.index else None
        c2_date = pd.Timestamp(c2_raw) if pd.notna(c2_raw) else None

        if cv_date is None and c2_date is None:
            verdict = NEITHER
        elif c2_date is None:
            verdict = ONLY_CLINVAR
        elif cv_date is None:
            verdict = ONLY_CFTR2
        else:
            (cv_lo, cv_hi), (c2_lo, c2_hi) = cv_win[cv_date], c2_win[c2_date]
            if cv_lo == pd.Timestamp.min and c2_lo == pd.Timestamp.min:
                verdict = FLOOR
            elif cv_hi <= c2_lo:
                verdict = CLINVAR_FIRST
            elif c2_hi <= cv_lo:
                verdict = CFTR2_FIRST
            else:
                verdict = SAME_WINDOW
        rows.append({"legacy_name": legacy, "order": verdict,
                     "clinvar_first_pathogenic": cv_date, "cftr2_first_cf_causing": c2_date})
    out = pd.DataFrame(rows)
    out["order"] = pd.Categorical(out["order"], categories=ORDER, ordered=True)
    return out
