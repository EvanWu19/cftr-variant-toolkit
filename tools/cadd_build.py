"""
tools/cadd_build.py — caching CADD v1.7 scores for one gene
===========================================================

Plumbing for ``tools/09_cadd.ipynb`` and ``predict/09_cadd.ipynb``. CADD ships no
per-gene file, so a score either comes from a live endpoint or from CADD's own scoring
run. This module turns both into one local extract, ``data/cadd_cftr.csv``, so a
benchmark is computed against a fixed table instead of a moving API.

Two routes, because CADD serves the two variant classes differently
-------------------------------------------------------------------
``api_snv``         Every possible SNV is pre-scored, and the range endpoint returns them.
                    The endpoint is capped at 100 bases per request and **truncates
                    silently**: a 10 kb request answers HTTP 200 with the first ~100
                    positions and no marker. ``fetch_window`` therefore never asks for
                    more than ``WINDOW`` bases and ``build_snvs`` asserts that every
                    requested position came back with all three alternate alleles.
``online_scoring``  Indels and multi-nucleotide substitutions are not pre-scored (beyond
                    those seen in gnomAD) and the API does not serve them at all. CADD
                    scores them from scratch when a VCF is uploaded at
                    https://cadd.gs.washington.edu/score . ``write_vcf`` writes that file
                    and ``ingest_scored`` merges what comes back. CADD declines events
                    longer than 50 bp (it returns an empty result for them), and it does
                    **not** check that a deleted sequence matches the reference, so the
                    reference alleles are verified against GRCh38 separately
                    (predict/09 §3). The upload is a manual
                    step on purpose: the form carries terms the person submitting has to
                    accept, and the job sits in a queue.

The extract keeps one row per requested variant whether or not it was scored, with
``cadd_route`` and ``skip_reason``, so coverage stays auditable rather than silently short.

Why the ``_build`` suffix
-------------------------
Same rule as ``pangolin_build.py`` / ``spliceai_build.py``: a helper module is never
named after the package or tool it wraps.

Licence
-------
CADD scores are free for non-commercial use (Schubach et al. 2024, PMID 38183205); the
extract stays in the gitignored ``data/`` directory and is not republished.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

TOOLS_DIR = Path(__file__).resolve().parent
DATA_DIR = TOOLS_DIR.parent / "data"

CADD_CSV = DATA_DIR / "cadd_cftr.csv"
CADD_RELEASE_JSON = DATA_DIR / "cadd_cftr.release.json"
CADD_VCF = DATA_DIR / "cadd_cftr_nonsnv.vcf"

CADD_VERSION = "GRCh38-v1.7"            # pinned in the URL
CADD_API = "https://cadd.gs.washington.edu/api/v1.0/{ver}/{chrom}:{start}-{end}"
WINDOW = 100                             # the documented range limit, in bases
DELAY_SEC = 0.5                          # the API is "experimental"; stay polite

# The model's own release — the temporal anchor (toolkit.TOOL_YEAR["CADD"]).
MODEL_RELEASE = "CADD v1.7 (GRCh38), Schubach et al. 2024 (NAR 52:D1143, PMID 38183205)"
MODEL_RELEASE_DATE = "2024-01-05"
MODEL_YEAR = 2024

KEY = ["chrom", "pos", "ref", "alt"]
COLUMNS = KEY + ["variant_class", "cadd_raw", "cadd_phred", "cadd_route", "skip_reason", "source"]
_ACGT = re.compile(r"^[ACGT]+$")


# ──────────────────────────────────────────────────────────────────
# Targets: the union of both benchmarks, one row per distinct variant
# ──────────────────────────────────────────────────────────────────
def variant_class(ref: str, alt: str) -> str:
    if not (_ACGT.match(str(ref)) and _ACGT.match(str(alt))):
        return "unscorable"              # symbolic or ambiguous alleles
    if ref == alt:
        return "no_change"               # a record of the reference allele itself
    return "snv" if len(ref) == 1 and len(alt) == 1 else "indel_mnv"


def targets() -> pd.DataFrame:
    """Every distinct GRCh38 variant in ClinVar or CFTR2 that carries a coordinate."""
    sys.path.insert(0, str(TOOLS_DIR.parent))
    import toolkit as tk
    cv = tk.load_clinvar()[["pos", "ref", "alt"]]
    c2 = tk.load_cftr2()[["grch38_pos", "grch38_ref", "grch38_alt"]]
    c2.columns = ["pos", "ref", "alt"]
    t = pd.concat([cv, c2]).dropna(subset=["pos", "ref", "alt"])
    t = t.assign(chrom="7", pos=t["pos"].astype(int),
                 ref=t["ref"].astype(str), alt=t["alt"].astype(str))
    t = t.drop_duplicates(KEY).sort_values(["pos", "ref", "alt"]).reset_index(drop=True)
    t["variant_class"] = [variant_class(r, a) for r, a in zip(t["ref"], t["alt"])]
    return t[KEY + ["variant_class"]]


# ──────────────────────────────────────────────────────────────────
# Route 1 — pre-scored SNVs from the range endpoint
# ──────────────────────────────────────────────────────────────────
def windows(positions, width: int = WINDOW):
    """Greedy cover of sorted positions by [start, start + width - 1] windows."""
    out, pos = [], sorted(set(int(p) for p in positions))
    i = 0
    while i < len(pos):
        start = pos[i]
        end = start + width - 1
        while i < len(pos) and pos[i] <= end:
            i += 1
        out.append((start, end))
    return out


def fetch_window(chrom: str, start: int, end: int, session=None, retries: int = 4) -> list:
    """All pre-scored SNVs in [start, end]. Raises rather than returning a short answer."""
    import requests
    if end - start + 1 > WINDOW:
        raise ValueError(f"window {start}-{end} exceeds {WINDOW} bases; the API would "
                         "truncate it silently")
    url = CADD_API.format(ver=CADD_VERSION, chrom=chrom, start=start, end=end)
    get = (session or requests).get
    last = None
    for attempt in range(retries):
        try:
            resp = get(url, timeout=30)
            resp.raise_for_status()
            data = resp.json()
            if not data or data[0][:6] != ["Chrom", "Pos", "Ref", "Alt", "RawScore", "PHRED"]:
                raise ValueError(f"unexpected payload header: {data[:1]}")
            return data[1:]
        except Exception as exc:           # network, 5xx, malformed body
            last = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"CADD API failed for {chrom}:{start}-{end}: {last}")


def build_snvs(t: pd.DataFrame, progress: bool = True) -> tuple[pd.DataFrame, dict]:
    """Score the SNV targets. Returns (rows, stats); rows carry a skip_reason on a miss."""
    import requests
    snv = t[t["variant_class"] == "snv"]
    wins = windows(snv["pos"])
    need_by_win = {w: set() for w in wins}
    for p in snv["pos"].unique():
        for w in wins:                     # windows are disjoint and sorted
            if w[0] <= p <= w[1]:
                need_by_win[w].add(int(p)); break
    scores, refs = {}, {}
    with requests.Session() as s:
        for n, (start, end) in enumerate(wins, 1):
            recs = fetch_window("7", start, end, session=s)
            seen = {}
            for chrom, pos, ref, alt, raw, phred in (r[:6] for r in recs):
                pos = int(pos)
                scores[(pos, ref, alt)] = (float(raw), float(phred))
                refs[pos] = ref
                seen[pos] = seen.get(pos, 0) + 1
            # The guard against silent truncation: every position this window was asked
            # for must have come back, with all three alternate alleles.
            short = [p for p in need_by_win[(start, end)] if seen.get(p, 0) != 3]
            if short:
                raise RuntimeError(f"window {start}-{end}: {len(short)} requested positions "
                                   f"did not return 3 SNVs (e.g. {short[:3]}) — truncated?")
            if progress and (n % 25 == 0 or n == len(wins)):
                print(f"  {n}/{len(wins)} windows", flush=True)
            time.sleep(DELAY_SEC)
    rows = []
    for pos, ref, alt in zip(snv["pos"], snv["ref"], snv["alt"]):
        hit = scores.get((pos, ref, alt))
        if hit:
            rows.append(("7", pos, ref, alt, "snv", hit[0], hit[1], "api_snv", ""))
        elif refs.get(pos) != ref:         # the benchmark's ref is not the genome's
            rows.append(("7", pos, ref, alt, "snv", None, None, "", f"ref_mismatch(genome={refs.get(pos)})"))
        else:
            rows.append(("7", pos, ref, alt, "snv", None, None, "", "not_returned"))
    df = pd.DataFrame(rows, columns=COLUMNS[:-1])
    return df, {"api_windows": len(wins), "api_window_bases": WINDOW}


# ──────────────────────────────────────────────────────────────────
# Route 2 — indels / MNVs through CADD's online scoring
# ──────────────────────────────────────────────────────────────────
def write_vcf(t: pd.DataFrame, path: Path = CADD_VCF) -> Path:
    """The 5-column, header-less VCF the scoring form accepts (CHROM POS ID REF ALT)."""
    v = t[t["variant_class"] == "indel_mnv"].sort_values(["pos", "ref", "alt"])
    with open(path, "w", newline="\n") as fh:
        for pos, ref, alt in zip(v["pos"], v["ref"], v["alt"]):
            fh.write(f"7\t{pos}\t.\t{ref}\t{alt}\n")
    return path


def minimal(pos: int, ref: str, alt: str) -> tuple:
    """Representation-independent key: shared suffix, then shared prefix, trimmed away.

    CADD may hand an indel back trimmed differently from how it was submitted; both
    sides are reduced to this form before matching so that is not read as a miss.
    """
    while len(ref) > 0 and len(alt) > 0 and ref[-1] == alt[-1] and (len(ref) > 1 or len(alt) > 1):
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 0 and len(alt) > 0 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return (int(pos), ref, alt)


def read_scored(path: Path) -> tuple[pd.DataFrame, str]:
    """Parse a CADD scoring result (.tsv or .tsv.gz). Returns (table, version header)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    header, names, recs = "", None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                header = line[2:].strip()
            elif line.startswith("#"):
                names = line[1:].rstrip("\n").split("\t")
            elif line.strip():
                recs.append(line.rstrip("\n").split("\t"))
    if not names:
        raise ValueError(f"{path} has no '#Chrom ...' column line — not a CADD result?")
    df = pd.DataFrame(recs, columns=names)
    return df, header


def ingest_scored(path: Path, submitted: Path, extract: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Merge an online-scoring result into the extract, matching on the minimal key.

    ``submitted`` is the VCF that produced ``path``. A variant that was in it and is not
    in the result was *declined* by CADD, which is different from one still waiting in
    another job — only the former is marked ``not_returned_by_online_scoring``.
    """
    scored, header = read_scored(Path(path))
    sent = set()
    for line in open(submitted):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 5:
            sent.add(minimal(int(c[1]), c[3], c[4]))
    if CADD_VERSION not in header:
        raise ValueError(f"result was scored with {header!r}, not {CADD_VERSION}")
    got = {}
    for pos, ref, alt, raw, phred in zip(scored["Pos"], scored["Ref"], scored["Alt"],
                                         scored["RawScore"], scored["PHRED"]):
        k = minimal(int(pos), ref, alt)
        # One variant can come back on several annotation lines; CADD reports the same
        # score on each. Keep the highest so a disagreement would at least be visible.
        if k not in got or float(phred) > got[k][1]:
            got[k] = (float(raw), float(phred))
    out = extract.copy()
    n_hit = n_declined = 0
    for i in out.index[out["variant_class"] == "indel_mnv"]:
        k = minimal(int(out.at[i, "pos"]), out.at[i, "ref"], out.at[i, "alt"])
        if k in got:
            out.at[i, "cadd_raw"], out.at[i, "cadd_phred"] = got.pop(k)
            out.at[i, "cadd_route"], out.at[i, "skip_reason"] = "online_scoring", ""
            n_hit += 1
        elif k in sent and out.at[i, "cadd_route"] != "online_scoring":
            out.at[i, "skip_reason"] = "not_returned_by_online_scoring"
            n_declined += 1
    stats = {"result_file": Path(path).name,
             "result_sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest(),
             "result_header": header,
             "submitted_file": Path(submitted).name,
             "submitted_variants": len(sent),
             "result_rows": len(scored),
             "matched": n_hit,
             "declined": n_declined,
             "returned_but_unmatched": len(got)}
    return out, stats


# ──────────────────────────────────────────────────────────────────
# The reference genome, for checking a key CADD will not check for you
# ──────────────────────────────────────────────────────────────────
def reference_region() -> tuple[int, str]:
    """(start, sequence) of the cached GRCh38 CFTR region, 1-based start.

    The same ~215 kb slice ``tools/pangolin_build.py`` fetches from Ensembl and
    validates on load. CADD's online scoring does not verify that a deleted sequence is
    the reference at that position, so a mis-keyed indel is scored without complaint;
    comparing each benchmark REF against this slice is the check that would catch it.
    """
    from pangolin_build import load_region
    start, seq, _ = load_region(verbose=False)
    return start, seq


def ref_matches(pos, ref, start: int, seq: str):
    """True/False if REF is (not) the genome at POS; None when POS is outside the slice."""
    if pos is None or ref is None or pd.isna(pos) or pd.isna(ref):
        return None
    i = int(pos) - start
    if i < 0 or i + len(ref) > len(seq):
        return None
    return seq[i:i + len(ref)] == ref


# ──────────────────────────────────────────────────────────────────
# Extract + release stamp
# ──────────────────────────────────────────────────────────────────
def empty_extract(t: pd.DataFrame) -> pd.DataFrame:
    df = t.copy()
    df["cadd_raw"] = None; df["cadd_phred"] = None; df["cadd_route"] = ""
    df["skip_reason"] = df["variant_class"].map(
        {"snv": "pending_api", "indel_mnv": "pending_online_scoring",
         "unscorable": "allele_not_ACGT", "no_change": "ref_equals_alt"})
    return df


def write_extract(df: pd.DataFrame, stats: dict) -> None:
    df = df.assign(source="REAL")[COLUMNS].sort_values(["pos", "ref", "alt"])
    df.to_csv(CADD_CSV, index=False, lineterminator="\n")
    prior = json.loads(CADD_RELEASE_JSON.read_text()) if CADD_RELEASE_JSON.exists() else {}
    scored = df["cadd_phred"].notna()
    stamp = {
        **prior, **stats,
        "resolved_version": f"{MODEL_RELEASE}, released {MODEL_RELEASE_DATE}",
        "model_release": MODEL_RELEASE,
        "model_release_date": MODEL_RELEASE_DATE,
        "model_year": MODEL_YEAR,
        "cadd_version": CADD_VERSION,
        "api": CADD_API.format(ver=CADD_VERSION, chrom="7", start="<start>", end="<end>"),
        "scope": "union of ClinVar and CFTR2 variants carrying a GRCh38 coordinate",
        "targets": int(len(df)),
        "targets_by_class": {k: int(v) for k, v in df["variant_class"].value_counts().items()},
        "scored": int(scored.sum()),
        "scored_by_route": {k: int(v) for k, v in df.loc[scored, "cadd_route"].value_counts().items()},
        "written_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    CADD_RELEASE_JSON.write_text(json.dumps(stamp, indent=2) + "\n")


def load_extract() -> pd.DataFrame:
    return pd.read_csv(CADD_CSV, dtype={"chrom": str, "ref": str, "alt": str,
                                        "cadd_route": str, "skip_reason": str},
                       keep_default_na=False, na_values={"cadd_raw": [""], "cadd_phred": [""]})


def main(argv) -> int:
    cmd = argv[1] if len(argv) > 1 else ""
    if cmd == "snv":
        t = targets()
        base = load_extract() if CADD_CSV.exists() else empty_extract(t)
        snv, stats = build_snvs(t)
        # keep any online-scored rows from an earlier run; refresh everything else
        rest = empty_extract(t[t["variant_class"] != "snv"]).set_index(KEY)
        if CADD_CSV.exists():
            old = base[base["cadd_route"] == "online_scoring"].set_index(KEY)
            rest.update(old[["cadd_raw", "cadd_phred", "cadd_route", "skip_reason"]])
        out = pd.concat([snv, rest.reset_index()], ignore_index=True)
        stats["api_run_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        write_extract(out, stats)
        print(out.groupby(["variant_class", "cadd_route", "skip_reason"], dropna=False).size().to_string())
    elif cmd == "vcf":
        p = write_vcf(targets())
        print(f"wrote {p} ({sum(1 for _ in open(p))} variants, {p.stat().st_size:,} bytes)")
    elif cmd == "ingest":
        out, stats = ingest_scored(Path(argv[2]), Path(argv[3]), load_extract())
        stats["ingested_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        prior = json.loads(CADD_RELEASE_JSON.read_text()).get("online_scoring", [])
        prior = [r for r in prior if r["result_file"] != stats["result_file"]]
        write_extract(out, {"online_scoring": prior + [stats]})
        print(json.dumps(stats, indent=2))
        print(out.groupby(["variant_class", "cadd_route", "skip_reason"], dropna=False).size().to_string())
    else:
        print("usage: python tools/cadd_build.py snv | vcf | ingest <result.tsv.gz> <submitted.vcf>")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
