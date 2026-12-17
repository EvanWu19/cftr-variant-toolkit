# `data/` — how to fetch and build every extract

> **Four of the eleven extracts are committed**, in
> [`publishable/`](publishable/LICENSES.md) — gnomAD (ODbL+MIT), AlphaMissense
> (CC BY 4.0), EVE (MIT) and ClinVar (CC0). Everything else under `data/`, and all of
> `outputs/`, is gitignored: **ESM1b** (scores CC BY-NC), **REVEL** (non-commercial),
> **PrimateAI** (Illumina "research use only"), **SpliceAI** (CC BY-NC 4.0),
> **Pangolin** (non-commercial), **CADD** (separate academic and commercial terms)
> and **CFTR2** (terms forbid
> republishing any portion, including derived extracts) are **not redistributed**
> here — build them locally with the recipes below.
>
> The loaders resolve `data/<file>` first and fall back to `data/publishable/<file>`,
> so the four shipped extracts work on a fresh clone with no setup, and a local build
> always takes precedence over the shipped snapshot.

**There is one data folder now, not two.** Every dataset — whether it's pulled
live from an API, filtered from a bulk download, or produced by running a model
locally — lands in `data/`. There is no separate cache directory.

**The fetch/build code lives in the notebook that owns the tool, not in a
separate script.** Open that notebook, find the "Fetching/Building the REAL
data" cell near the top, and run it — it either queries a live source directly,
or tells you exactly what to manually download and where to put it before
re-running. This table is the summary; the notebook cell is the actual recipe.

The one exception is [`../tools/spliceai_build.py`](../tools/spliceai_build.py), which holds the
tabix/bgzf plumbing `tools/07` needs — a hand-rolled binary index parse, because
`pysam` does not build on Windows. It is committed and imported in the open, and
`tools/07` introduces each of its five functions; the recipe itself still lives in
the notebook.

Once you have rebuilt an extract, `python verify_data.py` checks its `sha256`/row
count against [`../data_manifest.json`](../data_manifest.json) (the machine-readable
version of everything below).

---

## Live-fetched (the notebook queries a public API/FTP directly — no manual download)

| Tool | Save-as in `data/` | Rows | Notebook | Source | Notes |
|---|---|---|---|---|---|
| **gnomAD (all CFTR)** | `gnomad_cftr_all.tsv` + `gnomad_cftr.release.json` | 7,577 | `tools/01_gnomad.ipynb` | gnomAD v4.1.1 GraphQL API (`ENSG00000001626`, `gnomad_r4`) | **No PASS/AC filter** → 7,577 incl. AC0-filtered (see the live-computed funnel in tools/01). One table, classified into `gnomad_class` = missense (2,432) / noncoding (4,614) / other_coding (381) / noncanonical (150) on the canonical transcript ENST00000003084: the per-gene query reports each variant against its most-severe transcript (kept in the `reported_*` columns), so the fetch re-anchors `consequence`/`hgvs_c`/`hgvs_p` with a second query of the canonical transcript; `load_gnomad_missense()`/`load_gnomad_noncoding()` in `toolkit.py` are in-memory filters over it, not separate files. `gnomad_af` is gnomAD v4.1's joint (exome+genome combined) AC/AN, not `max(exome_af, genome_af)` |
| **AlphaMissense** | `alphamissense_cftr.tsv` + `alphamissense_cftr.release.json` | 28,120 (true saturation: 1,480 residues × 19) | `tools/02_alphamissense.ipynb` | `AlphaMissense_aa_substitutions.tsv.gz` (protein-keyed), streamed from Google's public `dm_alphamissense` GCS bucket and filtered to UniProt P13569 | **CC BY 4.0** (DeepMind relicensed from CC BY-NC-SA on 2024-03-13). No version string in the GCS URL, so the fetch cell records the file's HTTP `Last-Modified`/`ETag` in the `.release.json` sidecar (`am_release` column) |
| **ClinVar** | `clinvar_cftr.tsv` + `clinvar_cftr.release.json` | ~6,100+ (drifts by design) | `benchmark/00_clinvar.ipynb` | `variant_summary.txt.gz` (default) or a pinned `archive/variant_summary_YYYY-MM.txt.gz`, streamed from `ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/` and filtered to `GeneSymbol=='CFTR', Assembly=='GRCh38'` | **Pinnable** — set `CLINVAR_RELEASE` in the fetch cell to `'latest'` (default; dated via HTTP `Last-Modified`, recorded in the `.release.json` sidecar) or `'YYYY-MM'` to reproduce a specific past month |
| **CADD** | `cadd_cftr.csv` + `cadd_cftr.release.json` | 6,589 targets / 6,523 scored (the target list is ClinVar ∪ CFTR2, so it drifts with ClinVar) | `tools/cadd_build.py`; read by `predict/09_cadd.ipynb` and by `tools/09_cadd.ipynb` §3 (§1–2 of `tools/09` query the live API, one variant per call) | CADD v1.7 GRCh38, by its two routes: SNVs from the range API `https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/`, indels and MNVs from the online scoring service `https://cadd.gs.washington.edu/score` | **A cache, not a release** — CADD ships no per-gene file, so the extract holds one row per benchmark variant, scored or not, with `cadd_route` and `skip_reason`. Three steps: `python tools/cadd_build.py snv` (258 requests of ≤ 100 bases; the API **silently truncates** a longer range, so the build asserts every position returned all three alleles), `python tools/cadd_build.py vcf` (writes `cadd_cftr_nonsnv.vcf`), then upload that file **by hand** and run `python tools/cadd_build.py ingest <result.tsv.gz> <submitted.vcf>`. The upload is manual on purpose: the form carries terms the submitter accepts, and result URLs are unauthenticated. Online scoring returns nothing for alleles > 50 bp (57 here) and does not check REF against the genome — `predict/09` §3 does. Not redistributed (separate academic/commercial terms). **v1.7 = Schubach 2024, released 2024-01-05** — *not* the 2021 CADD-Splice paper, which is v1.6 |

## Manual download + build (the notebook has a cell that reads the file once you provide it)

| Tool | Save-as in `data/` | Rows | Notebook | Manual download | Source | License |
|---|---|---|---|---|---|---|
| **CFTR2** | `cftr2_cftr.csv` + `cftr2_cftr_alleles.csv` (one row per allele: 2,173) + `cftr2_cftr.release.json` | 2,097 (2,092 variants + 5 footnote lines; 1,893 variants with a GRCh38 coordinate) | `benchmark/01_cftr2.ipynb` | `CFTR2_30January2026.xlsx` (filename configurable in the build cell) | cftr2.org variant-list history tab | CFTR2 public data-use terms — **cite CFTR2** |
| **EVE** | `eve_cftr_2021-08.csv` + `eve_cftr_2021-08.release.json` | 26,809 | `tools/03_eve.ipynb` | `EVE_all_data.zip` → reads only `variant_files/CFTR_HUMAN.csv` from inside it | https://evemodel.org (release 2021-08, UniProt P13569) | **MIT** — confirmed on evemodel.org's download pages (2026-08-07); covers the scores, not just the GitHub code |
| **ESM1b** | `esm1b_cftr.csv` + `esm1b_cftr.release.json` | 28,120 | `tools/04_esm1b.ipynb` | `ALL_hum_isoforms_ESM1b_LLR.zip` → reads only `…/P13569_LLR.csv` from inside it | HuggingFace Space `ntranoslab/esm_variants` | MIT (code); scores per publication |
| **REVEL** | `revel_cftr_v1.3.csv` + `revel_cftr_v1.3.release.json` | 10,826 raw (all CFTR transcripts) → **9,730** canonical-transcript-only | `tools/05_revel.ipynb` | `revel-v1.3_all_chromosomes.zip` → streams `revel_with_transcript_ids` (6.5 GB member, stops after chr7) | https://sites.google.com/site/revelgenomics | **Non-commercial** (contact authors otherwise) |
| **PrimateAI** | `primateai_cftr.csv` + `primateai_cftr.release.json` | 9,722 | `tools/06_primateai.ipynb` | `primateAI/PrimateAI_scores_v0.2_hg38.tsv.gz` (~910 MB, streams full genome, not chromosome-sorted) | Illumina BaseSpace https://basespace.illumina.com/s/cPgCSmecvhb4 (native v0.2 release) | **"For research use only"** (Illumina, 2018, stated verbatim in the file header) |
| **SpliceAI** | `spliceai_cftr_2021_v1.3.csv` + `spliceai_cftr_2021_v1.3.release.json` | 2,075,730 (566,106 SNVs + 1,509,624 indels) | `tools/07_spliceai.ipynb` | `spliceai_scores.masked.snv.hg38.vcf.gz` + `.tbi` (~26.6 GB) and `spliceai_scores.masked.indel.hg38.vcf.gz` + `.tbi` (~64.1 GB) — the notebook seeks directly to the CFTR region via the `.tbi` index, never reading the full files | Illumina BaseSpace share https://basespace.illumina.com/s/otSPW8hnhaZR (`genome_scores_v1.3`) | **CC BY-NC 4.0** — attribute SpliceAI + Illumina |
| **Pangolin** | `pangolin_cftr.csv` + `pangolin_cftr.release.json` | 1,892 scored / 2,097 targets | `tools/08_pangolin.ipynb` | No data file — `pip install` the model package; the notebook auto-fetches+caches the ~215 kb CFTR reference region from Ensembl on first run (no whole-genome download) and needs `data/cftr2_cftr.csv` built first | github.com/tkzeng/Pangolin (Zeng & Li 2022, PMID 35449021) | non-commercial |

Notes:
- **EVE** is MIT-licensed (confirmed 2026-08-07) — safe to publish alongside
  AlphaMissense/gnomAD/ClinVar. It has no live download endpoint to date-check
  (manual zip), so version tracking instead reads the zip's own embedded
  per-file timestamp for `CFTR_HUMAN.csv`, exposed as the `eve_release` column.
- **ESM1b** is the same manual-zip situation as EVE — no live endpoint to date-check,
  so version tracking reads the zip's own embedded per-file timestamp for
  `P13569_LLR.csv`, exposed as the `esm1b_release` column.
- **REVEL** is the same manual-zip situation too — version tracking reads the zip's
  embedded timestamp for its one member, `revel_with_transcript_ids`, exposed as the
  `revel_release` column. REVEL's raw file also carries scores from a second CFTR
  transcript besides the canonical one; `load_revel()` drops it (verified against
  live Ensembl VEP as stale/unreliable, not real alternative-isoform biology — see
  `tools/05_revel.ipynb`), so the loaded table (9,730) is smaller than the raw file.
- **PrimateAI** (as of 2026-08-08) uses its own native genome-wide release (Illumina
  BaseSpace, v0.2, hg38), not dbNSFP — 9,722 of CFTR's 9,730 true possible missense
  SNVs, effectively saturating, scored under one confirmed-canonical UCSC transcript
  (`uc003vjd` = `ENST00000003084`). Coordinate-keyed (`chr`→bare-number normalized in
  the build cell — the source uses UCSC-style `chr7`, everything else here uses `7`).
  Version tracking reads the release gzip's own `MTIME` header field directly
  (2018-09-04), exposed as the `primateai_release` column. License is "for research
  use only" (Illumina), stricter than the old dbNSFP-inherited "non-commercial" note.
- **AlphaMissense** is true saturation (28,120 = 1,480 residues × 19), sourced from
  DeepMind's protein-keyed release file (`AlphaMissense_aa_substitutions.tsv.gz`) —
  see `tools/02_alphamissense.ipynb` for why the genome-coordinate file undercounts.
- **SpliceAI** is built from the **masked** release of both variant classes, per
  Illumina's recommendation for variant interpretation. The build cell falls back to
  the `raw` file of whichever class is missing or zero-byte, so every row carries
  `score_type` rather than assuming it. Watch the `masked.indel` download in
  particular — at 64 GB a browser can report success and still leave a truncated
  file; a complete bgzip ends with a 28-byte EOF block, and `tools/07` shows the
  one-liner that checks for it. Version
  tracking here needs no download date — the VCFs state their own version in their
  headers (`##fileDate`, `##reference`, and the SpliceAI annotation version inside
  `##INFO`), and the build cell copies that into the `.release.json` sidecar,
  exposed as the `spliceai_release` column. All four deltas are kept alongside
  `spliceai_ds_max`, so the headline collapse is always reversible.
- **Pangolin** is the only entry here that is a **model run** rather than a download —
  no precomputed release has been found for it, and it is not in dbNSFP. The default
  `SCOPE = "cftr2"` scores the CFTR2 list (2,097 rows → 1,893 with GRCh38 coordinates
  → 1,892 scored; the rest keep a `skip_reason`); `SCOPE = "curated"` scores the 5
  classic alleles as a fast install check. **Both are `source='REAL'`** — a narrower
  scope means less coverage, not less real output, and `DEMO` in this repo means
  hand-authored numbers. Its `.release.json` records two different things: the
  **model's release** (Zeng & Li 2022), which is the temporal anchor for reasoning
  about what could have informed the model, and the **run provenance** — package
  version, SHA-256 of the twelve weight files, reference region, torch build and
  device — which is what a rerun must match. Both are written *while the model runs*,
  because neither can be reconstructed from a finished CSV. Unlike SpliceAI, the
  stored `pangolin_score` is a collapse (`max(gain, |loss|)`) and the direction of the
  change is not retained; use SpliceAI's deltas when you need the mechanism.
- **ClinVar's whole history is public.** NCBI archives `variant_summary` monthly back
  to 2015-02 at `.../tab_delimited/archive/`. `benchmark/00_clinvar.ipynb` section 5
  reads one release per year to reconstruct when each CFTR variant was first called
  pathogenic — the file itself is a snapshot with no such field, and its
  `LastEvaluated` column is the most recent review, which points the wrong way in
  time. Each release is filtered to CFTR/GRCh38 on the way in and cached under
  `data/clinvar_history/`, so the ~1.7 GB of downloads happens once.
- **CFTR2 keeps every past release**, linked from its *CFTR2 Variant List History*
  page and served from `https://cftr2.org/sites/default/files/CFTR2_<DDMonthYYYY>.xlsx`
  (verified 2026-08-19: all 12 releases in the series fetch byte-identical to local
  copies, with no session or site-agreement needed). The build cell reads whatever
  release date is in the workbook's own header and records it in
  `cftr2_cftr.release.json`, so a run can be pinned to a specific release. Section 2 of
  `benchmark/01_cftr2.ipynb` downloads the whole series to reconstruct when each
  CF-causing call was made; downloading is what CFTR2's terms permit, republishing is
  not, so none of it is committed.

---

For the exact query strings, checksums, and build provenance of every item above,
see [`../data_manifest.json`](../data_manifest.json).
