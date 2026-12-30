# Gene selection: which genes, in what order

Method version **1.0.0** · first run 2026-12-30 · implemented in
[`prioritize/rank_genes.py`](../prioritize/rank_genes.py), which is the only implementation.

This toolkit aims to cover every human gene. It cannot build them all at once, so the order
has to come from somewhere. This document is that somewhere: a published rule that produces
the order from public data, a statement of what the rule does not capture, and the
maintenance rule that keeps the order current. Nobody picks the next gene by hand.

## 1. Principles

1. **Every scored input is measured for every gene from a public, dated file.** No score
   depends on what a maintainer happens to know about a gene.
2. **Sparse resources decide content, not order.** A dedicated database, functional assays
   or an expert panel exist for a few hundred genes at most. They determine *what is built*
   for a gene. They do not move it up the list, because a score built on them would mostly
   measure which genes had been looked up.
3. **Equal weights, and the cost of that choice is shown.** There is no objective weighting
   of clinical demand against research attention. The weights are equal, and §6 reports how
   far the order moves under other weightings.
4. **Reproducible from the repository.** Two commands rebuild the ranking; every input is
   stamped with its URL, size and checksum.

## 2. Inputs

| Input | Source | Used for |
|---|---|---|
| MANE Select summary (v1.5) | NCBI / EMBL-EBI | The gene universe; chromosome and strand |
| `variant_summary.txt.gz` | NCBI ClinVar | Per-gene counts of submissions and classifications |
| `gene2pubmed.gz` | NCBI Gene | Publications linked to each gene |
| `target-genes` | MaveDB API | Functional-assay score sets per gene (flag only) |
| [`prioritize/resources.tsv`](../prioritize/resources.tsv) | This repo, hand-maintained | Dedicated per-gene databases (flag only) |

Terms relied on: ClinVar, NCBI Gene and MANE are distributed by NCBI, whose stated policy
is that it "places no restrictions on the use or distribution of the data"; MaveDB's bulk
data is CC0. The files in `prioritize/out/` hold counts and public identifiers derived from
these sources, and reproduce no variant-level record from any of them.

## 3. Eligibility

A gene is in the ranking if it has a **MANE Select transcript on GRCh38 chromosomes 1–22,
X or Y**. That gives **19,299 genes**. The rule exists because every build step is anchored
to one transcript; a gene without an agreed transcript cannot be built without a judgment
call, and those are deferred, not guessed. Mitochondrial genes and genes without MANE Select
are therefore out of scope for now.

## 4. Measures

All counts are per gene. ClinVar counts use GRCh38 rows, one per allele, germline
classification.

| Axis | Measure | Definition |
|---|---|---|
| **Demand** — how much the gene is tested, and how much is unresolved | `n_submissions` | Sum of submitters over the gene's ClinVar variants |
| | `n_unresolved` | Variants classified *Uncertain significance* or *Conflicting* |
| **Attention** — how much research the gene receives | `n_pubs` | Distinct PubMed records linked to the gene, after dropping any record linked to more than 100 human genes |
| **Readiness** — whether a predictor can be graded on the gene | `n_limiting_class` | min(pathogenic or likely pathogenic, benign or likely benign): the size of the smaller labelled class |

Three definitions need stating, because each changes the counts:

- **A variant belongs to the gene its HGVS name is written against** — the symbol in
  `NM_000492.4(CFTR):c.…` — not to every gene ClinVar lists it under. ClinVar reports a
  variant for each gene whose span contains it, so TTN's variants are also reported for
  TTN-AS1 and ATM's for C11orf65. Counting by name assigns each variant once. Of 4,652,451
  GRCh38 rows, 6,225 have no single gene (multi-gene deletions and duplications) and are not
  counted; 99.3% of assigned alleles fall in an eligible gene.
- **Conflicting is its own class.** It counts toward `n_unresolved` and never toward either
  labelled class.
- **Bulk publications are removed.** A paper linked to more than 100 genes is a genome
  annotation or a large screen, not attention to any one gene. 1,204 such records are
  dropped, which removes 25% of all gene–paper links.

## 5. Score, order and batches

1. Each measure is converted to a **percentile rank** among the 19,299 genes (ties share
   their average rank).
2. An axis score is the mean of its measures' percentiles.
3. **Priority = the mean of the three axis scores**, weighted 1 : 1 : 1.
4. Genes are ordered by priority, highest first. Ties break on `n_submissions`, then
   alphabetically, so the order is reproducible from the table alone.

Percentile ranks are used instead of raw or log-scaled counts so that one very large gene
does not set the scale: TTN has more submissions than any other gene largely because it is
the longest coding sequence.

| Batch | Ranks | Genes |
|---|---|---|
| 1 | 1–25 | 25 |
| 2 | 26–100 | 75 |
| 3 | 101–500 | 400 |
| 4 | 501–2,000 | 1,500 |
| On demand | 2,001+ | 17,299 |

### The order of work

1. **CFTR, the reference gene.** Built first whatever its rank, because the new code is
   accepted only when it reproduces the existing CFTR extracts.
2. **The pilot set**, chosen by the coverage rule in §5.1.
3. **The rest of batch 1 in rank order**, then batches 2, 3 and 4 in rank order. A batch
   starts when every gene of the previous batch has either built or has a logged failure.
4. **On demand:** any other eligible gene, built through the generic path when asked for.

### 5.1 Pilot coverage rule

The first genes are not simply ranks 1, 2, 3. They are the smallest set that, between them,
exercises every situation the code must handle:

| Case | Why it needs a pilot |
|---|---|
| Minus strand | CFTR is plus-strand; coordinate, naming and splice code has never run the other way |
| Dedicated curated database, other than CFTR2 | One adapter does not show the truth-set interface is general |
| Functional assay data (MaveDB) | A second kind of truth set, independent of clinical labels |
| Expert-panel tier (≥ 50 expert-reviewed ClinVar records) | The generic curated tier |
| Generic path only (none of the three above) | What most genes look like |

Selection is greedy: walking down the ranking, take the gene that adds the most uncovered
cases, ties going to the higher rank, until every case is covered.

**Result of the first run: BRCA1 (rank 1) and RB1 (rank 12).** BRCA1 covers four cases at
once; RB1 is the highest-ranked gene with no dedicated database, no functional data and no
expert-panel tier.

### 5.2 What gets built for each gene

The `truth_sets` column lists the label sources that apply to a gene. ClinVar applies to
all. The expert-panel tier applies to 67 genes, MaveDB to 565, and a dedicated database to
the genes in `resources.tsv` whose terms have been read. A row in that file counts only when
`terms_checked` is `yes`; a candidate row has no effect anywhere.

## 6. First run

Inputs: ClinVar `variant_summary` last modified 2026-12-28; `gene2pubmed` 2026-12-30;
MANE v1.5; MaveDB target list fetched 2026-12-30.

Top 25:

| Rank | Gene | Rank | Gene | Rank | Gene | Rank | Gene | Rank | Gene |
|---|---|---|---|---|---|---|---|---|---|
| 1 | BRCA1 | 6 | MSH2 | 11 | CHEK2 | 16 | KMT2A | 21 | VHL |
| 2 | BRCA2 | 7 | TP53 | 12 | RB1 | 17 | DICER1 | 22 | APC |
| 3 | ATM | 8 | PTEN | 13 | KCNH2 | 18 | LDLR | 23 | SMAD4 |
| 4 | CFTR | 9 | CDH1 | 14 | SCN5A | 19 | CREBBP | 24 | RET |
| 5 | MLH1 | 10 | TSC2 | 15 | FBN1 | 20 | SMARCA4 | 25 | STK11 |

CFTR ranks 4th of 19,299. Three genes rank above it.

**Why CFTR is that high.** The score is an average of ranks, so it rewards a gene that is
high on every axis over a gene that is first on one. CFTR is 18th by submissions, 43rd by
unresolved variants, 21st by publications and 19th by limiting class. Only five genes are in
the top 100 on all four measures: ATM, BRCA1, BRCA2, CFTR and MLH1. The genes that beat CFTR
on testing volume mostly fall on the attention axis:

| Gene | Submissions rank | Unresolved rank | Publications rank | Limiting-class rank | Final rank |
|---|---|---|---|---|---|
| CFTR | 18 | 43 | 21 | 19 | 4 |
| TTN | 1 | 1 | 1,251 | 1 | 92 |
| NF1 | 6 | 5 | 576 | 3 | 33 |
| APC | 5 | 4 | 472 | 6 | 22 |
| MSH6 | 8 | 10 | 1,217 | 9 | 89 |
| TP53 | 47 | 159 | 1 | 25 | 7 |

CFTR's position therefore depends on the attention axis being present and on how it is
measured; see the sensitivity table and §7.

**Sensitivity to the weights.** Each row re-ranks all genes under a different weighting and
compares the result with the published order.

| Weighting (demand : attention : readiness) | Spearman vs published | Top 25 shared | Top 100 shared | Top 500 shared | CFTR rank |
|---|---|---|---|---|---|
| Published, 1 : 1 : 1 | 1.000 | 25 | 100 | 500 | 4 |
| 2 : 1 : 1 | 0.975 | 22 | 94 | 457 | 4 |
| 1 : 1 : 2 | 0.995 | 22 | 92 | 457 | 4 |
| 1 : 0 : 1 (no attention) | 0.870 | 9 | 54 | 303 | 16 |
| Demand only | 0.811 | 8 | 46 | 271 | 27 |
| Attention only | 0.784 | 4 | 14 | 150 | 21 |
| Readiness only | 0.875 | 10 | 52 | 288 | 19 |

Reading: doubling one axis changes 3 of the top 25. Removing an axis changes most of them.
The order is stable to the size of the weights and depends on all three axes being present.
The attention axis is the one that most separates this ranking from a ranking by ClinVar
volume alone: on demand alone CFTR is 27th and the list is led by long genes.

## 7. What the ranking does not capture

- **It measures attention already paid, not need.** A gene that is under-tested and
  under-studied ranks low for exactly that reason. This order is for building a toolkit
  where data exists; it is not a statement of which genes deserve more work.
- **Clinical testing volume reflects which panels are ordered**, chiefly hereditary cancer
  and cardiology. Batch 1 is mostly cancer-predisposition genes as a result.
- **Publication counts favour older, heavily studied genes** and count every kind of paper,
  not variant interpretation specifically. `gene2pubmed` is also a set of links curated by
  NCBI, not a search of all literature, and curation depth differs between genes: TTN has
  369 linked records and CFTR 7,050. This is the least robust of the four measures and the
  first candidate for replacement in a later version.
- **Readiness uses all variant types.** For missense predictors the limiting class is much
  smaller: 2,317 genes have at least 20 variants in their smaller labelled class, but only
  279 have at least 20 pathogenic and 20 benign *missense* variants. CFTR has 295 and 17.
  The ranking orders the work; it does not promise a usable benchmark for every gene in it.
- **Gene length is not corrected for.** `gene_length` is in the table for anyone who wants
  to.
- **Symbol matching.** ClinVar and MaveDB are joined to MANE by gene symbol; a renamed gene
  can lose counts until the sources agree.

## 8. Maintenance rule

This section governs the toolkit, not only its first build.

1. **One source of order.** The committed `prioritize/out/gene_ranking.tsv` is the work
   order for building new genes and for refreshing built ones. Work is not started out of
   order except as rule 8 allows.
2. **Recompute on a schedule.** The ranking is recomputed in the first week of January,
   April, July and October, and again before any new batch is started. Each recompute is one
   commit containing the four output files.
3. **Review what moved.** A recompute writes `rank_changes.tsv`, listing every gene whose
   batch changed. That file is read before the commit is accepted. The script refuses to
   write a ranking if CFTR is missing or if the number of eligible genes moved by more than
   5%, since either means an input changed shape.
4. **Built genes stay built.** A gene that has been built is never removed because its rank
   fell. It remains maintained. Only genes not yet built follow the new order.
5. **Refresh order.** When an upstream source releases new data or a tool releases a new
   version, CFTR is refreshed first as the regression check, then built genes in rank order.
6. **Changing the method.** The parameters at the top of `rank_genes.py` are the method.
   Any change needs a version bump (major: an axis or measure added or removed; minor: a
   parameter or definition changed; patch: no change to the order), and a changelog entry
   below giving the reason, the sensitivity table before and after, and the number of genes
   that changed batch.
7. **New scored inputs must satisfy principle 1.** A source that covers only some genes, or
   that is curated by hand, can add a flag or a truth set. It cannot enter the score.
8. **Out-of-order requests.** Anyone may ask for a specific gene. It is built as an
   on-demand gene and recorded in `prioritize/requests.tsv` with the date and reason. The
   request does not change the ranking.
9. **Dedicated databases.** A row in `resources.tsv` is set to `terms_checked = yes` only
   with the date and the source of the terms recorded, and is re-read before any release
   that ships data derived from it.

### Changelog

| Version | Date | Change |
|---|---|---|
| 1.0.0 | 2026-12-30 | First version. |

## 9. Reproduce

```bash
python prioritize/rank_genes.py fetch   # ~760 MB of public downloads into prioritize/raw/
python prioritize/rank_genes.py rank    # ~2 minutes; writes prioritize/out/
```

Requires Python 3.10+ with `pandas` and `numpy`.
