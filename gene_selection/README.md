# Gene selection method (preview of the multi-gene toolkit)

This toolkit covers one gene, CFTR. Its successor, `gene-variant-toolkit`, extends the same
approach to other genes and is in development; that repository is not public yet. The rule
that decides **which genes it takes on, and in what order,** is published here first so the
order is on record before any of the work is.

- **[`docs/GENE_SELECTION.md`](docs/GENE_SELECTION.md)** — the method (version 1.0.0), its
  first results, what it does not capture, and the maintenance rule.
- **[`prioritize/rank_genes.py`](prioritize/rank_genes.py)** — the only implementation.
  `fetch` downloads the public inputs; `rank` rebuilds everything in `prioritize/out/`.
- **[`prioritize/out/gene_ranking.tsv`](prioritize/out/gene_ranking.tsv)** — all 19,299
  eligible genes with every measure, the priority score, the rank and the work batch.
- [`prioritize/out/sensitivity.tsv`](prioritize/out/sensitivity.tsv),
  [`pilot_set.tsv`](prioritize/out/pilot_set.tsv) and
  [`inputs.release.json`](prioritize/out/inputs.release.json) — the weighting check, the
  pilot genes, and the URL, size and checksum of every input.

In short: a gene is eligible if it has a MANE Select transcript. Each eligible gene is
ranked on clinical demand (ClinVar submissions and unresolved variants), research attention
(linked PubMed records) and benchmark readiness (the size of its smaller labelled class);
the three ranks are averaged with equal weight. It is a rank-aggregation rule, not a trained
model. Dedicated databases, functional assays and expert panels decide what is built for a
gene, not its position.

This folder is a snapshot of method version 1.0.0, run on 2026-12-30. The maintained copy
will live in `gene-variant-toolkit` once that repository is public; nothing else in this
repository depends on this folder.
