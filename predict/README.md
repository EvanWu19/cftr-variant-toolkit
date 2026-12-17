# `predict/` — every tool against both benchmarks

`tools/01–09` introduce one predictor each; `benchmark/00–01` introduce the two truth sets.
This folder cross-checks them, one notebook per tool: `predict/NN_<tool>.ipynb` mirrors
`tools/NN_<tool>.ipynb`. Each asks
the same four questions of both ClinVar *and* CFTR2, in the same order, with the same output
schema, so the answers are comparable across tools and a new tool is a swapped parameter block:

1. **Coverage and agreement** — who does the tool reach, and how does its score distribute over
   each benchmark's disease-causing categories?
2. **The same thing, leakage-free** — restricted to labels the benchmark first made *after* the
   tool shipped, using the per-variant dates reconstructed in `benchmark/00` §5 and
   `benchmark/01` §2.
3. **Degradation** — did accuracy drop between 1 and 2?
4. **The unclassified** — what does the tool say about the VUS neither benchmark can call?

| Notebook | What it does |
|---|---|
| [`01_gnomad.ipynb`](01_gnomad.ipynb) | The baseline every predictor must beat: allele frequency alone, vs both benchmarks. Template for the series. |
| [`02_alphamissense.ipynb`](02_alphamissense.ipynb) | Protein-keyed and saturated. AUROC 0.982 / 0.956; the protein key *rotates* the benchmarks — ClinVar loses its negative class, CFTR2 its positive one. |
| [`03_eve.ipynb`](03_eve.ipynb) | Ranks well (AUROC 0.994 / 0.851) and calls badly (CFTR2 specificity 0.455) — it calls 59.2% of all CFTR substitutions pathogenic. |
| [`04_esm1b.ipynb`](04_esm1b.ipynb) | Inverted score direction, verified rather than assumed: the wrong direction reads AUROC 0.035 while sensitivity and specificity look identical. |
| [`05_revel.ipynb`](05_revel.ipynb) | The only label-supervised tool, so the hold-out is the measurement. Near-flat, and the notebook says why that is weaker evidence than it looks. |
| [`06_primateai.ipynb`](06_primateai.ipynb) | Sensitivity 0.193 at specificity 1.000. A threshold sweep moves sensitivity 0.941 → 0.067 while AUROC never moves. |
| [`07_spliceai.ipynb`](07_spliceai.ipynb) | Sensitivity 0.191 on everything it scores, **0.957** restricted to non-coding. Only the second is a statement about the model. |
| [`08_pangolin.ipynb`](08_pangolin.ipynb) | The same domain swing on an independently built model (0.207 → 0.940), plus the universe caveat: its extract is the CFTR2 list, not the genome. |
| [`09_cadd.ipynb`](09_cadd.ipynb) | Every variant class on one scale, and the mirror image of `01`: AUROC 0.993 / 0.868 and specificity **0.959 / 0.179** at the same cut. ClinVar's benign class is 93% non-missense SNVs; CFTR2's is 85% missense, where CADD is last of six tools (AUROC 0.738). |

`09_cadd` reads `data/cadd_cftr.csv`, a cache over exactly the ClinVar ∪ CFTR2 variants that
`tools/cadd_build.py` builds — CADD ships no per-gene file. See
[`../data/README.md`](../data/README.md) for the three build steps, one of which is a manual
upload.

### What the series found across all nine

Four results recur, each reached independently by notebooks that share only the module in
[`crosscheck.py`](crosscheck.py):

- **ClinVar cannot measure a missense predictor's specificity.** Of its 1,649 benign-class
  CFTR variants, **16** are single-residue substitutions — four notebooks found this
  separately. CFTR2's 33 negatives are the only usable negative class for those tools.
  `09_cadd` shows what the sixteen hide: on the same missense rows CADD reads AUROC 0.994
  against ClinVar, level with the best tool, and 0.738 against CFTR2, last of six. The two
  benign missense classes share one variant — ClinVar calls 27 of CFTR2's 33 *Conflicting*
  and 5 *Uncertain*.
- **The benign class decides the answer, in either direction.** Allele frequency reads AUROC
  0.52 against ClinVar and 0.97 against CFTR2 (`01`); CADD reads 0.993 and 0.868, with
  specificity 0.959 and 0.179 at one cut (`09`). Both gaps come from the two benchmarks'
  benign classes being different populations, and the two tools sit on opposite sides of it.
- **The denominator moves splice results five-fold.** SpliceAI 0.191 → 0.957 and Pangolin
  0.207 → 0.940 once restricted to non-coding, on two independently built models and two
  independent truth sets.
- **A hold-out is mostly a composition probe.** For the eight label-unsupervised tools it
  tests only second-order exposure, and in every case the aggregate move is explained by
  review tier or release cadence rather than leakage. Only `05_revel` tests the first-order
  claim, and it comes out near-flat. `09_cadd` has the one ClinVar hold-out outside the
  splice tools with both classes large enough to read (243 pathogenic, 307 benign), and it
  is flat; its CFTR2 hold-out is a single release that is 93% missense.

### What `01_gnomad` found

The same score, the same day, reads **AUROC 0.52 against ClinVar and 0.97 against CFTR2**. Not a
join bug — a fact about the benchmarks. ClinVar's 756 `Likely benign` CFTR variants sit at median
AF 1e-6, as rare as its pathogenic ones, because many are single-submitter computational
assertions rather than frequency observations; CFTR2's Non CF-causing determinations rest on
patient and functional data and really are common. Drop that one ClinVar tier and the gap mostly
closes (0.87 on the remaining 53). **Never report one AUROC for "the benign class"** without
naming the benchmark and the tier.

Two more that generalise: sensitivity is 0.01–0.05, so BA1 is a filter rather than a classifier,
and the specificity of 1.000 beside it is nearly content-free. And gnomAD has no training
cut-off, so question 2 returns an empty set — reported as *not applicable*, not as a zero. Its
circularity runs backwards instead: ACMG BA1/BS1 means the benchmark's benign labels are partly
derived from gnomAD. At least 98% of ClinVar's benign CFTR calls were first made after BA1/BS1
were published criteria (the other 34 predate the release archive and cannot be dated), which
bounds that exposure without measuring it.

### Per-tool outputs

Each per-tool notebook writes the same three files, so all of them concatenate into one
cross-tool table:

| File | Contents |
|---|---|
| `predict_<tool>_clinvar_rows.csv` | one row per ClinVar variant: key, score, stored call, label, label date + basis, domain/leakage/concordance flags |
| `predict_<tool>_cftr2_rows.csv` | the same 17 columns for CFTR2 — **gitignored and never committed**, see below |
| `predict_<tool>_metrics.csv` | one row per (benchmark × subset): n, TP/FP/FN/TN, sensitivity, specificity, AUROC, AUPRC, base rate |

⚠ **CFTR2 row-level output stays local.** CFTR2's terms (§12) forbid republishing its content, so
the per-variant CFTR2 file may be written to gitignored `outputs/` but must never be committed,
and no notebook cell may print CFTR2 rows — aggregates only. ClinVar is public domain and prints
freely.

## Requirements

Each notebook reads its tool's extract and both benchmarks, so build those first; see
[`../data/README.md`](../data/README.md). gnomAD, AlphaMissense, EVE and ClinVar ship with the
repo. CFTR2 does not: run `benchmark/01_cftr2.ipynb`'s build cell on your own download of the
workbook, and the history cells of `benchmark/00` and `benchmark/01` for the label dates the
hold-out uses. A missing tool extract makes its loader return a DEMO or empty table; check the
`source` column before reading any number here as a finding.

Run a notebook from this folder, so that `crosscheck.py` and `../toolkit.py` import:

```bash
jupyter nbconvert --to notebook --execute --inplace predict/02_alphamissense.ipynb
```
