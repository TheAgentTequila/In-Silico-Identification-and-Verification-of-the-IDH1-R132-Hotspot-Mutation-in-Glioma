# IDH1 R132 Hotspot Mutation Analysis for Glioma

A Biopython pipeline that identifies and verifies the **IDH1 R132 hotspot mutation** — the
single most diagnostic mutation in glioma — using data fetched live from NCBI. Every
gene/accession/codon-specific value is a CLI argument, so the same pipeline can be pointed
at a different reference protein and hotspot codon without editing the code.

## Background

IDH1 (isocitrate dehydrogenase 1) mutations, almost always at codon **132** (R132H being most
common, followed by R132C, R132G, R132S, R132L), are the defining molecular feature separating
**IDH-mutant astrocytoma/oligodendroglioma** from **IDH-wildtype glioblastoma** in the WHO CNS
tumor classification. The mutant enzyme produces the oncometabolite D-2-hydroxyglutarate, which
drives tumorigenesis. It's a much simpler mutational landscape than TB rifampicin resistance
(one codon vs. a 27-codon region), but the *data availability* story turned out to be the
opposite of straightforward — see below.

## A different data landscape than the rpoB/TB project

An earlier, separate project (`rpob_rif_resistance_analysis.py`, not included in this repo)
pulled 30 real, individually-submitted patient rpoB sequences straight from GenBank (there are
1,600+ such submissions for TB resistance surveillance). IDH1 has no equivalent: GenBank has
only **6** real `"IDH1 gene ... partial cds"` nucleotide submissions total, and they're mostly
non-glioma cell lines (HCT116, H460, PANC-1, Mia PaCa-2) rather than patient tumor samples —
confirmed by live NCBI search before writing any code.

That's because **somatic cancer mutation data doesn't live in bulk GenBank submissions** — it
lives in curated variant databases. This pipeline uses **NCBI ClinVar** instead, which has
richly-annotated, clinically-curated IDH1 variant records (299 missense variants total),
including real entries for all five classic codon-132 substitutions, each with genuine HGVS
notation, oncogenicity classification, and linked conditions (Astrocytoma IDH-mutant,
Oligodendroglioma, Glioma susceptibility 1, etc.).

**Hybrid design**: ClinVar is the primary, clinically-meaningful hotspot catalog; the pipeline
also runs the same rpoB-style alignment screen against the small set of real GenBank sequences
that do exist, as a secondary specimen check — honestly expected (and confirmed) to show
wild-type, since none of those submissions are glioma tumor samples.

## Verified reference and query details

- **Reference**: `NP_005887.2` (IDH1, 414 aa). Residue 132 confirmed to be **R** by direct
  sequence check — no clinical-vs-RefSeq numbering offset here (unlike the TB rpoB project),
  because IDH1 has a single stable, current annotation. Its linked mRNA, `NM_005896.4`, is the
  exact transcript ClinVar's HGVS `c.` notation uses, so ClinVar's `c.394`/`c.395` positions map
  directly onto the CDS fetched via `efetch(..., rettype="fasta_cds_na")` — confirmed by
  cross-checking `elink` (protein → nuccore).
- **ClinVar query**: `IDH1[gene] AND "missense variant"[molecular consequence]` (299 hits).
- **GenBank specimen query**: `IDH1[Gene] AND "Homo sapiens"[Organism] AND ("partial cds"[Title]
  OR "exon 4"[Title])` (6 hits at time of writing; live query, may vary on re-run).

## Pipeline (`idh1_glioma_mutation_analysis.py`)

1. **Fetch reference** — the RefSeq protein + CDS given by `--accession`, validated by
   translating the CDS and confirming it matches the fetched protein.
2. **Fetch ClinVar missense catalog** — `esearch` + `esummary` (`retmode="json"`, parsed with
   the stdlib `json` module — ClinVar's DocSum schema doesn't map cleanly onto Biopython's
   `Entrez.read()` XML parser) for up to `--retmax` variants (500 by default; 299 exist for IDH1
   as of this writing — the higher cap avoids truncating before reaching older, lower-UID
   records; an earlier run capped at 200 and missed 4 of the 5 known codon-132 variants for
   exactly this reason).
3. **Extract and verify the hotspot** — determine the reference amino acid at `--hotspot-codon`
   from the fetched protein itself (not assumed), filter ClinVar records whose `protein_change`
   matches that residue at that position, then for each one parse its HGVS `c.` nucleotide
   change, apply the substitution to the reference CDS in silico, translate the resulting codon,
   and confirm the result matches ClinVar's asserted amino-acid change (`Bio.Seq` mutation +
   translation, not just trusting the label).
4. **Build the broader missense landscape** — every parsed missense variant, for the position
   scatter plot.
5. **Screen real GenBank specimens** — same `Bio.Align.PairwiseAligner` local-alignment approach
   as the rpoB project (try both orientations, keep the better score), mapped onto the hotspot
   codon, checked against the ClinVar-derived hotspot set from step 3.
6. **Report + visualize.**

Fetched data is cached under `data/`; re-run with `--refresh` to force a live re-fetch instead
of reusing the cache.

## Requirements

```
pip install -r requirements.txt          # to run the pipeline
pip install -r requirements-dev.txt      # to also run the tests
```

Python 3.9+ (developed/tested on 3.12).

## Running it

```
python idh1_glioma_mutation_analysis.py
```

This defaults to IDH1 R132 in glioma. Every gene/codon-specific value can be overridden:

```
python idh1_glioma_mutation_analysis.py \
    --gene IDH1 \
    --accession NP_005887.2 \
    --hotspot-codon 132 \
    --retmax 500

python idh1_glioma_mutation_analysis.py --refresh   # ignore cache, re-fetch live from NCBI
```

Run `python idh1_glioma_mutation_analysis.py --help` for the full list of options
(`--clinvar-query` / `--genbank-query` to override the auto-built Entrez queries,
`--email` to identify yourself to NCBI instead of the script's default, `--data-dir` /
`--output-dir` to redirect where files are read/written).

## Running the tests

```
pip install -r requirements-dev.txt
pytest tests/
```

Tests cover the pure logic that doesn't require a live NCBI connection: protein-change
parsing, ClinVar classification/condition merging, and — the part that actually matters
scientifically — the in-silico cDNA-to-codon verification logic, including the mismatched-label
and out-of-range-cDNA edge cases.

## Directory structure

```
brain_cancer/
├── idh1_glioma_mutation_analysis.py
├── requirements.txt
├── requirements-dev.txt
├── LICENSE
├── tests/
│   └── test_idh1_analysis.py
├── data/
│   ├── reference_IDH1_cds.fasta
│   ├── reference_IDH1_protein.fasta
│   ├── idh1_clinvar_missense_variants.json
│   └── genbank_idh1_specimens.fasta
└── output/
    ├── idh1_clinvar_hotspot_variants.csv
    ├── idh1_clinvar_missense_landscape.csv
    ├── genbank_idh1_specimen_screen.csv
    ├── idh1_missense_position_plot.png
    └── idh1_hotspot_frequency.png
```

## Output files

### `output/idh1_clinvar_hotspot_variants.csv`
The five real, confirmed codon-132 substitutions, each in-silico-verified:

| Protein change | cDNA change | Classification | Submissions | Verified |
|---|---|---|---|---|
| R132C | c.394C>T | Pathogenic/Likely pathogenic; Oncogenic; Tier I - Strong | 15 | ✅ |
| R132H | c.395G>A | Pathogenic/Likely pathogenic; Oncogenic; Tier I - Strong | 14 | ✅ |
| R132G | c.394C>G | Oncogenic; Tier I - Strong | 6 | ✅ |
| R132S | c.394C>A | Pathogenic; Oncogenic; Tier II - Potential | 6 | ✅ |
| R132L | c.395G>T | Pathogenic; Oncogenic; Tier I - Strong | 3 | ✅ |

R132H — the classic glioma-defining mutation — carries the "Astrocytoma IDH-mutant" and
"Oligodendroglioma" condition tags directly from ClinVar. `submission_count` is the number of
independent ClinVar submitter records (`supporting_submissions.scv`) — a proxy for how often labs
have reported and classified the variant, **not** a measure of how common it is across tumor
samples (see Limitations).

### `output/idh1_clinvar_missense_landscape.csv`
All 299 fetched IDH1 missense variants: codon position, protein change, classification,
conditions, submission count, and whether the codon is the 132 hotspot.

### `output/genbank_idh1_specimen_screen.csv`
The 6 real GenBank IDH1 sequences, screened the same way as rpoB isolates. All 6 are wild-type
(`R`) at codon 132 where the region was covered — expected, since none are glioma tumor samples
(4 are non-glioma cell lines, 2 are general reference/partial-cds submissions). One record
(`AF197566.1`) didn't fully cover codon 132 in its aligned region and is correctly flagged
`covers_codon_132 = False` rather than being scored.

### `output/idh1_missense_position_plot.png`
Scatter of all 299 ClinVar missense variants by codon position vs. submission count, colored by
classification (red = pathogenic/oncogenic, blue = benign, gray = uncertain/not classified).
Codon 132 (circled) is the clear outlier, both in submission count and pathogenic/oncogenic
classification density.

### `output/idh1_hotspot_frequency.png`
Bar chart of the five codon-132 substitutions by ClinVar submission count. R132C and R132H
dominate.

## Limitations

- **`submission_count` is not tumor-sample mutation frequency.** It counts how many ClinVar
  submitters have reported/classified each variant — a proxy for clinical/literature attention,
  not how often it occurs across glioma patients. In real glioma cohorts, **R132H accounts for
  ~80-90% of IDH1 mutations**, far more dominant than this ClinVar-submission-count metric
  suggests. For true large-cohort somatic mutation frequency, use COSMIC, TCGA, or cBioPortal —
  none of which are simple `Entrez`-queryable the way GenBank/ClinVar are.
- The GenBank specimen screen has a very small, non-glioma sample (n=6) — a live query, so the
  exact set may differ on re-run — and exists mainly to demonstrate the alignment-based screening
  method on real deposited sequences, not to estimate prevalence.
- This is a research/educational demonstration, not a validated clinical diagnostic tool.

## License

MIT — see [LICENSE](LICENSE).

## Changelog

**v1.1**
- Added a CLI (`argparse`) — gene, accession, hotspot codon, ClinVar/GenBank queries, retmax,
  Entrez email, data/output directories, and `--refresh` are all now arguments instead of
  hardcoded module constants. Verified against the existing cached data that this produced
  byte-identical output to v1.0 for the default IDH1/R132 case.
- The hotspot codon's reference amino acid is now read from the fetched reference protein
  itself rather than assumed to be "R" — makes `--hotspot-codon`/`--gene` genuinely usable for
  a different gene, not just a label change.
- Added `requirements.txt` / `requirements-dev.txt` and a `LICENSE` (MIT).
- Added a `pytest` suite (`tests/`) covering the protein-change parser, ClinVar
  classification/condition merging, and — the part that carries the actual scientific claim —
  the in-silico cDNA-to-codon verification logic (correct call, mislabeled call, and
  out-of-range cDNA position).
- Added docstrings to all functions.
- Output filenames are now gene-prefixed (e.g. `genbank_idh1_specimen_screen.csv` instead of
  `genbank_specimen_screen.csv`) since they're no longer IDH1-only by construction.
- README run instructions genericized (no more machine-specific paths).

**v1.0**
- Initial IDH1 R132/glioma pipeline, as described in the accompanying report.
