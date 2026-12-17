# OrthoTape pooled screen code

Analysis of the orthoTape pooled screen. Each read carries a Tape (a barcoded recording site made of repeated monomers). The pipeline finds the Tape in every read, works out which monomers were edited, and computes editing and corruption rates for every Tape barcode and design in the library. The data are 8 samples: day 6 and day 13, with and without dox, two biological replicates each.

**Authors:**
- Florence Abadie ([off-target analysis](library/offtarget-analysis), and [plasmid library characterization](library/plasmid-library))
- Molly Gasperini ([library design](library/library-design))
- Will Hannon ([transfected library analysis](workflow))

## Organization

```
code/orthtotape-screen/
├── Snakefile                 # the pipeline: one rule per notebook in workflow/
├── dag.png                   # the pipeline graph, drawn from the Snakefile
├── config/                   # sample sheet, library design sheet, notes
├── scripts/run_notebook.py   # runs one notebook and saves it as HTML; called by every rule
├── workflow/                 # the pipeline notebooks, run on the sequenced transfected library
├── library/                  # how the library was designed and checked, before the screen
│   ├── library-design/       # designing the pegRNA / Tape library
│   ├── offtarget-analysis/   # predicted off-targets of the pegRNA spacers
│   └── plasmid-library/      # evenness of the cloned plasmid library
└── results/                  # the figures and table for the supplemental note
    ├── data/
    └── plots/
```

`config/` holds the two files the pipeline reads (`samplesheet.csv` and `20251017_orthoTape_lib_cleaned.csv`), the library sheet `library-sanity-checks` writes from them (`processed-orthotape-mothersheet.csv`), and `Top-Hits-Notes.csv`, hand-written notes on the leading designs that no code reads.

`workflow/` and the `Snakefile` are the analysis of the pooled screen, described in the rest of this file. Everything in `library/` came before it: it designed the library and checked the plasmid pool, and it is not part of the Snakemake pipeline. Those scripts were run by hand on their authors' own machines, so their paths point at local or cloud-drive folders and need editing to run again; the input and output files they refer to are kept beside them.

- **`library/library-design/`** — `20250422_newmonomerlibdesign.R` builds the pegRNA library in R: it reads the candidate spacers, the HEK3 playground designs and the Choi EDF3 monomers from the `.xlsx` files beside it, pairs monomers into 3-monomer Tapes, assigns the 10-nt Tape barcodes, and writes the full oligo for each design. Its output, cleaned up, is `config/20251017_orthoTape_lib_cleaned.csv`, the design sheet the pipeline reads.
- **`library/offtarget-analysis/`** — `051225_orthoTAPE_off_target_predictions.R` summarizes [CRISPRoff](https://rth.dk/resources/crispr/crisproff/) predictions for the library's spacers, which were run in batches of 100 through the web server. For each spacer it counts the off-targets called CRITICAL, MAJOR or MODERATE, and the off-targets overlapping genes. The summary it produced is `library/library-design/20250521_gRNA_summary.csv`, which the design script reads back in.
- **`library/plasmid-library/`** — `check-library-eveness.html` is an executed notebook asking how even the cloned plasmid library is after 13 cycles of PCR. It counts Tape barcodes in a single amplicon FASTQ, error-corrects them against the designed barcodes, and reports the skew (90th / 10th percentile), the share of reads in the top 10% of the library, and the barcodes with no reads. Its barcode table is `library_barcode_counts.csv`.

## Running the pipeline

The pipeline is a [Snakemake](https://snakemake.readthedocs.io) workflow (`Snakefile`). Each notebook in `workflow/` is one rule. Run it from `code/orthtotape-screen/`:

```bash
snakemake --cores all -n                  # dry run: list the steps that would run, and why
snakemake --cores all                     # run the pipeline
snakemake --cores all --forcerun <rule>   # rerun a step and everything after it, e.g. parse_tapes_and_edits
```

Snakemake works out the order from the files each notebook reads and writes, and reruns only the steps whose inputs (including the notebook itself) have changed. Rule names are the notebook names with `_` in place of `-`.

Each rule runs its notebook with `code/orthtotape-screen/` (this folder) as the working directory, because notebook paths are relative to it. The notebooks in `workflow/` are not modified. Each run writes:

- the executed notebook, as HTML, to `../../scratch/notebooks/<notebook>.html`. If a cell fails, the partly run notebook is saved as `<notebook>.failed.html` instead.
- the log to `../../scratch/logs/<notebook>.log`.
- the run time and peak memory to `../../scratch/logs/benchmarks/<notebook>.tsv`.

All outputs are written under `OUTPUT_DIR` (`../../scratch`): tables in `data/` and figures in `plots/`. Each figure is saved as `.svg`, `.png` (300 DPI) and `.html`. Every notebook sets `OUTPUT_DIR` in the setup cell after its imports, and the `Snakefile` sets it at the top. The notebooks read each other's outputs, so all of these must use the same value. The one exception is `supplemental-note-figures`, whose figures and summary table go to `results/` in this folder and are kept in the repository.

The four processing steps (`split-runs-parallel` to `calculate-edit-based-corruption`) take every core given to Snakemake, so nothing runs beside them. Once they finish, the two summary notebooks run in parallel.

Requirements: `snakemake`, `seqkit`, and the Python packages in `environment/Dockerfile` (they include `nbclient`, `nbconvert` and `ipykernel`, which run the notebooks). The full data set (about 307M reads) needs about 165 GB of RAM and 120 GB of disk, and takes about 1.5 hours on 64 cores. Most of that time is in `parse-tapes-and-edits` (about 45 min) and `calculate-editing-rates` (about 20 min).

## Inputs

| File | Contents |
|---|---|
| `../../data/fastqs/*.fastq.gz` | Raw reads, one FASTQ per sample |
| `config/samplesheet.csv` | One row per sample: `sample`, `condition` (dox / no dox), `day` (D6 / D13), `replicate` and the FASTQ `path` |
| `config/20251017_orthoTape_lib_cleaned.csv` | Library design: one row per Tape barcode, with its design, pegRNA, key, monomer and edit barcode |

## How the notebooks fit together

![Pipeline DAG: each box is a notebook, and each arrow means one notebook reads a file the other writes](dag.png)

`all` is the target that collects the final notebooks. To redraw the graph after changing the `Snakefile` (needs Graphviz):

```bash
snakemake --cores 1 --rulegraph | dot -Tpng -Gdpi=150 > dag.png
```

## Pipeline notebooks

Notebooks are listed in the order they run. Unless noted otherwise, tables are written to `../../scratch/data/` and figures to `../../scratch/plots/`.

### Processing

1. **`library-sanity-checks`** checks the library design sheet before parsing. It confirms that each pegRNA spacer is in its oligo, that every Tape starts with its key, and that the PBS and RTT sequences are where they should be. Rows without a key are dropped, because they can't be parsed. In three designs (`48_EDF3_ChoiStructure`, `48_EDF3_OurStructure` and `NTC.real`) the RTT includes the 3-nt key; the notebook reports these as expected exceptions.
   - Writes `config/processed-orthotape-mothersheet.csv`, the library sheet used by all later steps.

2. **`split-runs-parallel`** splits each sample's FASTQ into 20 chunks with `seqkit split2`, so the parser can run on them in parallel.
   - Writes `data/fastqs/<sample>/*.part_NNN.fastq.gz`.

3. **`parse-tapes-and-edits`** builds one regular expression per Tape design from the library sheet and tests it on the designed oligos. It then searches every read, on both strands, for a Tape. For each Tape found, it records the Tape barcode, the edit barcode found at each monomer position, and the Tape length. Each record is joined to its design in the library sheet. The edit at each monomer is classified as expected, unexpected or none.
   - `TAPE_lens.csv`: designed length of each Tape.
   - `tape_parsing_stats.csv`: reads with and without a Tape in each sample.
   - `all_tape_records.csv`: one row per parsed Tape, with its design information.
   - `annotated_all_tape_records.csv`: the same, plus the per-monomer classification. No later notebook reads it.
   - `per_barcode_summary.csv`: per-monomer counts and expected-edit rates for each Tape barcode in each sample, from the parser's own edit classification. No later notebook reads it.

4. **`calculate-editing-rates`** scores the first three monomers of every Tape record. Monomer *n* counts as edited if it carries the design's expected edit barcode. A record is flagged as **invalid** if any monomer carries a barcode other than the expected one, and as **non-sequential** if an edited monomer follows an unedited one. It then averages these per Tape barcode in each sample.
   - `parsed_all_tape_records.csv`: per-read records with these flags.
   - `editing_rates_by_monomer.csv`: read count, editing rate at monomers 1–3, and invalid and non-sequential rates for each Tape barcode in each sample.

5. **`calculate-edit-based-corruption`** adds corruption rates. A Tape is **corrupt** if it is shorter than its designed length, or if its extra length is not a whole number of insertions (key + edit barcode). **Insertion-based corruption** counts only Tapes that are longer than designed with a length that isn't a whole number of insertions, so it ignores monomer deletions. Corruption caused by editing is estimated as the corruption rate in `dox` minus the rate in `no dox`, for the same Tape barcode, day and replicate. These are the main output tables:
   - `editing_rate_with_corruption.csv`: `dox` samples, per Tape barcode and replicate, with editing and corruption rates and the dox − no dox difference.
   - `editing_rate_with_corruption_dox_and_no_dox.csv`: the same for both conditions.
   - `editing_rate_replicate_average_with_corruption.csv`: mean and standard deviation across the two replicates, per Tape barcode.
   - `editing_rate_tape_barcode_average_with_corruption.csv`: averages across the Tape barcodes of each design.

### Summaries and figures

6. **`analyze-orthotape-library`** summarizes the screen across the whole library, in six sections:
   1. *Library coverage.* The fraction of reads with a parsed Tape in each sample, the distribution of reads per Tape barcode (used to choose a minimum-count cutoff), library skew (90th / 10th percentile of barcode counts) and the barcodes that were never seen. The representation statistics and histograms use only the designs in the supplemental note (`NTC.real`, `design1`, `design3`, `design6` and the control).
   2. *Editing rates.* Per-design summaries of the editing rate, and an interactive plot of editing rate against read count at monomers 1–3 for every Tape barcode in every sample.
   3. *Invalid and non-sequential editing*, each plotted against the editing rate at monomer 1.
   4. *Reproducibility.* Editing at monomer 1 compared between the Tape barcodes of the same design within each sample, and editing at monomers 1–3 compared between biological replicates for each condition and day.
   5. *HEK3 playground.* How RTT and PBS length change the editing rate of the HEK3-spacer designs (replicate-averaged, `dox`, barcodes with a mean count of at least 200), and a ranking of the RTT/PBS designs by editing at monomer 1.
   6. *Candidate designs.* Designs whose replicate-averaged editing beats the RTT9_PBS13 HEK3 control at all three monomers on day 6 or day 13, with invalid and non-sequential rates below 1%. Only Tape barcodes with a mean count above 1,000 are used, and the HEK3 playground, NTC and structural designs are excluded. The hit list is shown in the notebook and not saved.
   - Tables: `per_design_summary_stats.csv`, `annotated_summarized_sequential_edits.csv`, `original-orthoTAPE-HEK3-playground.csv` (per RTT/PBS summary) and `hek3-playground-monomer1-by-barcode.csv` (the barcode-level data behind the ranking).
   - Figures: `parsing-stats`, `log-histogram-of-tape-barcodes`, `barcode-count-all-runs`, `editing_rate_by_monomers`, `nonsequential_editing_rate`, `invalid_editing_rate`, `barcode_correlation`, `biological_replicate_correlation`, `RTT_v_PBS_lineplot`, `RTT_v_PBS_heatmap` and `hek3_playground_monomer1_ranked_bars`.

7. **`supplemental-note-figures`** makes the figures for the orthoTape supplemental note, with the three Tape barcodes of the RTT9_PBS13 HEK3 control drawn as black stars in every figure. Only the designs in the note are shown (`NTC.real`, `design1`, `design3`, `design6` and the control). Rates are averaged across the two biological replicates, keeping barcodes with a mean count of at least 50.
   1. *Editing*, on day 13: editing at monomer 1 against read count, and against non-sequential and invalid editing (`dox`).
   2. *Corruption*: whether editing causes corruption. It plots the dox − no dox corruption difference (barcodes with a count of at least 250 in both conditions) against editing at monomer 1, on day 13 in replicate 1.
   - Unlike the notebooks above, this one writes to `results/` rather than `OUTPUT_DIR`, because its outputs are kept in the repository.
   - Figures (`results/plots/`): `editing_rates_v_counts`, `nonsequential_editing_rate_v_editing_rate`, `invalid_editing_rate_v_editing_rate` and `corruption_delta_v_editing_rate`.
   - Table (`results/data/`): `tape_barcode_editing_corruption_summary.csv`, the mean and standard deviation across replicates of the editing and corruption rates of each Tape barcode, in the `dox` samples.
