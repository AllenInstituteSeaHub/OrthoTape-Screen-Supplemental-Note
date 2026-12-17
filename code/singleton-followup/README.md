# OrthoTAPE singleton follow-up

Analysis of the singleton follow-up to the orthoTAPE pooled screen. The fifteen best candidate designs from the screen, plus the Tape-1 control (RTT9_PBS13), were each made as a separate cell line with its own 10-bp TAPE barcode and 3-bp insert barcode. Each read is an amplicon of one sample's TAPE. The pipeline finds the TAPE in every read, works out which monomers were edited, and computes editing, non-sequential editing and corruption rates for each design. The data are 64 samples: 16 designs, with and without dox, two biological replicates each.

## Running the pipeline

The pipeline is a [Snakemake](https://snakemake.readthedocs.io) workflow (`Snakefile`). Each notebook in `workflow/` is one rule. Run it from `code/singleton-followup/`:

```bash
snakemake --cores all -n                  # dry run: list the steps that would run, and why
snakemake --cores all                     # run the pipeline
snakemake --cores all --forcerun <rule>   # rerun a step and everything after it, e.g. parse_tapes_and_edits
```

Snakemake works out the order from the files each notebook reads and writes, and reruns only the steps whose inputs (including the notebook itself) have changed. Rule names are the notebook names with `_` in place of `-`.

Each rule runs its notebook with `code/singleton-followup/` (this folder) as the working directory, because notebook paths are relative to it. The notebooks in `workflow/` are not modified. Each run writes:

- the executed notebook, as HTML, to `../../scratch/singleton-followup/notebooks/<notebook>.html`. If a cell fails, the partly run notebook is saved as `<notebook>.failed.html` instead.
- the log to `../../scratch/singleton-followup/logs/<notebook>.log`.
- the run time and peak memory to `../../scratch/singleton-followup/logs/benchmarks/<notebook>.tsv`.

All outputs are written under `OUTPUT_DIR` (`../../scratch/singleton-followup`): tables in `data/` and figures in `plots/`. Each figure is saved as `.svg`, `.png` (300 DPI) and `.html`. Every notebook except `prepare-samplesheet` sets `OUTPUT_DIR` in the setup cell after its imports, and the `Snakefile` sets it at the top. The notebooks read each other's outputs, so all of these must use the same value. It is a different folder from the orthoTAPE screen's (`../../scratch`), because the two pipelines write files with the same names.

The two parsing steps (`parse-tapes-and-edits` and `quantify-tape-corruption`) take every core given to Snakemake and parse one sample per core, so nothing runs beside them.

Requirements: `snakemake` and the Python packages in `environment/Dockerfile` (they include `nbclient`, `nbconvert` and `ipykernel`, which run the notebooks). The 64 FASTQs total about 3 GB (0.29–2.65 million reads per sample).

## Inputs

| File | Contents |
|---|---|
| `../../data/singleton-fastqs/*.fastq.gz` | Raw reads, one FASTQ per sample. The folder holds the whole sequencing run; only the 64 samples in `config/samples.csv` are used. |
| `config/orthoTAPE_input_samplesheet.csv` | One row per sample: `sample`, `condition` (dox / no-dox), and the sample's TAPE: `key`, `tape_bc` (the 10-bp TAPE barcode), `monomer` and the expected `edit_bc` |
| `config/orthoTAPE_singleton_designs.csv` | One row per singleton: its plasmid, the design name from the screen, `key`, `tape_bc` and `monomer` |

## How the notebooks fit together

![Pipeline DAG: each box is a notebook, and each arrow means one notebook reads a file the other writes](dag.png)

`all` is the target that collects the final notebooks. To redraw the graph after changing the `Snakefile` (needs Graphviz):

```bash
snakemake --cores 1 --rulegraph | dot -Tpng -Gdpi=150 > dag.png
```

## Pipeline notebooks

Notebooks are listed in the order they run. Tables are written to `../../scratch/singleton-followup/data/` and figures to `../../scratch/singleton-followup/plots/`.

### Processing

1. **`prepare-samplesheet`** finds each sample's FASTQ in `../../data/singleton-fastqs/` by matching the sample name to the file name, and adds it as a `path` column.
   - Writes `config/samples.csv`, the sample sheet used by all later steps.

2. **`parse-tapes-and-edits`** builds one regular expression per sample from its TAPE: the TAPE barcode (up to 1 mismatch), then the key, then repeated monomers (up to 1 mismatch each). After each monomer it expects either an edit (3-bp insert barcode + key) or no edit, followed by the next monomer or the first 11 bp of it. Every read is searched on both strands. For each TAPE found, it records the insert barcode at each monomer position (empty if unedited), the number of monomers, and whether the first monomer is edited.
   - `all_tape_records.csv` / `.pkl`: one row per parsed TAPE.
   - `tape_parsing_stats.csv` / `.pkl`: reads with and without a TAPE in each sample.

3. **`quantify-tape-corruption`** parses every read again with a second parser built to detect corruption. Instead of one regular expression for the whole TAPE, it finds the anchor (TAPE barcode + key) and then walks along the array one monomer at a time. It records, for each position, whether the monomer matched closely (up to 1 mismatch), only with a looser match that allows an indel ("fuzzy"), or as the final partial monomer, and whether an edit followed. The array should end at the downstream flank (`CCCGGATCCGATTTA`). Each read is classified as **clean** (no edits), **edited**, or **corrupted**: the walk broke on sequence that isn't a monomer or edit (classified as scaffold insertion, junction indel, monomer destruction or array contraction), or an edit carries a mutated key. The **corruption rate** of a sample is the fraction of reads with a TAPE anchor that are corrupted. The notebook ends with a comparison of the editing rates from the two parsers and a look at example corrupted reads; neither is saved.
   - `all-read-corruption-stats.pkl`: one row per read, with its classification and the per-monomer walk. No later notebook reads it.
   - `corruption_summary.csv`: read counts per class, corruption rate and editing rate for each sample.

### Summaries and figures

4. **`calculate-tape-stats`** summarizes parsing and editing for each sample.
   1. *Parsing statistics*: reads with a TAPE in each sample, as counts and as a percentage.
   2. *Editing statistics*: editing at the first monomer, counting any insert barcode and counting only the design's expected one; the expected-barcode editing rate at monomers 1–3; and the fraction of TAPEs with a **non-sequential** edit (an edited monomer that follows an unedited one) against the editing rate, in `dox`.
   - `editing_per_monomer.csv`: expected-barcode editing rate at monomers 1–3 for each sample.
   - Figures: `reads_with_tapes`, `perc_reads_with_tapes`, `total_perc_editing`, `expected_perc_editing`, `expected_perc_editing_per_monomer` and `perc_nonsequential_editing`.

5. **`supplemental-note-figures`** makes the figures for the singleton section of the supplemental note. The Tape-1 control is shown as `Tape-1-Control-RTT9-PBS13`, and it and two DeepPrime designs are highlighted. All figures are for `dox` and average the two replicates.
   1. *Editing at each monomer*: expected-barcode editing rate at monomers 1–3 for each design.
   2. *Editing against non-sequential editing*: the fraction of TAPEs edited at the first monomer (any insert barcode) against the fraction with a non-sequential edit.
   3. *Editing against corruption*: editing at the first monomer against the corruption rate in `dox` minus the rate in `no-dox`, which removes background corruption (for example from PCR or sequencing).
   - `singleton_summary.csv`: per sample, the fraction edited at the first monomer, the non-sequential fraction, the number of parsed TAPEs and the corruption rate.
   - `singleton_summary_with_editing_per_monomer.csv`: the same, plus the expected-barcode editing rate at monomers 2 and 3.
   - Figures: `supp_dox_perc_editing_per_monomer`, `supp_perc_nonsequential_editing` and `supp_perc_editing_vs_corruption`.
