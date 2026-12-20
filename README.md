# CUT&TAG Nextflow Pipeline

End-to-end pipeline: FASTQ → alignment → BAM → peak calling (SEACR **or** MACS2) → QC report.

---

## Quick start

```bash
# With Conda
nextflow run main.nf -profile conda

# With Singularity on an HPC cluster
nextflow run main.nf -profile slurm,singularity

# Switch peak caller at runtime
nextflow run main.nf -profile conda --peak_caller macs2 --macs2_broad true

# Resume a failed run
nextflow run main.nf -profile conda -resume
```

---

## Samplesheet columns

Every row is one **analysis unit** (the pipeline never merges libraries on its own).

| column       | required | description |
|--------------|----------|-------------|
| `sample`     | yes | antibody / condition (e.g. `Foxm1`, `Control`) |
| `rep`        | yes | replicate label; `sample_rep` must be unique (e.g. `rep1`, `rep12`) |
| `fastq_r1`, `fastq_r2` | yes | paths to the paired FASTQ files |
| `is_control` | yes (≥ 1 row `true`) | marks control libraries |
| `control`    | no  | `sample_rep` of the control to use for this row; if there is exactly one control it is used automatically, otherwise the column is required |

## Replicates, merging and duplicates are decisions of the user

* **Merging replicates or controls** (e.g. because of low depth) is a strategic choice, so it is not a pipeline feature: merge the FASTQ files beforehand and list the merged files as one row. See `examples/foxm1_paper/` for a documented case.
* **Duplicates are kept by default** (no Picard MarkDuplicates, MACS2 `--keep-dup all`). Set `--mark_dups true` or `--remove_dups true` only if you want a different protocol; the setting is printed at the start of every run.
* Each run writes `results/pipeline_info/run_params.json` with the full parameter set and command line, so the exact configuration can be cited.

## One caller per run

`--peak_caller macs2` or `--peak_caller seacr`; the whole run (peak calling, QC, motifs) uses only that caller.
Caller-specific options (`macs2_*` vs `seacr_*`, `peak_types`) are ignored by the other one. 

## Key parameters

| Parameter          | Default          | Description                                                  |
|--------------------|------------------|--------------------------------------------------------------|
| `--peak_caller`    | `seacr`          | `seacr` or `macs2`                                           |
| `--seacr_script`   | `SEACR_1.3.sh`   | Path to SEACR shell script                                   |
| `--seacr_norm`     | `non`            | `non` or `norm` (spike-in normalisation)                     |
| `--seacr_stringency` | `stringent`    | `stringent` or `relaxed`                                     |
| `--peak_types`     | `control,top0.01`| Comma-separated SEACR modes (ignored for MACS2)              |
| `--macs2_broad`    | `false`          | `true` for broad marks (H3K27me3, H3K9me3, …)                |
| `--macs2_genome`   | `mm`             | `hs`, `mm`, `ce`, `dm`, or numeric effective genome size     |
| `--macs2_qvalue`   | `0.05`           | MACS2 FDR threshold                                          |
| `--run_fastp`      | `true`           | Toggle fastp trimming                                        |
| `--remove_dups`    | `false`          | Remove duplicates (Picard)                                   |
| `--mark_dups`      | `false`          | Mark duplicates only (Picard)                                |
| `--spike_in_index` | `""`             | Bowtie2 index for spike-in alignment (empty = disabled)      |
| `--min_mapq`       | `10`             | Minimum MAPQ filter                                          |
| `--cores`          | `8`              | Threads per process                                          |

---

## Pipeline steps

```
FASTQ
  └─ [FASTP]                       optional, --run_fastp false to skip
       └─ BOWTIE2_ALIGN  ──────────────────────────────────────────┐
          [BOWTIE2_SPIKEIN]         optional, parallel             │
               └─ SORT_SAM                                         │
                  [MARK/REMOVE_DUPLICATES]  optional               │
                       └─ FILTER_SAM  (MAPQ + mapped pairs)        │
                            └─ SORT_BAM ───── BEDGRAPH             │
                                  │                                │
                        ┌─────────┴──────────┐                     │
                    SEACR_CALL           MACS2_CALL                │
                    (×peak_types)        (narrow or broad)         │
                        └─────────┬──────────┘                     │
                               PEAK_QC  ◄────  BAMs ───────────────┘
                           (peak_counts, widths,
                            reproducibility, FRiP,
                            qc_plots.pdf)
```

---

## Output structure

```
results/
├── fastp/                    QC JSON reports (if fastp enabled)
├── bowtie2_summary/          Alignment logs
├── spikein_summary/          Spike-in alignment logs (if enabled)
├── picard_summary/           Duplicate metrics (if enabled)
├── bam/                      Sorted, indexed BAMs
├── bedgraph/                 Fragment bedgraphs
├── peakCalling/
│   ├── SEACR/                *.stringent.bed / *.relaxed.bed
│   └── MACS2/                *.narrowPeak / *.broadPeak / *_summits.bed
├── QC/
│   ├── peak_counts.tsv
│   ├── peak_widths.tsv
│   ├── peak_reproducibility.tsv
│   ├── frip_scores.tsv
│   └── qc_plots.pdf          4-panel figure (peak N, width, reprod., FRiP)
└── pipeline_info/            Nextflow timeline, report, trace, DAG
```

---
