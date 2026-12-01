# ResScan v.1.3.0

A comprehensive pipeline for identifying antimicrobial resistance (AMR) genes and variants from metagenomic sequencing data.

**ResScan** is a robust and user-friendly pipeline designed to process raw sequencing reads and provide a detailed, normalised report of AMR content. It leverages the CARD database and uses a dual-analysis approach:

1.  **HomScan:** Detects the presence and abundance of AMR genes based on homology.
2.  **VarScan:** Detects known resistance-conferring mutations (e.g., SNPs) in target genes.

The pipeline normalises results against universal single-copy genes (USCGs) and produces summary tables and rich, interactive HTML visualisations for data exploration.

> **New to ResScan? Start with the tutorial.** A hands-on, step-by-step walkthrough — from raw reads through QC and host removal to a finished before/after analysis on real ICU sink-drain data — is available at **[hsgweon.github.io/resscan-tutorial](https://hsgweon.github.io/resscan-tutorial)**.

## Features

-   **Dual Detection:** Simultaneously screens for both AMR gene presence (homology) and known resistance variants.
-   **Flexible Database Management:** Decouples the CARD database from the software, allowing users to easily download and build the latest version of the database. The SCG database is pre-packaged for convenience.
-   **Robust Normalisation:** Normalises AMR gene abundance using a suite of metrics (RPK, RPKG, RPKPC, FPK, etc.) for well-informed, multi-level sample comparisons.
-   **Advanced Ambiguity Resolution:** Reads that match several references are kept as an explicit group, so their abundance is never lost or double counted. A **Maximum A Posteriori (MAP)** iterative algorithm then apportions each group among its candidate genes using the evidence from uniquely matching reads, and reports the share given to each candidate.
-   **Prior-Guided Analysis:** Allows the incorporation of external knowledge (e.g., clinical prevalence data) via a user-provided priors file to guide the MAP apportioning where unique evidence is sparse.
-   **Interactive Visualisations:** Automatically generates a sample overview page linking detailed HTML reports for each AMR gene family, showing read coverage, depth, identity, and uniqueness, and the reads that confirm each resistance mutation.
-   **Safe & Smart Reruns:** Protects against accidental overwrites and allows for efficient re-analysis by skipping the time-consuming mapping step.
-   **Batch Processing:** Includes Nextflow-based parallel execution capabilities to process multiple samples simultaneously via a simple samplesheet.
-   **Result Aggregation:** Provides automated tools to pivot results from multiple samples into wide-format, zero-filled tables for downstream statistical analysis.
-   **Easy Installation:** Packaged for simple installation into a Conda environment.

## Requirements

**Operating system:** Linux or macOS (the pipeline shells out to command-line aligners; on Windows use WSL2).

**Software** (installed automatically by the Conda environment):
-   Python ≥ 3.10
-   BWA — AMR read mapping
-   DIAMOND — single-copy-gene mapping
-   Samtools
-   pandas, numpy
-   Nextflow ≥ 26.0 — required only for `resscan_batch` (needs Java 11+)

**Hardware and resources.** ResScan's own databases are small — the prepared CARD reference and the packaged 35-gene SCG database are sub-gigabyte — so the core mapping steps (BWA, DIAMOND) are modest in memory, typically a few GB. The largest disk consumer is the per-sample intermediate SAM/BAM files written under the Nextflow `work/` directory; these scale with sequencing depth and can be reclaimed after a run with `--cleanup` (see Post-Run Housekeeping). Runtime scales with the number of reads per sample and the threads allocated (`-t` / `--threads`); the batch wrapper additionally parallelises across samples (`--parallel`). Note that upstream host-read removal (not part of ResScan) is usually the most resource-intensive step — a human `bowtie2` index alone needs several GB of RAM and disk.

## Installation

Installation is handled via Conda to ensure all dependencies are managed correctly.

**Prerequisites:**
*   You must have `mamba` (recommended) or `conda` installed. Mamba is significantly faster at solving environments and is available via [Miniforge](https://github.com/conda-forge/miniforge). If you only have `conda`, replace `mamba` with `conda` in the commands below.
*   You must have `git` installed to clone the repository.

Follow these three steps:

**1. Clone the Repository**: First, clone this repository to your local machine.

```bash
git clone https://github.com/hsgweon/resscan.git
cd resscan
```

**2. Create the Environment**: Use the provided `environment.yml` file to create a self-contained environment with all necessary software (BWA, Diamond, Samtools, etc.). This command also uses `pip` to install the `resscan` scripts.

```bash
mamba env create -f environment.yml
```

> **macOS (Apple Silicon / M-series):** the solve above can fail with `Could not solve for environment specs` ("no viable options"), because some dependencies (e.g. `bwa`, `diamond`) have no native `osx-arm64` conda build. Build the environment as Intel (`osx-64`) instead — the packages run transparently under Rosetta 2:
>
> ```bash
> softwareupdate --install-rosetta --agree-to-license   # one-time, if Rosetta 2 is not already installed
> CONDA_SUBDIR=osx-64 mamba env create -f environment.yml
> mamba activate resscan-env
> conda config --env --set subdir osx-64                # pin so later installs into this env stay osx-64
> ```
>
> (Linux and Intel Macs use the standard command above.)

**3. Activate the Environment**: Activate the newly created environment. You must do this every time you want to use the pipeline.

```bash
mamba activate resscan-env
```

## Database Preparation

Before running the pipeline, you must download the CARD database and prepare it using the included `resscan_build_db` tool.

**1. Download CARD Data**: Download the "Broadstreet" dataset from the [CARD Website](https://card.mcmaster.ca/).

```bash
# Example for CARD v4.0.2
wget https://card.mcmaster.ca/download/0/broadstreet-v4.0.2.tar.bz2
mkdir -p CARD_raw_v4.0.2
tar -xvjf broadstreet-v4.0.2.tar.bz2 -C CARD_raw_v4.0.2
```

**2. Build the ResScan Database**: Run the builder script, pointing it to the folder where you extracted the files.

```bash
resscan_build_db -i CARD_raw_v4.0.2 -d resscan_CARD_v4.0.2
```

This will create a new directory `resscan_CARD_v4.0.2` containing the formatted FASTA and metadata files required by the pipeline.


**3. Audit Ignored Sequences**: The build process automatically filters CARD references that cannot be parsed or contain unsupported mutation types. By default, the tool produces three audit files in the output directory:

- `resscan_DB_CARD_metadata_ignored_non_variant.txt`: Details on failed homolog/knockout models.
- `resscan_DB_CARD_metadata_ignored_variant.txt`: Log of failed snps.txt entries.
- `ignored_sequences_report.html`: Interactive HTML report summarising exclusion.

**Entries whose reference disagrees with the stated mutation are ignored.** For every substitution listed in CARD's `snps.txt`, the builder checks that the reference sequence carries the stated wild-type residue (or base, for rRNA) at the stated position before introducing the change. If it does not, the entry is left out and the reason is recorded in `resscan_DB_CARD_metadata_ignored_variant.txt`. This includes entries where the reference already carries the *mutant* state, reported as "Reference already carries the mutant residue" (or "base"). Such an entry would otherwise match ordinary reads from the reference organism and report them as resistance mutations. ResScan does not attempt to correct or re-number these entries; they are simply not used. With CARD v4.0.2 this affects 37 rows of `snps.txt`.

## Optional: Metadata Curation

Gene family names in the raw database can be curated using `resscan_curate_metadata`.

Because ResScan utilises a hierarchical classification system, certain gene families with complex or non-standardised labeling—most notably the OXA beta-lactamases—can present challenges during assignment. The inherent complexity of these labels can result in a significant number of OXA-associated reads remaining unassigned to a specific family.

To improve taxonomic resolution and reporting accuracy, a level of manual metadata curation is highly recommended. This is particularly critical for the OXA gene family until such time as it undergoes formal reclassification within the underlying reference databases.

### 1. Create a Rules File (CSV)
Create a comma-separated file (e.g., an example file `curation_rules.csv`, is in scripts directory) defining renaming rules.

```csv
# Name_Substring,New_Family_Name
OXA-48,OXA-48-like Carbapenemase
OXA,Other OXA Beta-lactamase
NDM,NDM Metallo-beta-lactamase
```

### 2. Run the Curation Tool
```bash
# Backup metadata file just in case!
cp resscan_CARD_v4.0.2/resscan_DB_CARD_NR_metadata.txt resscan_CARD_v4.0.2/resscan_DB_CARD_NR_metadata.txt.backup

resscan_curate_metadata \
    -m resscan_CARD_v4.0.2/resscan_DB_CARD_NR_metadata.txt \
    -r scripts/curation_rules.csv
```

## Input Requirements

ResScan quantifies AMR genes from sequencing reads; it does **not** perform read QC or host-read removal itself. Prepare your reads before running:

1. **Quality control** — remove adapters and low-quality bases (e.g. `fastp` or `Trimmomatic`).
2. **Host-read removal** — for clinical or host-associated samples, remove host (e.g. human) reads by mapping against the host genome with `bowtie2` or `bwa` and discarding mapped reads.

Both steps can be done in a single pass with [`vanish`](https://github.com/hsgweon/vanish), which performs read QC and host-read removal together.

**On host DNA and the per-cell metric.** Copies per cell is the ratio of AMR read density to the density of bacterial single-copy marker genes. Host DNA contributes almost nothing to either term, which is what makes the per-cell metric robust to *variable host contamination* across samples, unlike relative metrics such as RPKM. The robustness has a limit, however. Several marker genes (ribosomal proteins, tRNA synthetases) have distant human homologues, and a small number of human reads are counted as marker reads: about 40 per million read pairs when sequenced human reads (NA12878) were added to six sink-drain metagenomes. In that experiment the per-cell estimate fell by 0.5% when half of the reads were human, by 4% at 90% human reads and by 25% at 99% human reads (9 to 31% across the six samples), and removing the human reads with `vanish` beforehand restored it completely (to within 0.1%). The AMR read counts themselves were unaffected. **Remove host reads before running ResScan whenever host DNA makes up a large share of the sample** (clinical swabs, tissue, low-biomass samples); for samples with a modest host fraction the effect is negligible. Host-read removal also reduces compute time and is frequently required for data-governance reasons when human reads are present.

## Quick Start

To check your installation, a small test dataset (four paired-end libraries, 852 KB in total) is bundled in `test_data/`. Run it from the repository root, using the correct path to the CARD database you built:

```bash
resscan -i test_data/fastq/SRR10842857_1.fastq.gz,test_data/fastq/SRR10842857_2.fastq.gz \
        -o test_run \
        -t 16 \
        --card resscan_CARD_v4.0.2
```

This creates a directory named `test_run` containing all the results; the HomScan report should contain 90 rows, and VarScan 4 mutation-conferred determinants. Open `test_run/test_run_index.html` in a browser to explore the results.

`test_data/samplesheet.csv` additionally demonstrates each supported input layout — paired-end, single-end, and either of those split across multiple sequencing runs — and can be run in one go with `resscan_batch`:

```bash
resscan_batch --samplesheet test_data/samplesheet.csv \
              --card resscan_CARD_v4.0.2 \
              --out test_batch_results --parallel 2 --threads 8
```

See [`test_data/README.md`](test_data/README.md) for what the dataset contains and what to expect. Note that AMR reads in it are deliberately over-represented, so the abundances it reports are not biologically meaningful.

**Input format.** `-i` uses commas to separate mates within a run and semicolons to separate multiple sequencing runs from the same sample. ResScan derives the fragment count from the mate structure automatically.

Whitespace around the separators is ignored, so entries may be spaced out for readability:
`sampleA, r1.fq.gz, r2.fq.gz ; r3.fq.gz, r4.fq.gz` is read exactly as the unspaced form, in both `-i` and samplesheets. Input files are also checked before analysis begins, so a mistyped path is reported immediately rather than when the aligner reaches it.

A run therefore has **one file (single-end) or two (paired-end)** — there is no third mate. Listing more than two files in a single comma-separated group is rejected before any analysis starts, because ResScan cannot tell from the reads alone that the count is wrong: it would take it at face value and derive the wrong number of fragments, silently distorting every fragment-normalised metric. The commonest cause is a sample sequenced across several lanes or flowcells whose files were joined with `,` instead of `;`, and the error names the files and prints the corrected command:

```
Error: run 1 lists 4 files. A sequencing run has one mate (single-end) or
two (paired-end); there is no third mate.

These look like 2 separate sequencing runs of the same sample, which must
be separated by ';' rather than ','.
Try instead:
  -i 'S_L5_1.fq.gz,S_L5_2.fq.gz;S_L7_1.fq.gz,S_L7_2.fq.gz'
```

Single-end:
```bash
resscan -i sample.fastq.gz -o sample -t 16 --card resscan_CARD_v4.0.2
```

Paired-end (one run):
```bash
resscan -i sample_R1.fastq.gz,sample_R2.fastq.gz \
        -o sample \
        -t 16 \
        --card resscan_CARD_v4.0.2
```

Paired-end (multiple runs — mates within each run separated by commas, runs separated by semicolons):
```bash
resscan -i "run1_R1.fastq.gz,run1_R2.fastq.gz;run2_R1.fastq.gz,run2_R2.fastq.gz" \
        -o sample \
        -t 16 \
        --card resscan_CARD_v4.0.2
```

All runs must have the same number of mates; ResScan will exit with an error if they differ.

## Pipeline Workflow

The `resscan` command executes a series of scripts in a coordinated workflow:

1.  ***Mapping & QC (BWA & Diamond)***: Reads are mapped against CARD (BWA) and Universal Single-Copy Genes (DIAMOND). Reads are mapped to CARD twice: with BWA's default settings for VarScan, and end to end for HomScan (`--homscan-clip-penalty`, see Analysis Parameters), where a read is clipped only if it runs off the end of a reference sequence.
2.  ***Normalisation Scaffolding (scgscan_*)***: USCG abundance is used to calculate average coverage for per-cell normalisation.
3.  ***VarScan (varscan_*)***: Processes BWA alignments to identify point mutations (SNPs) for rRNA and protein models. Requires all specified mutations for a model to be present on a single read. Every alignment of a read is examined, not only the one the aligner happens to report as primary, and each read is counted once, for the entry it supports best (highest alignment score, then the most mutations confirmed, then identity). The pipeline applies a strict confirmation step:
    -   **Point Mutations Only:** Currently, VarScan detects single nucleotide polymorphisms (SNPs) for rRNA models and amino acid substitutions for protein models. **Frameshifts, deletions, and insertions are not yet implemented.**
    -   **Multi-Mutation Requirement:** If a resistance model defined by CARD requires multiple mutations (e.g., "Mutation A AND Mutation B"), VarScan requires *all* specified mutations to be present on a **single read**. If a read covers Mutation A but ends before reaching Mutation B, it is not counted. *Note: Using short-read data, this requirement is not always achievable if mutations are distant.*
    -   Confirmed variant hits are tabulated, normalised, and visualisations are generated showing the alignment and specific mutation sites.
4.  ***HomScan (homscan_*)***: The BWA alignments are processed again, this time to identify any read that maps to a homology-type AMR gene above a specified identity cutoff.
    -   **Tabulation, Normalisation & MAP Resolution:** All passing hits are aggregated. This step produces two reports: a `_homscan_detailed.tsv` showing each distinct ambiguous mapping pattern explicitly, and a `_homscan.tsv` where the MAP solver has been applied. The MAP solver uses an iterative algorithm to distribute the abundance from ambiguous reads among candidate genes based on the evidence from uniquely mapped reads and optional user-provided priors. The result is reported as `Top_ARO` and `Allocation_Proportions` columns directly in `_homscan.tsv`.
5.  ***Consolidation***: The final summary tables from all steps are copied from the temporary directory into the main output directory for easy access.
6.  ***Sample overview***: `[prefix]_index.html` is written, listing every result and linking the per-family HTML reports (see [HTML Reports](#html-reports)).

### Understanding the Normalisation Metrics

Raw read counts are not directly comparable between genes or samples due to variations in gene length and sequencing depth. To address this, **ResScan** calculates several normalised abundance metrics.

The pipeline uses two fundamental units for these calculations: **Reads** and **Fragments**.
* A **Read** is a single sequence from a FASTQ file.
* A **Fragment** represents the original piece of DNA sequenced. For paired-end data, the two reads (R1 and R2) from the same DNA fragment are counted as a single fragment. 

The primary metric for interpreting AMR abundance in this pipeline is **RPKPC**, copies of a gene per bacterial cell; **RPKPMC** is the same quantity per million cells, for readers who prefer whole numbers. Read-based counting is preferred over its fragment-based counterpart (FPKPC) because, per kilobase, read counting tracks gene copy number without the length- and insert-size bias that fragment counting carries into between-gene and cross-library comparisons; both are reported.

| Metric | Calculation | Interpretation |
| :--- | :--- | :--- |
| **RPK** | Reads / (Effective Length / 1000) | **Reads Per Kilobase.** Normalises for the length over which reads are actually gathered (see below). |
| **FPK** | Fragments / (Gene Length / 1000) | **Fragments Per Kilobase.** Divided by gene length; no effective-length correction is possible (see below). |
| **RPKG / FPKG** | RPK (or FPK) / (Total Sample Bases / 1e9) | **Reads/Fragments Per Kilobase per Gigabase.** Normalises for sequencing depth. |
| **RPKM** | RPK / (Total Reads / 1e6) | **Reads Per Kilobase per Million reads.** Total reads counts every individual read including all mates. |
| **FPKM** | FPK / (Total Fragments / 1e6) | **Fragments Per Kilobase per Million fragments.** Denominator is fragment count (paired mates counted once). |
| **RPKPC / FPKPC** | RPK_amr / RPK_uscg_avg | **Reads/Fragments Per Kilobase Per Cell.** Estimated average gene copies per bacterial cell. |
| **RPKPMC / FPKPMC** | RPKPC × 1,000,000 | **Reads/Fragments Per Kilobase Per Million Cells.** FPKPMC of 1,000,000 ≈ one gene copy per cell. |
| **RPKPGC / FPKPGC** | RPKPC × 1,000,000,000 | **Reads/Fragments Per Kilobase Per Billion Cells.** FPKPGC scaled by 10⁹; useful for very low-abundance genes. |
| **Coverage_Depth** | Aligned bases in gene / Gene Length | **Mean depth per base.** Reported for reference; the recommended unit when reads are long relative to genes. |
| **Effective_Length_bp** | Gene Length + per-sample offset | The length RPK is divided by. Equals the gene length under default settings. |

**Single-copy-gene normalisation (the per-cell denominator).** The `RPK_uscg_avg` / `FPK_uscg_avg` term used by the per-cell metrics is the average density of a packaged set of **35 universal single-copy marker genes** — ribosomal proteins, RNA polymerase subunits, aminoacyl-tRNA synthetases, and other core housekeeping genes. Sequences are derived from the **NCBI COG2020** database and quantified at the protein level with **DIAMOND**. Because these genes occur in (almost) exactly one copy per genome across bacteria, their average density approximates the number of bacterial genomes — i.e. cells — in the sample, which is what makes the per-cell metrics biologically interpretable. Marker density is expressed per kilobase of **nucleotide** sequence (three times the protein length), the same unit as AMR gene density, so that a single-copy gene gives an `RPKPC` of about 1. A custom marker set can be supplied via `--db-scg` / `--db-scg-lengths`.

**How marker reads are counted, and how accurate the denominator is.** A read counts towards a marker under the same rule as for an AMR gene: the part of the read that aligns must be at least `max(--homscan-min-aln-len, --homscan-min-aln-frac × read length)`, i.e. half of the read by default. Marker lengths receive the same effective-length correction as AMR genes. Five of the 40 markers commonly used for this purpose (*rpoA*, *rpoB*, *cysS*, *hisS* and *valS*) are not included, because reads from related genes are counted towards them: reads from *rpoC* match sequences in the *rpoA* and *rpoB* families, cysteine synthase reads match *cysS*, glycine–tRNA ligase reads match *hisS*, and isoleucine–tRNA ligase reads match *valS*. In simulations of 32 genomes from 14 phyla, each sequenced alone so that every single-copy gene has a known density, the marker density reported with all 40 markers and no overlap rule was a median of 14% too high (range 3% to 30%). With the 35 markers and the overlap rule it is a median of 2.6% too high (range 4% too low to 13% too high), and within 5% of the true value for 24 of the 32 genomes. A single-copy gene is therefore reported at about 0.97 copies per cell (range 0.89 to 1.04). The remaining error comes mainly from reads of related genes matching the retained markers, and is largest in high-GC Actinomycetota.

**Effective length (why RPK is not simply reads / gene length).** A read counts towards a gene when at least `m` of its bases align inside it, so it may overhang either boundary. Each read therefore gathers evidence over `L - 2m + r`, not `L`. ResScan divides read-based metrics by this **effective length**, reported per gene as `Effective_Length_bp`. Under the default `--homscan-min-aln-frac 0.5` the offset is zero and the effective length equals the gene length exactly, so no correction is being applied — the counting is unbiased by construction. A non-zero offset appears only when the fraction is disabled or the floor binds, and ResScan prints it at the start of the run.

**Fragment metrics carry a bias that cannot be corrected.** The same reasoning applies to fragments, but their effective length is `L - 2m + I`, where `I` is the DNA fragment (insert) length from library preparation. That distribution is not recorded in any output file and cannot be reconstructed from alignments against a reference gene database. Fragment-based metrics (`FPK`, `FPKPMC`, …) are therefore reliable for comparing **the same gene across samples**, where the multiplier cancels, but not for comparing **different genes** or comparing against another study. Use the read-based metrics for those.

**Per-cell normalisation does not address this.** The USCG denominator is a single scalar per sample, identical for every gene within it. It resolves comparability *between samples* — which it does well, and it should be retained — but it rescales the whole profile uniformly and so cannot remove any length-dependent bias. `RPKPMC` and `FPKPMC` inherit the properties of `RPK` and `FPK` in this respect.


**The USCG table (`*_uscg.tsv`).** Every run writes a per-gene table of the single-copy
marker genes, so the per-cell denominator is inspectable rather than implicit:

| Column | Meaning |
| :--- | :--- |
| `USCG_ID` | Marker gene name |
| `Gene_Length_AA` | Reference length in amino acids (markers are quantified at protein level) |
| `Read_Count` / `Fragment_Count` | Reads/fragments assigned to that marker (reads with at least half their length aligned) |
| `RPK` / `FPK` | Density for that marker per kilobase of nucleotide sequence (3 × `Gene_Length_AA`) |

The final row, **`ALL_USCGs`**, carries the pooled values that are **actually used** as the
per-cell denominator — its `RPK` is exactly the `Overall_RPK_Across_All_USCGs` by which every
`RPKPC`/`RPKPMC`/`RPKPGC` is divided. Note that this pooled figure is total mapped reads over
the combined reference length, which is *not* the mean of the per-gene RPKs: longer markers
carry more weight. `resscan_aggregate --type uscg` pivots these across samples, giving one
matrix per metric in which the `ALL_USCGs` row is each sample's denominator.

**Samples with no cellular biomass.** If no reads map to any marker gene — extracellular
("free") DNA, filtered water, a blank, or a heavily host-dominated sample — the per-cell
denominator is zero. ResScan does not fail. It warns, and reports every per-cell metric
(`RPKPC`/`FPKPC`, `RPKPMC`/`FPKPMC`, `RPKPGC`/`FPKPGC`) as `NA`, because copies per cell is
*undefined* when the cell count is zero, not zero. Gene-length- and depth-normalised metrics
(`RPK`, `FPK`, `RPKG`, `FPKG`, `RPKM`, `FPKM`) are computed as usual and remain valid, so such
samples can still be analysed — just not on a per-cell basis. The MAP resolver detects that its
chosen metric column is entirely `NA` and falls back automatically (to `RPKG`, then `RPK`, then
`Read_Count`), reporting which column it used.

## Understanding the MAP Resolver
The most challenging aspect of quantifying AMR genes from metagenomes is handling ambiguous reads—reads that map with high identity to multiple different but highly similar reference genes.

ResScan first keeps such reads together: a read that matches several references at or above the identity threshold counts once, towards the group of references it matches, so the abundance of the group is measured without loss or double counting. By default (`--homscan-ambiguity best-match`) the group is limited to the references the read matches most closely: those with the fewest differences over the part of the read aligned to all of them, ties kept. A read identical to two alleles and one base away from a third is therefore grouped with the two. The ***Maximum A Posteriori (MAP)*** resolver then apportions each group among its candidate genes with an iterative expectation-maximisation-like algorithm, giving more to candidates that also have reads matching them alone, and runs until the shares no longer change (at most `--map-max-iterations` rounds). `Top_ARO` is the candidate with the largest share and `Allocation_Proportions` lists every share.

**Alleles.** `[prefix]_homscan_alleles.tsv` has one row per reference with reads: the reads that match it and no other reference (`Reads_Alone`), the reads and copies per cell it receives (those it has alone plus its share of every group it belongs to) and its share of its gene family's copies per cell. An allele is reported (`Reported` = `yes`) when that share is at least 5% (`--allele-min-share`). A sample carrying one allele of a family usually also has small shares on its nearest neighbours; the threshold keeps those out while keeping a second allele present at a tenth of the first.

**What the allele result can and cannot tell you.**

-   The total for a gene family does not depend on the apportioning and is the most robust quantity.
-   An allele is named from the reads that tell it apart from its neighbours, and the resolver spreads the shared reads in the same proportions. `Reads_Alone` shows how many such reads there are. A name that rests on one read is tentative: a single sequencing error can make a read match a neighbouring allele alone, and at low depth that one read can lift the neighbour above the reporting threshold.
-   An allele not in CARD is reported as its closest CARD allele. ResScan cannot tell a new variant from the CARD allele it most resembles; VarScan reports known mutations, not new ones.

`--homscan-ambiguity threshold` keeps every reference above the identity threshold in the group, as in earlier versions.

**A note on `--map-metric-column`.** The resolver distributes each ambiguous read across its candidate genes *in proportion* to their current abundance estimates. Because the allocation is proportional, any **per-sample** scaling factor cancels out — so the depth- and cell-normalised metrics (`…G`, `…M`, `…PC`, `…PMC`) all give **identical** MAP results as their per-kilobase base (`RPK` or `FPK`). In practice the choice of column therefore only selects **read- vs fragment-based** counting (which differ by each gene's reads-per-fragment ratio) and **per-kilobase vs raw** counting. The default `RPKPMC` is read-based and per-kilobase, and gives the same result as `RPKPC`.

**A note on the scale of the priors.** The priors are added to the abundance estimates in the units of the metric column: each weight in the priors file contributes `weight × --map-prior-strength × 0.1`, and the baseline contributes `--map-base-prior × 0.000001`. Their influence therefore depends on how large the values in that column are. With the default `RPKPMC`, abundances are typically in the thousands or more, so a prior only decides between candidates that have little or no unique evidence of their own.

### Incorporating External Knowledge with Priors
Sometimes, the evidence from unique reads is sparse. The MAP resolver can be guided by external knowledge using a priors file.

The `--map-priors-file` option takes a simple tab-separated file where you assign a numeric "weight" to specific AROs. An example priors file is provided in `scripts` directory.

```tsv
# Format: ARO_ID    Weight
ARO_3002312	15.0	# KPC-2
ARO_3000589	12.0	# NDM-1
```

## Usage

```bash
resscan -i <INPUT_FILES> -o <OUTPUT_PREFIX> --card <DB_DIR> [OPTIONS]
```

### All Options

#### **Required Arguments**
| Flag | Description |
| :--- | :--- |
| `-i`, `--input-fastqs` | **Required.** Input FASTQ files. Mates within a run are comma-separated; multiple runs from the same sample are semicolon-separated (e.g. `run1_R1.fq,run1_R2.fq;run2_R1.fq,run2_R2.fq`). Files may be gzipped or unzipped FASTQ/FASTA. |
| `-o`, `--output-prefix` | **Required.** A prefix for all output files and the main output directory. |
| `--card` | **Required.** Path to the directory containing the prepared CARD database (output from `resscan_build_db`). |

#### **Database Arguments**
| Flag | Description |
| :--- | :--- |
| `--db-scg` | Path to a custom Single Copy Genes FASTA file. |
| `--db-scg-lengths` | Path to a custom SCG gene lengths TSV file. |

#### **Analysis Parameters**
| Flag | Description | Default |
| :--- | :--- | :--- |
| `--homscan-pid-cutoff` | Minimum percent identity for HomScan hits (0.0-1.0 scale). | `0.95` |
| `--varscan-pid-cutoff` | Minimum nucleotide percent identity for VarScan hits (0.0-1.0 scale). | `0.95` |
| `--homscan-pid-type` | PID type to use for HomScan filtering (`protein` or `nucleotide`). | `protein` |
| `--consensus-cutoff` | Minimum fraction of ambiguous hits that must map to the same gene family to reach a consensus. | `0.8` |
| `--homscan-min-aln-frac` | Minimum fraction of a read's own length that must align for a HomScan hit. At `0.5` per-kilobase abundance is unbiased at any read length. `0` disables. | `0.5` |
| `--homscan-min-aln-len` | Absolute floor (bp) on aligned length. Applied together with the fraction; the stricter governs. Reads shorter than this can never be assigned. | `40` |
| `--homscan-clip-penalty` | Penalty for clipping a read end in the alignments HomScan reads (`bwa mem -L`). The default makes BWA align reads end to end, so identity is judged over the whole read. With `5`, BWA's own default, HomScan reads the same alignments as VarScan, as in earlier versions, and reads are mapped once. | `100` |
| `--homscan-ambiguity` | References a read is grouped with when it passes the identity threshold for several: only those with the fewest differences over the part of the read aligned to all of them, ties kept (`best-match`), or all of them (`threshold`, as in earlier versions). See "Understanding the MAP Resolver". | `best-match` |
| `--homscan-gene-types` | Comma-separated list of gene types for HomScan (e.g., 'H,K'). | `H` |
| `--varscan-gene-types` | Comma-separated list of variant types for VarScan (e.g., 'V,R,O'). | `V,R` |

**CARD model types (for `--homscan-gene-types` and `--varscan-gene-types`).** Each reference in CARD carries a detection model; these single-letter codes select which references an engine considers:

| Code | CARD model type | Resistance mechanism | Engine |
| :--- | :--- | :--- | :--- |
| `H` | Protein homolog model | Gene presence confers resistance | HomScan (default) |
| `K` | Protein knockout model | Gene loss/disruption confers resistance | HomScan |
| `V` | Protein variant model | A specific amino-acid substitution confers resistance | VarScan (default) |
| `R` | rRNA gene variant model | A specific rRNA mutation confers resistance | VarScan (default) |
| `O` | Protein overexpression model | A regulatory mutation raising expression confers resistance | VarScan |

By default HomScan uses `H` and VarScan uses `V,R`. Give homology-type models (`H`, `K`) to HomScan and variant-type models (`V`, `R`, `O`) to VarScan; pairing an engine with a model type it isn't designed for (e.g. giving VarScan a homolog model that has no defined mutations) will not produce meaningful results.


**Alignment length thresholds (`--homscan-min-aln-frac` and `--homscan-min-aln-len`).** A read is assigned to a gene only when enough of it aligns. Two rules combine, and the stricter one governs:

```
required aligned length = max(--homscan-min-aln-len, --homscan-min-aln-frac x read length)
```

*Why a fraction.* A read does not have to lie wholly inside a gene to be counted — it may overhang either boundary. A read of length `r` that must present `m` aligned bases therefore gathers evidence for the gene over a window of `L - 2m + r` rather than over `L`. Because per-kilobase metrics divide by the gene length, any gap between the two is a length-dependent bias that inflates or deflates short genes relative to long ones. Setting the threshold to **half of each read's own length** makes `m = r/2`, so the window equals the gene length exactly and the bias vanishes — for every read individually, whatever its length, and regardless of how heterogeneous read lengths are after quality trimming. This is why the default is `0.5`.

*Why also a floor.* The percent-identity filter is evaluated over the alignment, so its power falls as alignments shorten; below roughly 25–30 bp a chance match becomes plausible. The floor guards this. It binds only for reads shorter than `--homscan-min-aln-len / --homscan-min-aln-frac` (80 bp at the defaults), so on typical data it never activates:

| Read length | Required | As % of read | Outcome |
| :--- | :--- | :--- | :--- |
| 150 bp | 75 bp | 50% | unbiased |
| 100 bp | 50 bp | 50% | unbiased |
| 80 bp | 40 bp | 50% | unbiased |
| 60 bp | 40 bp | 67% | counted, slight under-measurement |
| 39 bp | 40 bp | impossible | **not assignable** |

> **Reads shorter than `--homscan-min-aln-len` can never be assigned to a gene.** The same floor applies to marker reads, so such reads are left out of both sides of the per-cell ratio, but they still count towards total bases and reads, so leaving the floor above your shortest reads deflates `RPKG` and `RPKM` and loses sensitivity. If your reads are trimmed below 80 bp, lower the floor (e.g. `--homscan-min-aln-len 25`). ResScan prints the number of unassignable reads and the resulting effective-length offset at the start of each run.

*Using a fixed threshold instead.* Setting `--homscan-min-aln-frac 0` disables the proportional rule, so `--homscan-min-aln-len` alone applies as an absolute cutoff in base pairs. This reintroduces the length-dependent bias described above (a fixed `m` makes the counting window `L - 2m + r`, which differs from `L` unless `m` happens to equal half the read length), so it is offered for reproducing a specific fixed-threshold analysis rather than as a recommended setting.

#### **MAP Resolver Arguments**
| Flag	| Description	| Default |
| :--- | :--- | :--- |
| `--map-priors-file` |	Path to a tab-separated file of priors. | None |
| `--map-metric-column` |	The numeric column to use for MAP abundance resolution.	| RPKPMC |
| `--map-base-prior` |	Baseline prior 'pseudo-count'.	| 1.0 |
| `--map-prior-strength` |	Multiplier for the influence of the priors file. | 1.0 |
| `--map-max-iterations` |	Most rounds the MAP resolver runs; it stops earlier once the shares have settled. | 10000 |
| `--allele-min-share` |	Smallest share of its gene family's copies per cell for an allele to be reported in `[prefix]_homscan_alleles.tsv` (0.0-1.0). | 0.05 |

#### **Performance & Control**
| Flag | Description |
| :--- | :--- |
| `-t`, `--threads` | Number of threads to use. |
| `--overwrite` | Overwrite the output directory if it already exists. |
| `--skip-mapping` | Skip the mapping steps. |
| `--skip-to-tabulate` | Skip mapping and SAM processing; re-run tabulation (including MAP) and consolidation only. Useful for re-running with different MAP priors. |
| `--debug` | Enable debug mode. |
| `--version` | Show the pipeline version and exit. |

## Examples

**1. Single-end analysis**
```bash
resscan -i sample.fastq.gz \
        -o SampleA_results \
        -t 32 \
        --card ./resscan_CARD_v4.0.2
```

**2. Standard paired-end analysis**
```bash
resscan -i sampleA_R1.fastq.gz,sampleA_R2.fastq.gz \
        -o SampleA_results \
        -t 32 \
        --card ./resscan_CARD_v4.0.2
```

**3. Paired-end analysis with multiple sequencing runs from the same sample**

Mates within each run are comma-separated; runs are semicolon-separated.
```bash
resscan -i "run1_R1.fastq.gz,run1_R2.fastq.gz;run2_R1.fastq.gz,run2_R2.fastq.gz" \
        -o SampleA_results \
        -t 32 \
        --card ./resscan_CARD_v4.0.2
```

**4. Paired-end analysis with MAP priors**
```bash
resscan -i sampleA_R1.fastq.gz,sampleA_R2.fastq.gz \
        -o SampleA_results \
        -t 32 \
        --card ./resscan_CARD_v4.0.2 \
        --map-priors-file /path/to/clinical_priors.tsv
```

**5. Re-running with different MAP priors**
```bash
resscan -i sampleA_R1.fastq.gz,sampleA_R2.fastq.gz \
        -o SampleA_results \
        --card ./resscan_CARD_v4.0.2 \
        --map-priors-file /path/to/clinical_priors.tsv \
        --skip-to-tabulate \
        --overwrite
```

## Output Files

### Provenance: what produced these results

Every run writes **`<prefix>_provenance.txt`** into the main output directory, beside the
result tables rather than inside `logs/`, so it travels with the results when they are
shared. It is a plain two-column TSV recording the ResScan version, the run date and
command line, the aligner versions, the reference database identity, and the analysis
parameters that affect the numbers:

```
ResScan_Version              1.3.0
Run_Date                     2026-08-15 09:13:45
Command_Line                 resscan -i sample_R1.fq.gz,sample_R2.fq.gz -o sample --card resscan_CARD_v4.0.2
BWA_Version                  0.7.19-r1273
Database_CARD_Version        4.0.2
Database_Reference_FASTA_MD5 f4db66b28d45b6cab4a0c57fb95f0174
Param_homscan_min_aln_frac   0.5
Param_homscan_pid_cutoff     0.95
```

The same information is also appended to `logs/<prefix>_run_details.txt`. The file is
written before analysis begins, so it is present even if a run fails part-way.

**Database identity.** `resscan_build_db` records what a database was built from in
**`resscan_DB_CARD_INFO.txt`** inside the database directory: the CARD release (read from
`card.json` when the raw download provides it), the build date, the ResScan version that
built it, the sequence count, and MD5 checksums of the reference FASTA and metadata.

The checksums are the part that matters for reproducibility. A directory name is chosen by
the user and can be reused or renamed, whereas the checksum identifies the reference
sequences themselves — so two sets of results can be confirmed to have used the same
database even when no CARD version was ever recorded. Databases built before this manifest
existed are still identified: if no manifest is found, ResScan checksums the reference
files at run time and reports those instead, with `Database_Manifest` noting that the
manifest was absent. **Rebuilding an existing database is not required**, though rebuilding
adds the readable CARD release alongside the checksum.

**Batch runs.** `resscan_batch` needs no extra options: each sample's results directory is
published whole, so `<sample>_results_provenance.txt` appears alongside that sample's tables.

`resscan_aggregate` additionally writes **`<prefix>_provenance.txt`** next to the aggregated
matrices, summarising the ResScan version, database identity and analysis parameters behind
them, with a per-sample breakdown. It compares those values across samples and **warns when
they disagree**:

```
  WARNING: samples were not all produced the same way.
    Database_CARD_Version: MIXED: 3.2.9; 4.0.2
    Aggregated values may not be comparable across these samples.
```

This matters because an aggregated matrix looks equally authoritative whether or not its
samples were processed against the same reference. Samples run before provenance recording
existed are listed under `Samples_Without_Provenance` rather than silently ignored.

Alongside the HomScan and VarScan reports, each run writes `*_uscg.tsv`, the per-gene
single-copy-marker table whose `ALL_USCGs` row is the per-cell normalisation denominator.

| File / Directory | Description |
| :--- | :--- |
| `[prefix]_homscan.tsv` | ***(Primary Homology Result)*** The homology-based quantitative report. One row per gene (ARO) or per gene family (`multiple` rows for ambiguous reads). Includes all normalised metrics, inline annotation (ARO_Name, Drug_Class, Resistance_Mechanism), and MAP columns (`Top_ARO`, the candidate with the largest share, and `Allocation_Proportions`; see "Understanding the MAP Resolver" for how far these can be trusted). |
| `[prefix]_homscan_alleles.tsv` | ***(Alleles)*** One row per reference (allele) with reads: reads matching it alone (`Reads_Alone`), reads and copies per cell allocated to it, its share of its gene family, and whether it is reported (share of at least `--allele-min-share`, 5% by default). See "Understanding the MAP Resolver". |
| `[prefix]_homscan_detailed.tsv` | ***(Detailed Homology Report)*** The same data before ambiguous rows are collapsed, showing each distinct `multiple[ARO_x\|ARO_y]` combination explicitly. Includes gene length and all normalised metrics with inline annotation. |
| `[prefix]_varscan.tsv` | ***(Primary Variant Result)*** The final, normalised summary table for confirmed resistance variant detection, with inline annotation. |
| `[prefix]_index.html` | ***(Start here)*** Sample overview page: summary figures, sortable tables of the HomScan and VarScan results with links to the pages below, the marker-gene table and the run provenance. |
| `[prefix]_homscan_html/` | Directory containing one interactive HTML coverage page per gene family. |
| `[prefix]_varscan_html/` | Directory containing one HTML page per gene family showing the reads that confirm each mutation. |
| `logs/` | Run logs. |
| `tmp/` | Intermediate files. |


## HTML Reports

Every run writes a set of self-contained HTML pages. They need no internet connection and can be archived or shared with the results. Open `[prefix]_index.html` first; the other pages are reached from it.

**Sample overview (`[prefix]_index.html`).** Summary figures for the sample, then one table for HomScan and one for VarScan. The tables can be sorted by clicking a column heading and filtered by typing in the search box. Rows that represent a group of genes the reads cannot tell apart name the member with the largest allocated share and list the others on hover (in large allele families this is not an allele call; see "Understanding the MAP Resolver"). The marker-gene table and the provenance record are at the bottom of the page.

**HomScan pages (`[prefix]_homscan_html/`).** One page per gene family, with a section for each reference that received reads:

-   A **depth profile** along the reference and the **lateral coverage** and mean depth, all computed from every read that matches the reference.
-   A **read pile**, one bar per read, coloured by identity; outlined bars are reads that match this reference and no other. Hover over a read for its identity and click it to list the references it matched. At most 500 reads are drawn per reference (fewer on pages with very many references, so that a page stays within about 20,000 reads); the label above each pile states how many are shown. The statistics are not affected by this limit.
-   A card showing how the reference appears **in the final table**: its own row, for reads that point to it alone, and any group rows it shares with references the reads cannot tell apart.

"Reads mapped" and the coverage on these pages count every read matching a reference, so they can be larger than the values in `[prefix]_homscan_detailed.tsv`, where each read is counted in one row only.

**VarScan pages (`[prefix]_varscan_html/`).** One page per gene family. A summary table gives, for each database entry, the number of supporting reads and fragments, their mean identity, and what the reads carry at each mutation site (for example `E350Q: CAA (Q) × 314`). Below it, every supporting read is shown aligned to the reference with the mutation site marked and any other differences highlighted. Reads are shown with 10 flanking bases and a coordinate ruler; "Show full reference" places them in the whole reference. Only reads that carry every mutation of an entry are listed; reads that cover a site without the mutation are not shown.

All pages have a light/dark switch, a print layout and a "Download TSV" button for the data behind the page.

## Batch Processing and Aggregation

ResScan includes high-level wrappers to manage large-scale studies and high-throughput sequencing projects efficiently.

### 1. Batch Execution (resscan_batch)
The `resscan_batch` script is a standalone Nextflow-powered orchestrator. It is designed to handle hundreds of samples with robust error recovery, parallel execution, and automated resource management, bypassing the limitations of standard Python multiprocessing.

**Key Features:**
-   **Nextflow Orchestration:** Operates as a dataflow-driven pipeline, ensuring that 100+ samples are processed without the "stalling" issues common in standard Python pools.
-   **Pre-flight Validation:** Before any analysis begins, every FASTQ path in the samplesheet is checked and duplicate Sample IDs are rejected. All missing files are listed together, so a mistyped path or a header row without a leading `#` is reported at once rather than after some samples have run.
-   **Smart Resumption:** If a run is interrupted, simply add -resume (single dash) to the command. ResScan will skip successfully completed samples and only process the remaining ones.
-   **Variable Input Support:** Handles "ragged" CSVs where samples have a different number of FASTQ files (e.g., mixing single-end, paired-end, and technical replicates).
-   **Automatic Cleanup & Notifications:** Optional flags allow for automatic deletion of intermediate work/ directories and email notifications upon completion.


**Samplesheet Format (`samplesheet.csv`):**

The batch pipeline uses a flexible, positional CSV format. Unlike many pipelines, it does not require specific header names; it identifies data based on column order.

**Format Rules:**
-   **Column 1:** Must be the Sample ID (used for naming folders and files).
-   **Column 2 onwards:** Every subsequent column is treated as a path to a FASTQ file (supports single-end, paired-end, or multiple lanes).
-   **Comments:** Any line starting with a hash (#) is completely ignored.
-   **Headers:** A header row is not required. If you include one, you must start the line with a #.

**Example `samplesheet.csv`:**
```tsv
# sample_id, read_1, read_2, read_3 (Optional Header - Ignored due to #). Spaces and tabs are ignored.
SampleA, data/A_R1.fq.gz, data/A_R2.fq.gz
SampleB, data/B_L001_R1.fq.gz, data/B_L001_R2.fq.gz, data/B_L002_R1.fq.gz, data/B_L002_R2.fq.gz
SampleC, data/C_single_end.fastq

# You can comment out specific samples to skip them
# SampleD, data/D_R1.fq.gz, data/D_R2.fq.gz
```


**Building the samplesheet automatically (optional):**

If you have a mapping file that links sample IDs to file prefixes (a two-column CSV with no header: `sample_id,file_prefix`), the `create_samplesheet_from_mapping` helper can generate the samplesheet in one step. Multiple rows sharing the same `sample_id` are treated as separate sequencing runs from that sample.

```bash
create_samplesheet_from_mapping \
    --mapping sampleid2fileprefix.csv \
    --fastq-dir rawdata/ \
    --out samplesheet.csv
```

The script scans the directory for files whose names start with each prefix, sorts them (so R1 sorts before R2), and writes one row per sample with mates comma-separated and runs semicolon-separated. All paths are written as absolute paths. A per-sample summary is printed to stdout showing how many runs and mates were found.

**Example `sampleid2fileprefix.csv`:**
```
Eff,SRR8830802
Eff,SRR8830803
Pig,SRR8830792
```

**Resulting `samplesheet.csv`:**
```
Eff, /abs/rawdata/SRR8830802_1.fastq.gz,/abs/rawdata/SRR8830802_2.fastq.gz;/abs/rawdata/SRR8830803_1.fastq.gz,/abs/rawdata/SRR8830803_2.fastq.gz
Pig, /abs/rawdata/SRR8830792_1.fastq.gz,/abs/rawdata/SRR8830792_2.fastq.gz
```

**Run Command:**


```bash
# Run 15 samples in parallel, using 8 threads per sample
./resscan_batch \
    --samplesheet data/samplesheet.csv \
    --card resscan_CARD_v4.0.2 \
    --out project_results \
    --parallel 15 \
    --threads 8
```

Additional Batch Options:
| Flag | Description |
| :--- | :--- |
| --dry_run | Test the pipeline logic (sleeps 2s per sample) without running ResScan. |
| --cleanup | Deletes the Nextflow work/ directory upon a successful run to save disk space. |
| --args | Pass extra flags to the core ResScan tool (e.g., --args "--min-id 0.98"). |


### 2. Result Aggregation (resscan_aggregate)
Once batch processing is complete, use the aggregator to consolidate individual sample results into wide-format, zero-filled tables. This tool uses your samplesheet as the "source of truth" to ensure all samples are accounted for.

**Key Features:**
-   **Samplesheet-Driven:** Uses the sample column from your CSV to find files and name columns.
-   **Double-Nested Path Awareness:** Automatically navigates the sample_id/sample_id_results/ structure created by the batch script.
-   **Zero-Filling:** Samples with no detected AMR genes (or missing files) are explicitly included as columns of zeros.
-   **Explicit Reporting:** Provides a terminal summary identifying exactly which samples were found, empty, or missing.

```bash
# Aggregate all result types (homscan, varscan) into a new directory
resscan_aggregate -s samplesheet.csv -i project_results -o project_summary -p Project_Name
```

The aggregator generates separate pivoted TSV files for each metric (e.g., `Project_Name_homscan_RPKPC.tsv`); the allele tables give `Project_Name_homscan_alleles_RPKPC.tsv`, `..._Reads_Alone.tsv`, `..._Reads_Allocated.tsv` and `..._Share_of_Family_%.tsv`. These tables use Sample IDs as columns and Gene metadata as rows. Missing values (genes not detected in a sample) are automatically filled with 0.

**Output Data:**

- Rows: Resistance Genes/Alleles (identified by AMR_Gene_Family, ARO, ARO_Name, Drug_Class, Resistance_Mechanism).
- Columns: Sample IDs.
- Values: One table per metric from: `RPK`, `FPK`, `RPKG`, `FPKG`, `RPKM`, `FPKM`, `RPKPC`, `FPKPC`, `RPKPMC`, `FPKPMC`, `RPKPGC`, `FPKPGC` (plus `Read_Count`, `Fragment_Count`). Only metrics present in the per-sample reports are emitted.

### 3. Post-Run Housekeeping

After a batch run has completed successfully and you have verified your results in the output directory, you can safely remove the temporary files generated by Nextflow to reclaim disk space.

Note: Deleting these files will remove the "checkpoint" data, meaning you will not be able to use the -resume feature for that specific run.

**Manual Cleanup**

You can delete the hidden Nextflow metadata and the intermediate work/ directory using the following command:
```bash
# Safely remove Nextflow hidden files and the intermediate work directory
rm -rf .nextflow* work/
```

**Automated Cleanup**
If you want the pipeline to handle this automatically upon success, you can use the `--cleanup` flag when running the script:
```bash
# Safely remove Nextflow hidden files and the intermediate work directory
resscan_batch --samplesheet data.csv --card ./db --cleanup
```

### 4. HPC and Workflow Orchestration
Because `resscan_batch` is built on Nextflow, it is natively compatible with HPC schedulers (Slurm, SGE, LSF) and Cloud environments. While the default configuration runs locally, the script can be scaled to thousands of samples across a distributed cluster by defining a Nextflow profile.

**For Bioinformaticians & HPC Users:**
For massive-scale datasets (thousands of samples) or execution on High-Performance Computing (HPC) clusters using schedulers like SLURM or SGE, we recommend wrapping the core resscan command in a workflow manager such as Nextflow or Snakemake. This provides superior error recovery (check-pointing), containerisation (Docker/Singularity), and cloud-native scaling.


## Limitations

ResScan's variant detection (VarScan) is deliberately conservative. Two constraints should be borne in mind when interpreting results:

-   **Substitution variants only.** VarScan reports resistance conferred by nucleotide and amino-acid substitutions. AROs whose CARD model requires a frameshift, insertion, deletion, or duplication are skipped (and reported during the run, e.g. "Skipped N AROs containing complex mutations"). Such determinants will not appear in the output.
-   **Single-read allelic phasing.** For multi-residue models, VarScan requires *all* constituent mutations to be present on a single read alignment. This guarantees physical linkage and removes false "inferred resistance" arising when mutations are distributed across different molecules — but it also means that, with short reads, mutations separated by more than the read length cannot be co-confirmed and may be missed. VarScan favours specificity over sensitivity by design. (In paired-end data each mate is a separate alignment, so the required mutations must co-occur within a single mate.) In the ResScan database built from CARD v4.0.2, 21 of the 59 entries that require more than one mutation span more than 150 nucleotides and therefore cannot be confirmed with 150 bp reads.
-   **A single read is enough for a call, so sequencing errors can produce one.** VarScan does not weigh a call against the number of reads covering the site or use base qualities. A substitution error that happens to create a resistance residue is reported like a real mutation. With current high-accuracy short-read platforms this is uncommon, but entries supported by only one or two reads, especially in deeply covered genes and rRNA models, should be treated with caution.
-   **rRNA mutations are counted per read, not per cell.** Ribosomal RNA operons are present in several copies per genome and are highly conserved between species, so a read confirming an rRNA mutation cannot be assigned to a particular organism, and its per-cell value is not a number of resistant cells. The organism in an rRNA entry's name is the one in which CARD describes the mutation, not necessarily the source of the read.
-   **Database entries are used as given or not at all.** Entries of `snps.txt` whose reference sequence does not carry the stated wild-type residue are ignored (see Database Preparation), so the corresponding determinants are not reported.

A third constraint applies to HomScan abundance:

-   **Fragment-based metrics cannot be length-corrected.** A fragment's effective length depends on the DNA insert-length distribution of the library, which is not recorded in any output file and cannot be recovered from alignments against a reference gene database. Read-based metrics are corrected because their effective length follows from the read length and the alignment threshold, both of which are known. Fragment-based metrics should therefore not be used to compare different genes with one another, or to compare abundances against another study.

Two constraints apply to allele names:

-   **A gene that is not in CARD is named after its nearest CARD allele.** HomScan can only name references that are in its database, as can every read-based tool. A variant one amino acid away from a CARD allele is reported as that allele.
-   **Alleles that the reads cannot tell apart share their family's value equally.** When no read covers a position that separates two or more alleles, the MAP resolver divides their share evenly instead of choosing one. A minority allele can then be spread over several names, each below `--allele-min-share`, while the family total stays correct. With very few reads the opposite can happen, and several such names each pass the threshold. `Reads_Alone` in `[prefix]_homscan_alleles.tsv` shows whether a reported allele rests on reads of its own.

These are intentional trade-offs in favour of precision; the per-variant HTML evidence reports let any borderline call be inspected directly.

## Testing

The repository includes unit tests for the alignment-handling rules and the HTML reports. They need `pytest` and run in under a second:

```bash
pip install pytest
pytest tests
```

## What's New in v1.3.0

**Per-cell metrics are three times larger than in earlier versions.** Marker-gene density used to be expressed per kilobase of amino-acid sequence while AMR gene density was per kilobase of nucleotide sequence, so `RPKPC`, `RPKPMC`, `RPKPGC` and their fragment forms were one third of the intended copies per cell. Marker density is now per kilobase of nucleotide sequence. Values from v1.2.1 or earlier can be converted approximately by multiplying by 3 (see also the next paragraph); `RPK`, `RPKG` and `RPKM` are unchanged. Do not combine per-cell values from different versions without converting them; `resscan_aggregate` warns when samples were produced by different versions.

**The per-cell denominator is more accurate, which raises per-cell values by a further 10% or so.** Five markers that attract reads from related genes (*rpoA*, *rpoB*, *cysS*, *hisS*, *valS*) are no longer used, leaving 35, and a marker read must now have at least half its length aligned, as an AMR read must. On simulated genomes the denominator was a median of 14% too high before these changes and is 2.6% too high after them (see "Single-copy-gene normalisation"). This part of the change depends on the organisms in the sample, so results from earlier versions cannot be converted exactly: re-run them.

**HomScan reads are aligned end to end, which raises AMR gene abundances on real data.** BWA clips the end of a read when that end carries a few mismatches, and HomScan does not count a read clipped inside a gene. With sequenced reads this discarded 15 to 20% of the reads that otherwise met every criterion, and copies per cell were correspondingly low: a median of 0.79 and 0.85 of the true value in two sequenced mock communities. For HomScan, BWA is now run with a high clipping penalty (`--homscan-clip-penalty`, default 100), so reads align over their whole length and percent identity is judged over the whole read; the same two communities give 0.90 and 0.93. Results on simulated reads are unchanged. On real metagenomes HomScan abundances rise: by about 5% (2 to 10%) in 36 hospital sink-drain samples, and by about 30% in 210 river sediments, where resistance genes are rare and most of the added reads come from efflux-pump and *rpoB* families. The rule on clipping itself is unchanged: a read may be clipped only where it runs off the end of the reference. When aligning end to end, BWA reports a read end it cannot place as an insertion at the end of the alignment; HomScan treats such an insertion as a clip, so the same rule applies to it. VarScan continues to read BWA's default alignments, because an insertion or deletion near the end of a read is turned into mismatches when the read is forced to align end to end, and could then be read as a mutation; its results are unchanged. Reads are therefore mapped to CARD twice, which adds a few minutes per sample. `--homscan-clip-penalty 5` reproduces the earlier HomScan behaviour.

**Alleles are named more reliably, and reported in their own table.** A read that passes the identity threshold for several references is now grouped only with those it matches most closely (`--homscan-ambiguity best-match`), and the MAP resolver runs until its shares settle rather than for a fixed 50 rounds (`--map-max-iterations`). A new table, `[prefix]_homscan_alleles.tsv`, gives each allele's copies per cell, share of its gene family and the reads that match it alone, and reports alleles holding at least 5% of their family (`--allele-min-share`). `--homscan-ambiguity threshold --map-max-iterations 50` reproduces the earlier shares.

Other changes:

-   **VarScan examines every alignment of a read** and counts each read once, for the entry it supports best. Previously only the primary alignment was examined, so a read could be missed when the aligner reported an equally good alignment to a different entry as primary.
-   **HomScan reads the sequence of a read from its primary alignment record**, re-orienting it when a further alignment is on the other strand. Reads whose first record was a secondary or hard-clipped alignment are now evaluated correctly; on real data this recovers about 3% more reads, mostly in genes carried on integrons and transposons, and no previously detected read is lost.
-   **The database builder ignores entries whose reference does not carry the stated wild-type residue**, including those where it already carries the mutant state (see Database Preparation). Databases should be rebuilt with this version.
-   **VarScan clipping rule** now matches HomScan: an alignment may be clipped only where it reaches the end of the reference.
-   **HTML reports:** a sample overview page; depth profiles and a capped read pile on HomScan pages; a per-entry summary, codon evidence and coordinates on VarScan pages; light/dark and print layouts; TSV download. HomScan pages now embed only the reads they show, which reduces their size from tens of megabytes each to typically well under one.
-   **CARD v4.0.2** is supported and used in the examples.
-   **Long gene-family names** no longer stop a run: report file names are shortened when a family name exceeds what a file name can hold.
-   **`resscan_batch` checks that every FASTQ file in the samplesheet exists** before starting, and lists all that are missing.
-   **Unit tests** are included in `tests/`.

## License
This project is licensed under the MIT License.

## Contact
For questions, bug reports, or suggestions, please open an issue on this GitHub repository.
