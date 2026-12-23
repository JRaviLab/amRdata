
<!-- README.md is generated from README.Rmd. Please edit that file -->

# amRdata

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**amRdata** prepares data for studying antimicrobial resistance (AMR)
with the [amR suite](https://github.com/JRaviLab/amR). It unifies
bacterial genome annotations, isolate metadata, and antimicrobial
susceptibility test (AST) results from the Bacterial and Viral
Bioinformatics Resource Center (BV-BRC).

A single isolate may have metadata such as collection year, AST results
for several antibiotics, and thousands of annotated features. amRdata
processes these records and stores them in linked tables so you can
summarize isolates, AST results, and features across multiple scales.

Starting with a species name or taxon ID, the workflow brings together
isolate metadata, genome files, gene clusters, pangenome graph
structural variants, protein clusters, and protein annotations. amRdata
stores these results in an organized resource bundle (ORB) with Parquet
tables, a DuckDB database with views over those files, and a manifest
describing the provenance and settings for the run. Use the ORB for
downstream analysis in amRml, for visual exploration in amRviz, or to
query and export tables for your own analysis.

## I want to…

- [Build an ORB from a species name](#quick-start)
- [Explore the package functions](#package-features)
- [Read the results](#working-with-results)
- [Export and share tables](#export-and-share-tables)
- [Find logs, manage storage, and
  troubleshoot](#performance-and-storage)

## Installation

amRdata requires R 4.5 or newer. Building the vignettes requires Pandoc.
To install from GitHub with the vignettes, run

``` r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("JRaviLab/amRdata", build_vignettes = TRUE)
```

To try the API documented in this checkout, run
`remotes::install_local(".", build_vignettes = TRUE)` from the package
root.

## Quick start

Here, we create an ORB containing counts, features, and metadata for
*Aliarcobacter butzleri*, an emerging Gram-negative bacterial pathogen.
Run the example from a project directory where you can write files.
Downloads require internet access, and the first run can download
several gigabytes of reference databases. Feature processing requires
Docker, Apptainer, or Singularity. For a walkthrough of the files and
outputs, see the [introduction vignette](vignettes/intro.Rmd).

``` r
library(amRdata)

species <- "Aliarcobacter butzleri"
checkDataAvailability(user_bacs = species)

prepared <- prepareGenomes(user_bacs = species, method = "ftp")
if (is.null(prepared)) {
  stop("No working dataset was prepared. Check the preparation messages.")
}
processGenomeFeatures(duckdb_path = prepared$duckdb_path)

orb_dir <- file.path(dirname(dirname(prepared$duckdb_path)), "orb")
list.files(orb_dir)
```

`prepareGenomes()` indexes the downloaded files in a working database
under `work/`. `processGenomeFeatures()` writes the analysis-ready
tables, DuckDB views, and manifest to the sibling `orb/` directory. The
function returns file paths for use in scripts. You can call it without
assigning the return value and use the same files on disk. For a shorter
walkthrough that stops after CD-HIT and a Parquet export, see the
[protein-clustering vignette](vignettes/protein-clustering.Rmd).

Keep the entire `orb/` directory together to share it or use it in amRml
or amRviz. After a successful run, `removeLocalFiles()` can tidy up
intermediate files such as downloaded genomes. By default, it retains
the ORB and export directories.

> **A small teaching dataset.** Our *A. butzleri* run prepared 21
> genomes. That is enough to demonstrate the workflow and too few for
> reliable AMR modeling. The December 23, 2026 BV-BRC query found 298
> genomes in total, of which 22 had AMR records. Use the [bundled
> species counts](#data-availability-and-curation) to shortlist a
> species, then run `checkDataAvailability()` for the bug you want to
> study. For modeling, we recommend starting with at least a few hundred
> genomes with AMR data. Check how many isolates have usable results for
> each antibiotic and whether both resistant and susceptible outcomes
> are well represented after filtering.

### Let amRdata find the dataset

In an interactive R session, you can call `processGenomeFeatures()`
after `prepareGenomes(species)` and leave out `duckdb_path`.

``` r
processGenomeFeatures()
```

amRdata uses BiocFileCache to find prepared datasets by their registered
manifests. It uses the only match if there is one and asks you to choose
if several are available. For batch jobs or to select a specific dataset
directly, pass `prepared$duckdb_path` as shown above.

## Package features

### Data availability and curation

`checkDataAvailability()` summarizes the available records for each
requested taxon. The summary distinguishes the total genome count, the
availability of AMR data, and the number of records passing metadata
quality checks. These counts can differ. A genome record may lack AST
results, and a metadata record alone does not establish that all its
files are present.

Use `species_counts_named` to see which dataset sizes are available
without making a live query. The December 23, 2026 snapshot uses
`checkDataAvailability()` to count distinct genomes with an AMR record
for each species in the catalogue. The table groups species with at
least 50 genomes. The bundled vector also includes species below that
threshold.

``` r
data("species_counts_named", package = "amRdata")
band <- cut(
  species_counts_named,
  breaks = c(49, 299, 1250, Inf),
  labels = c("Small (50–299)", "Medium (300–1,250)", "Large (>1,250)")
)
knitr::kable(as.data.frame(table(dataset_size = band), responseName = "species"))
```

| dataset_size       | species |
|:-------------------|--------:|
| Small (50–299)     |      24 |
| Medium (300–1,250) |       6 |
| Large (\>1,250)    |      16 |

The [BV-BRC metadata statistics
vignette](vignettes/BVBRC_stats.Rmd#potential-species-for-analysis)
lists the species in each band and explains how the catalogue was built.
The [availability CSV](data_raw/species_availability.csv) also includes
total genome and metadata quality counts. Use the snapshot for
shortlisting and check the live results for your species and antibiotics
of interest.

Try a fresh query for your own species before downloading genomes.

``` r
library(amRdata)
checkDataAvailability(user_bacs = "Haemophilus influenzae")
```

| Function | What it returns |
|----|----|
| `retrieveMetadata()` | The working database path and the name of the metadata table |
| `retrieveGenomes()` | IDs with a complete set of local genome files |
| `prepareGenomes()` | The working database path in `$duckdb_path`, the table name `files`, and optionally the loaded tables in `$data` |

`prepareGenomes()` combines metadata retrieval, file transfer, and
indexing. Its two method arguments control different parts of the
process.

| Argument | Default | Role |
|----|----|----|
| `metadata_method` | `"api"` | Retrieves metadata through the BV-BRC Data API |
| `method` | `"ftp"` | Transfers genome files over explicit FTPS using the system `curl` command |

Both arguments also accept `"cli"` for the BV-BRC command-line
interface. The CLI metadata backend uses a shared DuckDB cache managed
by BiocFileCache. The API makes direct requests. The file index records
paths to nucleotide sequences (`.fna`), protein sequences (`.faa`), and
annotations (`.gff`). The working database stores the index and
associated metadata.

Metadata quality checks use fields such as assembly completeness and
contamination. The availability summary reports coverage, and
`prepareGenomes()` applies its evidence and quality filters to select
the isolates to download. The selected set can shrink again if an
isolate lacks a complete set of files. The completed bundle includes
`selected_genomes.parquet` for the analysis cohort and
`genome_file_qc.parquet` for file-related exclusions.

### Feature tables and annotations

`processGenomeFeatures()` manages the processing stages and records
their settings and status in the manifest. Its return value includes the
working database path, the completed database path in
`$parquet_duckdb_path`, the progress log in `$log_path`, and the reports
written in `$report_files`.

| Function | What the tables describe |
|----|----|
| `extractPangenomeFeatures()` | Panaroo gene clusters, names, counts per genome, and pangenome graph structural variants |
| `extractProteinFeatures()` | CD-HIT protein clusters, their members, representative sequences, and counts per genome |
| `annotateProteins()` | HMMER profile matches and counts grouped by annotation database |
| `cleanMetadata()` | Standardized drug names, drug classes, country names, and isolate metadata |
| `cleanGenomeData()` | Processed tables stored as Parquet files and accessible through DuckDB views |
| `buildDyadFeatureMap()` | Relationships between gene clusters, protein clusters, and their annotations |

#### Gene clusters and pangenome graph structural variants

Panaroo builds a pangenome from the genome annotations. Its gene
clusters group related genes across isolates. The `gene_count` table
records how many copies of each cluster occur per genome, and
`gene_names` connects cluster IDs to annotations. amRdata imports
structural presence/absence from Panaroo into `gene_struct` in the
working database. The completed ORB exposes those pangenome graph
structural variants through the `struct` view and `struct.parquet`.

#### Protein clusters

CD-HIT groups related proteins from the downloaded protein FASTA files.
`protein_count` stores the counts per isolate, `protein_members` maps
proteins to their clusters. Representative sequences are available as
`protein_cluster_seq` in the working database and `protein_seqs` in the
ORB. A count of two means the cluster occurs twice in a genome. A
presence summary counts that genome once.

#### Protein annotations

HMMER matches proteins to reference profiles. Pfam annotates protein
domains, and COG groups orthologous proteins. AMRFinder adds
resistance-related annotations, while DefenseCas includes DefenseFinder
and CasFinder models. An annotation describes a match to a reference
profile. The metadata table records the susceptibility test results and
their associated evidence.

#### Metadata and the completed bundle

`cleanMetadata()` standardizes drug names, drug classes, and country
names, and groups collection years into time bins. `cleanGenomeData()`
writes compressed Parquet tables and creates the DuckDB views used to
query them.

`buildDyadFeatureMap()` relates protein clusters to gene clusters. The
`dyad_type` field distinguishes `paired`, `gene_only`, and
`protein_only` records. Use that field to identify unpaired clusters
because cluster identifiers can contain the separator used in a dyad ID.
`resumeDyads()` can rebuild the map for an existing ORB. Use
`export_dyads = TRUE` in `exportProcessedData()` to include the dyad
annotation table.

### Requirements by task

Reading existing tables, exporting files, and generating reports run in
R. Live BV-BRC queries and transfers require network access. Install and
start Docker, or make Apptainer or Singularity available on your system.
The container images supply the external tools. API metadata queries and
FTPS transfers use the system and R clients, while the CLI backend uses
a container. DuckDB and Arrow are installed as R dependencies. The
`container_backend`, `container_images`, and `container_cache` arguments
are documented in `?prepareGenomes`. For runtime details, see [container
support](doc/docker_dependencies.md).

The image repositories document the available tags for the [BV-BRC
CLI](https://hub.docker.com/r/danylmb/bvbrc/tags),
[Panaroo](https://hub.docker.com/r/staphb/panaroo/tags),
[CD-HIT](https://hub.docker.com/r/weizhongli1987/cdhit/tags), and
[HMMER](https://hub.docker.com/r/staphb/hmmer/tags). The dataset
manifest records the settings used for a particular run.

## Working with results

### Where files live

`base_dir` is the project root. amRdata creates a directory for each
dataset under `data/`. A typical project contains the following files.
The `exports/` directory is used for optional table exports.

``` text
data/<dataset>/
├── genomes/
├── work/
│   ├── <id>.duckdb
│   └── <id>.txt
├── orb/
│   ├── <id>_parquet.duckdb
│   ├── metadata.parquet
│   ├── gene_count.parquet
│   ├── protein_count.parquet
│   ├── dyads.parquet
│   ├── manifest_*.json
│   └── <id>_processing.log
└── exports/
```

The working database holds intermediate tables. The completed DuckDB
file contains views that read the Parquet files alongside it. **Copy the
entire `orb/` directory** when sharing a completed dataset. A copy of
the DuckDB file alone lacks the data behind those views.

### Reading count tables

The gene and protein count tables use a sparse, long format. Each row
identifies a genome, a cluster, and a nonzero count. For a genome and
cluster represented in the dataset, an absent combination means zero. A
missing metadata field represents an unknown value.

The following example shows how three stored rows represent four
possible genome–cluster combinations.

``` r
counts <- data.frame(
  genome_id = c("100.10", "100.10", "100.100"),
  gene = c("A", "B", "B"),
  value = c(2L, 1L, 1L)
)
xtabs(value ~ genome_id + gene, data = counts)
#>          gene
#> genome_id A B
#>   100.10  2 1
#>   100.100 0 1
```

Cluster A occurs twice in one genome. Cluster B occurs once in each of
two genomes. Both have two copies in total. For large tables, keep the
long format and select the rows or columns needed for the analysis.

### Read Parquet tables in R

You can open an individual table with Arrow and inspect its columns.
This example uses `orb_dir` from the quick start.

``` r
gene_counts <- arrow::read_parquet(file.path(orb_dir, "gene_count.parquet"))
gene_names <- arrow::read_parquet(file.path(orb_dir, "gene_names.parquet"))
head(gene_counts)
head(gene_names)
```

Use the DuckDB views when you need to select rows or columns across
multiple tables. Counts stay in long format on disk, so a wide
genome-by-feature matrix can require substantially more memory.

### Reports and denominators

`writeMetadataReports()` reads cleaned metadata from a completed ORB.
For a script, supply the ORB directory explicitly. The optional
`out_path` sets the report destination. By default, reports go in
`orb/`.

- `amr_metadata_summary.md` summarizes isolates, test results,
  completeness, and counts by antibiotic and class.
- `amRdata_exploratory_plots.pdf` shows distributions by year,
  geography, and sample source alongside summaries of the test results.

Three isolates tested against two antibiotics each contribute six
results. Reports require susceptibility results with a recorded
phenotype. The summary flags per-antibiotic and per-class percentages
based on fewer than ten observations. Check the returned paths to see
which reports were written during the call.

## Export and share tables

| Source                    | Function                | Destination argument |
|---------------------------|-------------------------|----------------------|
| Working DuckDB in `work/` | `exportTables()`        | `output_dir`         |
| Completed ORB             | `exportProcessedData()` | `output_path`        |

Both functions support CSV, TSV, Parquet, and XLSX. Excel export
requires `writexl`. Parquet preserves column types. When importing CSV
or TSV, read identifier columns as character strings to preserve
trailing zeroes.

The following examples use the paths from the [quick
start](#quick-start). The first reads the working metadata into R. The
second exports the completed metadata in two formats.

``` r
working <- exportTables(
  duckdb_path = prepared$duckdb_path,
  tables = "metadata", load_tables = TRUE, export_tables = FALSE
)
head(working$data$metadata)

exported <- exportProcessedData(
  duckdb_path = orb_dir,
  tables = "metadata", export_formats = c("tsv", "parquet")
)
list.files(exported$output_path)
```

BV-BRC accessions such as `100.10` and `100.100` can refer to different
isolates. Numeric conversion collapses these values into one. Keep IDs
as text when opening the TSV in a spreadsheet.

Use `$tables` to check which requested tables were selected and `$files`
to count the files written by `exportTables()`. A partially matching
request can omit an unknown table name. The default summary inventories
the database, including tables outside the selection. Its
`tables_exported` metric counts files, so a single table written in two
formats contributes two to that count.

For completed datasets, `exportProcessedData()` can write a separate
wide phenotype table or include those columns in genome-level count
exports. Sequence and dyad tables have separate export options. See
`?exportProcessedData` for the available settings.

## Performance and storage

Disk and memory use depend on the number of isolates, the size of the
annotations, and the tables selected for export. Allow room for
downloaded sequences, container images, reference databases,
intermediate outputs, and the completed bundle. Exports take additional
space, especially if you request multiple formats. Stage runtimes vary
with the isolate count, available cores, disk speed, and whether images
and databases are cached.

`processGenomeFeatures()` uses `threads` as the shared CPU budget. The
manifest and processing log record which stages completed. With
`resume = TRUE`, the package can reuse completed Panaroo, CD-HIT, and
HMMER stages in order from the most recent attempt when the relevant
settings match and the recorded files exist. Metadata cleaning and
Parquet export run again. Set `export_tabular_data = TRUE` to request
the default tabular exports on completion.

`exportTables()` reads each selected table into memory. With
`load_tables = TRUE`, the returned list holds all selected tables. Limit
the selection with `tables` or exclude large tables with `skip_tables`.

| Situation | Where to look |
|----|----|
| FTPS transfers failed | `data/<dataset>/genomes/download.log` records successes and failures by pass and includes an example error when available. The progress counter advances for both successful and failed attempts. |
| A run stopped early | The processing log records progress. The manifest records stage status and the settings used for the run. |
| A merge was interrupted | `?resumePanarooMerge` describes the completed batches and provenance needed for recovery. |
| A completed bundle needs a refreshed dyad map | `?resumeDyads` describes validation and the manifest entry for the rebuild. |
| An export has fewer tables than expected | Compare requested names with `$tables` and check the source database. |
| A copied database cannot open its views | Check that its Parquet files are present in the same bundle. |

`removeLocalFiles()` checks the completed bundle and asks for
confirmation before removing intermediate files. The default cleanup
retains `orb/` and `exports/`. **Complete removal permanently deletes
the dataset.** `removeLocalDatabases()` manages shared caches, which can
affect multiple projects. Check the selected paths before confirming
deletion.

## Integration with the amR suite

The finished ORB is the handoff between packages. Use **amRml** to
analyze the feature tables and model susceptibility outcomes. Use
**amRviz** to explore isolate metadata and available model results in
the dashboard.

The packages use BiocFileCache to discover dataset manifests across the
suite. The registry points to files on disk. amRdata uses it to find the
working database, amRml uses it to find a usable completed ORB, and
amRviz can use it to locate completed bundles for visualization. If you
move or share a bundle, supply its `orb/` directory directly. See the
[amRml documentation](https://github.com/JRaviLab/amRml) and [amRviz
documentation](https://github.com/JRaviLab/amRviz) for the downstream
workflows.

Developers can find the [function naming
guide](dev/function_renaming.md) and the [contribution and testing
instructions](.github/CONTRIBUTING.md) in the source repository.

## Learn more

- [Introduction](vignettes/intro.Rmd) walks through genome preparation,
  the completed ORB, and metadata reports.
- [From a species name to protein
  clusters](vignettes/protein-clustering.Rmd) covers basic curation,
  CD-HIT, and Parquet export.
- [BV-BRC metadata statistics](vignettes/BVBRC_stats.Rmd) shows how to
  check genome and AMR metadata availability and shortlist species.
- With vignettes installed, run `browseVignettes("amRdata")`.

## Citation

If you use `amRdata` in your research, please cite:

> Ghosh A^, Brenner EP^, Boyer EA, McKim AP, Vang CK, Wolfe EP, Mayer D,
> Lesiyon RL, Ravi J.
>
> amR: an R package suite to predict antimicrobial resistance in
> bacterial pathogens.
>
> bioRxiv. 2026. DOI:
> [10.64898/2026.07.10.734579](https://doi.org/10.64898/2026.07.10.734579).

^ Co-first authors

## Contributing

We welcome contributions! Please see
[CONTRIBUTING.md](.github/CONTRIBUTING.md) for guidelines.

## Reporting issues

[Report a bug or request a
feature](https://github.com/JRaviLab/amRdata/issues).

## License

BSD 3-Clause License. See [LICENSE](LICENSE) for details.

## Contact

**Corresponding author**: Janani Ravi (<janani.ravi@cuanschutz.edu>)

**Lab website**: <https://jravilab.github.io>

## Code of conduct

Please note that **amRdata** is released with a [Contributor Code of
Conduct](https://contributor-covenant.org/version/2/1/CODE_OF_CONDUCT.html).
By contributing to this project, you agree to abide by its terms.
