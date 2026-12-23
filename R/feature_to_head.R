#' Describe HMMER-derived dyad feature views
#'
#' @param databases Character vector of HMMER database names.
#'
#' @return A named list describing view names, feature prefixes, SQL transforms,
#'   and export column names for each database.
#' @keywords internal
.getDyadHMMERSpecs <- function(databases) {
  databases <- unique(as.character(databases))

  purrr::set_names(databases) |>
    purrr::map(function(database) {
      known <- switch(
        database,
        Pfam = list(
          key = "pfam",
          prefix = "pfam",
          feature_expr = "REPLACE(query_name, '-', '.')",
          output_column = "Pfam"
        ),
        COG = list(
          key = "cog",
          prefix = "cog",
          feature_expr = "query_name",
          output_column = "COG"
        ),
        AMRFinder = list(
          key = "amr",
          prefix = "amr",
          feature_expr = "REPLACE(REPLACE(query_name, '-NCBIFAM', ''), '-', '.')",
          output_column = "ARG"
        ),
        DefenseCas = list(
          key = "defense",
          prefix = "defense",
          feature_expr = "REPLACE(query_name, '-', '.')",
          output_column = "DefenseCas"
        ),
        NULL
      )

      if (is.null(known)) {
        key <- tolower(gsub("[^A-Za-z0-9]+", "_", database))

        key <- gsub("^_+|_+$", "", key)

        if (!nzchar(key)) {
          key <- "feature"
        }

        if (grepl("^[0-9]", key)) {
          key <- paste0("x_", key)
        }

        known <- list(
          key = key,
          prefix = key,
          feature_expr = "query_name",
          output_column = database
        )
      }

      c(list(database = database),
        known,
        list(
          annotation_view = paste0("dyad_ann_", known$key),
          dyad_view = paste0("dyad_", known$key)
        ))
    })
}

#' SQL expression for a dyad ID
#'
#' A dyad has a protein cluster, a gene cluster, or both. A plain `||` returns
#' NULL when one side is missing, so the missing side is written as `orphan`:
#' `P|G` (paired), `P|orphan` (protein-only), `orphan|G` (gene-only). Protein IDs
#' themselves contain `|`, so use `dyad_type`, not the ID, to tell the kinds
#' apart.
#'
#' @param protein,gene Character. SQL column expressions for the two sides.
#'
#' @return A SQL expression string.
#' @keywords internal
.buildDyadIDSQL <- function(protein = "protein", gene = "gene") {
  paste0("COALESCE(", protein, ", 'orphan') || '|' || COALESCE(", gene, ", 'orphan')")
}

#' Build virtual protein cluster-gene cluster dyad features using DuckDB
#'
#' Creates a compact protein cluster-gene cluster dyad Parquet and registers virtual 
#' graph relations in the Parquet-backed ORB DuckDB.
#' 
#' @param duckdb_path Character. Path to the working DuckDB or the existing
#'   Parquet-backed ORB DuckDB. Either can be used when the ORB and its
#'   provenance manifest already exist.
#' @param additional_feature_scales Character vector of optional feature types to
#'   include. If `NULL`, all HMMER databases recorded in the manifest are used,
#'   plus `struct` to include pangenome graph triplets. If a character vector is
#'   supplied, individual feature scales can be selected.
#' @param output_path Character or NULL. Directory where `dyads.parquet` is
#'   written. If NULL, the dataset ORB directory is used.
#' @param threads Integer. Maximum DuckDB threads used while building the compact
#'   dyad dimension. Default `4`.
#'
#' @details
#' The canonical `dyads.parquet` contains distinct `(protein, gene)` pairs,
#' where `protein` is the representative protein ID of a CD-HIT cluster (a
#' `fig|...` ID that is itself a member of that cluster) and `gene` is the
#' Panaroo gene cluster: its `group_N` ID or given gene name, with `~` written
#' as `.`. A `dyad_type` column records how each dyad arose:
#' `paired` (both clusters), `gene_only` (a gene cluster with no protein
#' cluster; `protein` is NULL) or `protein_only` (a protein cluster with no gene
#' cluster; `gene` is NULL). Every dyad has at least one side. Orphans are
#' gene or protein clusters that appear in no paired dyad. Protein-only
#' clusters recover their genome links from positive `protein_count` rows.
#'
#' `member_dyads` and `genome_dyad` preserve protein-member provenance, and
#' `genome_cluster_dyad` links genomes to cluster-pair dyads.
#' `dyad_feature` retains the two-column API (`dyad`, `feature`) as a virtual
#' view. It maps existing `protein:<member>` feature keys to cluster-pair
#' dyads via their observed member/gene pair, and exposes the
#' `protein_cluster:<representative>` key for cluster-level features.
#' HMMER and struct edges remain virtual.
#'
#' @return Invisibly returns the path to the generated `dyads.parquet` file.
#'
#' @examples
#' \dontrun{
#' buildDyadFeatureMap(
#'   duckdb_path = "data/Staphylococcus_argenteus/work/Sar.duckdb"
#' )
#' }
#'
#' @import DBI duckdb
#' @export
buildDyadFeatureMap <- function(
    duckdb_path,
    additional_feature_scales = NULL,
    output_path = NULL,
    threads = 4L
) {

  duckdb_path <- normalizePath(duckdb_path, mustWork = TRUE)

  paths <- .getDatasetDBPaths(duckdb_path)

  manifest_path <- .manifestFindLatest(duckdb_path)

  if (is.null(manifest_path)) {
    stop(
      "No provenance manifest found for: ",
      duckdb_path
    )
  }

  manifest <- jsonlite::read_json(
    manifest_path,
    simplifyVector = FALSE
  )

  hmmer_stage <- NULL

  for (run in rev(manifest$runs %||% list())) {
    matches <- purrr::keep(
      run$stages %||% list(),
      ~ identical(.x$name, "hmmer") &&
        identical(.x$status, "success")
    )

    if (length(matches)) {
      hmmer_stage <- matches[[length(matches)]]
      break
    }
  }

  if (is.null(hmmer_stage)) {
    stop(
      "No successful HMMER stage found in manifest: ",
      manifest_path
    )
  }

  hmmer_databases <- unique(
    as.character(
      unlist(
        hmmer_stage$parameters$databases %||% character(),
        use.names = FALSE
      )
    )
  )

  if (!length(hmmer_databases)) {
    stop(
      "HMMER stage in manifest does not contain any databases."
    )
  }

  allowed_features <- c(
    "struct",
    hmmer_databases
  )

  if (is.null(additional_feature_scales)) {
    additional_feature_scales <- allowed_features
  } else {
    additional_feature_scales <- unique(
      as.character(
        additional_feature_scales
      )
    )

    unknown_features <- setdiff(
      additional_feature_scales,
      allowed_features
    )

    if (length(unknown_features)) {
      stop(
        "Unsupported feature scale(s): ",
        paste(unknown_features, collapse = ", "),
        ". Available features: ",
        paste(allowed_features, collapse = ", ")
      )
    }
  }

  out_dir <- if (is.null(output_path)) {
    paths$orb
  } else {
    normalizePath(
      output_path,
      winslash = "/",
      mustWork = FALSE
    )
  }

  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  out_dir <- normalizePath(
    out_dir,
    winslash = "/",
    mustWork = TRUE
  )

  if (!file.exists(paths$parquet_duckdb)) {
    stop(
      "Parquet-backed ORB DuckDB was not found: ",
      paths$parquet_duckdb,
      ". Run cleanGenomeData() before buildDyadFeatureMap()."
    )
  }

  dyads_parquet <- file.path(
    out_dir,
    "dyads.parquet"
  )

  legacy_dyad_parquet <- file.path(
    paths$orb,
    "dyad_feature.parquet"
  )

  con <- .connectDatasetDB(
    paths$parquet_duckdb
  )

  on.exit(
    try(
      DBI::dbDisconnect(con),
      silent = TRUE
    ),
    add = TRUE
  )

  threads <- as.integer(threads)

  if (
    length(threads) != 1L ||
    is.na(threads) ||
    threads < 1L
  ) {
    stop(
      "`threads` must be a positive integer.",
      call. = FALSE
    )
  }

  threads <- min(
    threads,
    as.integer(parallelly::availableCores())
  )

  DBI::dbExecute(
    con,
    paste0(
      "SET threads = ",
      threads
    )
  )

  DBI::dbExecute(
    con,
    "SET preserve_insertion_order = false"
  )

  duckdb_temp_dir <- tempfile(
    pattern = "dyad_duckdb_",
    tmpdir = if (dir.exists(paths$work)) paths$work else paths$orb
  )

  dir.create(
    duckdb_temp_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  on.exit(
    unlink(
      duckdb_temp_dir,
      recursive = TRUE,
      force = TRUE
    ),
    add = TRUE
  )

  DBI::dbExecute(
    con,
    paste(
      "SET temp_directory =",
      DBI::dbQuoteString(
        con,
        normalizePath(
          duckdb_temp_dir,
          winslash = "/",
          mustWork = TRUE
        )
      )
    )
  )

  available_relations <- DBI::dbListTables(
    con
  )

  required_relations <- c(
    "genome_gene_protein",
    "protein_members",
    "protein_count"
  )

  missing_required <- setdiff(
    required_relations,
    available_relations
  )

  if (length(missing_required)) {
    stop(
      "Required ORB relation(s) not found: ",
      paste(missing_required, collapse = ", ")
    )
  }

  specs <- .getDyadHMMERSpecs(
    hmmer_databases
  )

  stale_views <- c(
    "dyad_feature",
    "dyads",
    "genome_dyad",
    "genome_cluster_dyad",
    "member_dyads",
    "dyad_protein_cluster",
    "struct_gene",
    "dyad_struct",
    unlist(
      purrr::map(
        specs,
        ~ c(
          .x$annotation_view,
          .x$dyad_view
        )
      ),
      use.names = FALSE
    )
  )

  purrr::walk(
    unique(stale_views),
    function(view_name) {
      DBI::dbExecute(
        con,
        paste(
          "DROP VIEW IF EXISTS",
          DBI::dbQuoteIdentifier(
            con,
            view_name
          )
        )
      )
    }
  )

  # Each protein member must have at most one CD-HIT representative or something
  # weird is going on
  DBI::dbExecute(
    con,
    "CREATE OR REPLACE VIEW dyad_protein_cluster AS
     SELECT DISTINCT
       CAST(member AS VARCHAR) AS protein,
       CAST(cluster AS VARCHAR) AS cluster
     FROM protein_members
     WHERE member IS NOT NULL
       AND member <> ''
       AND cluster IS NOT NULL
       AND cluster <> ''"
  )

  ambiguous_members <- DBI::dbGetQuery(
    con,
    "SELECT count(*) AS n
     FROM (
       SELECT protein
       FROM dyad_protein_cluster
       GROUP BY protein
       HAVING count(DISTINCT cluster) > 1
     )"
  )$n[[1L]]

  if (ambiguous_members > 0L) {
    stop(
      "CD-HIT membership is ambiguous for ",
      ambiguous_members,
      " protein(s); each protein must map to at most one representative cluster."
    )
  }

  if (file.exists(legacy_dyad_parquet)) {
    unlink(
      legacy_dyad_parquet,
      force = TRUE
    )
  }

  if (file.exists(dyads_parquet)) {
    unlink(
      dyads_parquet,
      force = TRUE
    )
  }

  dyads_sql <- DBI::dbQuoteString(
    con,
    normalizePath(
      dyads_parquet,
      winslash = "/",
      mustWork = FALSE
    )
  )

  DBI::dbExecute(
    con,
    paste0(
      "COPY (",
      "WITH paired AS (",
      "  SELECT DISTINCT ",
      # `protein` means the cluster representative, not a specific member ID.
      # DISTINCT collapses repeated genomes & members into a single cluster pair
      "    pc.cluster AS protein, ",
      "    CAST(REPLACE(g.Gene, '~', '.') AS VARCHAR) AS gene ",
      "  FROM genome_gene_protein g ",
      "  JOIN dyad_protein_cluster pc ",
      "    ON CAST(g.protein_ids AS VARCHAR) = pc.protein ",
      "  WHERE g.protein_ids IS NOT NULL ",
      "    AND g.protein_ids <> '' ",
      "    AND g.Gene IS NOT NULL ",
      "    AND g.Gene <> ''",
      "), ",
      # Orphans are clusters in no paired dyad: a gene cluster whose proteins
      # have no CD-HIT cluster, or a CD-HIT cluster with no gene cluster
      "gene_only AS (",
      "  SELECT DISTINCT ",
      "    CAST(NULL AS VARCHAR) AS protein, ",
      "    CAST(REPLACE(g.Gene, '~', '.') AS VARCHAR) AS gene ",
      "  FROM genome_gene_protein g ",
      "  WHERE g.Gene IS NOT NULL AND g.Gene <> '' ",
      "    AND NOT EXISTS (",
      "      SELECT 1 FROM paired p ",
      "      WHERE p.gene = CAST(REPLACE(g.Gene, '~', '.') AS VARCHAR))",
      "), ",
      "protein_only AS (",
      "  SELECT DISTINCT ",
      "    pc.cluster AS protein, ",
      "    CAST(NULL AS VARCHAR) AS gene ",
      "  FROM dyad_protein_cluster pc ",
      "  WHERE NOT EXISTS (SELECT 1 FROM paired p WHERE p.protein = pc.cluster)",
      ") ",
      "SELECT protein, gene, 'paired' AS dyad_type FROM paired ",
      "UNION ALL ",
      "SELECT protein, gene, 'gene_only' AS dyad_type FROM gene_only ",
      "UNION ALL ",
      "SELECT protein, gene, 'protein_only' AS dyad_type FROM protein_only",
      ") TO ",
      dyads_sql,
      " (FORMAT PARQUET, COMPRESSION ZSTD, COMPRESSION_LEVEL 3, PRESERVE_ORDER false)"
    )
  )

  dyads_view_path <- if (identical(
    normalizePath(
      out_dir,
      mustWork = TRUE
    ),
    normalizePath(
      paths$orb,
      mustWork = TRUE
    )
  )) {
    basename(dyads_parquet)
  } else {
    normalizePath(
      dyads_parquet,
      winslash = "/",
      mustWork = TRUE
    )
  }

  DBI::dbExecute(
    con,
    paste0(
      "CREATE OR REPLACE VIEW dyads AS ",
      "SELECT * FROM read_parquet(",
      DBI::dbQuoteString(
        con,
        dyads_view_path
      ),
      ")"
    )
  )

  empty_dyads <- DBI::dbGetQuery(
    con,
    "SELECT count(*) AS n FROM dyads WHERE protein IS NULL AND gene IS NULL"
  )$n[[1L]]

  if (empty_dyads > 0L) {
    stop(
      empty_dyads,
      " dyad(s) have neither a protein cluster nor a gene cluster."
    )
  }

  DBI::dbExecute(
    con,
    "CREATE OR REPLACE VIEW genome_dyad AS
     SELECT DISTINCT
       CAST(genome_ids AS VARCHAR) AS genome_id,
       CAST(protein_ids AS VARCHAR) AS protein,
       CAST(REPLACE(Gene, '~', '.') AS VARCHAR) AS gene
     FROM genome_gene_protein
     WHERE genome_ids IS NOT NULL
       AND genome_ids <> ''
       AND protein_ids IS NOT NULL
       AND protein_ids <> ''
       AND Gene IS NOT NULL
       AND Gene <> ''"
  )

  # Keep the old protein member + gene cluster observations separate from
  # cluster-pair ID, also needed to avoid assigning member to gene clusters it 
  # never co-occurred with
  DBI::dbExecute(
    con,
    "CREATE OR REPLACE VIEW member_dyads AS
     SELECT DISTINCT
       CAST(protein_ids AS VARCHAR) AS protein,
       CAST(REPLACE(Gene, '~', '.') AS VARCHAR) AS gene
     FROM genome_gene_protein
     WHERE protein_ids IS NOT NULL AND protein_ids <> ''
       AND Gene IS NOT NULL AND Gene <> ''
     UNION
     SELECT pc.protein, CAST(NULL AS VARCHAR) AS gene
     FROM dyad_protein_cluster pc
     JOIN dyads d ON d.protein = pc.cluster
     WHERE d.gene IS NULL"
  )

  DBI::dbExecute(
    con,
    "CREATE OR REPLACE VIEW genome_cluster_dyad AS
     SELECT DISTINCT
       g.genome_id,
       pc.cluster AS protein,
       g.gene
     FROM genome_dyad g
     JOIN dyad_protein_cluster pc ON g.protein = pc.protein
     UNION
     SELECT DISTINCT
       CAST(g.genome_ids AS VARCHAR) AS genome_id,
       CAST(NULL AS VARCHAR) AS protein,
       d.gene
     FROM genome_gene_protein g
     JOIN dyads d
       ON d.protein IS NULL
      AND d.gene = CAST(REPLACE(g.Gene, '~', '.') AS VARCHAR)
     WHERE g.genome_ids IS NOT NULL
       AND g.genome_ids <> ''
     UNION
     SELECT DISTINCT
       CAST(pc.genome_id AS VARCHAR) AS genome_id,
       d.protein,
       CAST(NULL AS VARCHAR) AS gene
     FROM protein_count pc
     JOIN dyads d ON d.protein = CAST(pc.protein AS VARCHAR)
     WHERE d.gene IS NULL
       AND pc.value > 0
       AND pc.genome_id IS NOT NULL
       AND pc.genome_id <> ''"
  )

  created_edge_views <- character()
  dyad_id <- .buildDyadIDSQL()
  compatibility_parts <- c(
    # Cluster-level self-edge; an orphan only has an edge for the side it has
    paste0("SELECT ", dyad_id, " AS dyad, 'protein_cluster:' || protein AS feature FROM dyads WHERE protein IS NOT NULL"),
    paste0("SELECT ", dyad_id, " AS dyad, 'gene:' || gene AS feature FROM dyads WHERE gene IS NOT NULL"),
    # Preserve protein member predictor key. JOIN to member_dyads (not just the
    # protein cluster) so that a member is linked only to genes actually observed.
    # Dyad ID is a pair of clusters & may have several protein member edges
    paste0("SELECT ", .buildDyadIDSQL("pc.cluster", "md.gene"), " AS dyad, 'protein:' || md.protein AS feature FROM member_dyads md JOIN dyad_protein_cluster pc ON md.protein = pc.protein")
  )

  if (
    "struct" %in% additional_feature_scales &&
    "struct" %in% available_relations
  ) {
    DBI::dbExecute(
      con,
      "CREATE OR REPLACE VIEW struct_gene AS
       WITH unique_structs AS (
         SELECT DISTINCT CAST(struct AS VARCHAR) AS struct
         FROM struct
         WHERE value = 1
       )
       SELECT DISTINCT
         s.struct,
         CAST(REPLACE(gene_raw, '~', '.') AS VARCHAR) AS gene
       FROM unique_structs s
       CROSS JOIN UNNEST(
         string_split(REPLACE(s.struct, '.', '-'), '-')
       ) AS t(gene_raw)"
    )

    DBI::dbExecute(
      con,
      "CREATE OR REPLACE VIEW dyad_struct AS
       SELECT
         d.protein,
         d.gene,
         sg.struct AS feature
       FROM dyads d
       JOIN struct_gene sg
         ON d.gene = sg.gene"
    )

    created_edge_views <- c(
      created_edge_views,
      "dyad_struct"
    )

    compatibility_parts <- c(
      compatibility_parts,
      paste0("SELECT ", dyad_id, " AS dyad, 'struct:' || feature AS feature FROM dyad_struct")
    )
  }

  for (database in intersect(
    hmmer_databases,
    additional_feature_scales
  )) {
    spec <- specs[[database]]
    source_relation <- paste0(
      "protein_",
      database
    )

    if (!source_relation %in% available_relations) {
      message(
        "Skipping ",
        database,
        ": ",
        source_relation,
        " was not found in the ORB."
      )
      next
    }

    annotation_view_sql <- DBI::dbQuoteIdentifier(
      con,
      spec$annotation_view
    )
    dyad_view_sql <- DBI::dbQuoteIdentifier(
      con,
      spec$dyad_view
    )
    source_relation_sql <- DBI::dbQuoteIdentifier(
      con,
      source_relation
    )

    DBI::dbExecute(
      con,
      paste0(
        "CREATE OR REPLACE VIEW ",
        annotation_view_sql,
        " AS ",
        "SELECT DISTINCT ",
        "CAST(protein AS VARCHAR) AS cluster, ",
        "CAST(",
        spec$feature_expr,
        " AS VARCHAR) AS feature ",
        "FROM ",
        source_relation_sql,
        " WHERE protein IS NOT NULL ",
        "   AND query_name IS NOT NULL"
      )
    )

    DBI::dbExecute(
      con,
      paste0(
        "CREATE OR REPLACE VIEW ",
        dyad_view_sql,
        " AS ",
        "SELECT d.protein, d.gene, a.feature ",
        "FROM dyads d ",
        # HMMER source relation is keyed by CD-HIT/cluster representative 
        "JOIN ",
        annotation_view_sql,
        " a ON d.protein = a.cluster"
      )
    )

    created_edge_views <- c(
      created_edge_views,
      spec$dyad_view
    )

    compatibility_parts <- c(
      compatibility_parts,
      paste0(
        "SELECT ", dyad_id, " AS dyad, '",
        spec$prefix,
        ":' || feature AS feature FROM ",
        dyad_view_sql
      )
    )
  }

  DBI::dbExecute(
    con,
    paste0(
      "CREATE OR REPLACE VIEW dyad_feature AS ",
      paste(
        compatibility_parts,
        collapse = " UNION ALL "
      )
    )
  )

  if (length(created_edge_views)) {
    available_relations <- unique(c(
      available_relations,
      created_edge_views
    ))
  }

  missing_proteins <- DBI::dbGetQuery(
    con,
    "SELECT count(DISTINCT d.protein) AS n
     FROM member_dyads d
     LEFT JOIN dyad_protein_cluster pc
       ON d.protein = pc.protein
     WHERE pc.protein IS NULL"
  )$n[[1L]]

  if (missing_proteins > 0L) {
    message(
      "Dyad/CD-HIT mapping: ",
      missing_proteins,
      " protein member(s) have no protein_members mapping and therefore are not included in cluster-pair dyads."
    )
  }

  invisible(
    dyads_parquet
  )
}
