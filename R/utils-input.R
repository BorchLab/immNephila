# Input extraction and standardization utilities
# Handles Seurat, SingleCellExperiment, combineTCR/combineBCR lists,
# data.frames, and data.tables as input to immNephila functions.

#' Extract immune repertoire data from diverse input types
#'
#' Accepts Seurat objects, SingleCellExperiment objects, the output of
#' \code{scRepertoire::combineTCR()} / \code{scRepertoire::combineBCR()},
#' or a plain data.frame. Uses \code{immApex::getIR()} to extract CDR3
#' sequences and V(D)J gene segments from single-cell objects and
#' scRepertoire lists.
#'
#' @param input A data.frame, data.table, Seurat object,
#'   SingleCellExperiment object, or a list from
#'   \code{combineTCR()}/\code{combineBCR()}.
#' @param chains Chain type for extraction from single-cell or
#'   scRepertoire objects: \code{"TRB"} (default), \code{"TRA"},
#'   \code{"Heavy"}, or \code{"Light"}.
#' @param group.by Optional metadata column name for grouping (passed to
#'   \code{immApex::getIR()}). When extracting from single-cell objects,
#'   this column from the cell-level metadata is carried forward as the
#'   sample identifier.
#'
#' @return A data.frame with standardised column names: \code{cdr3_aa},
#'   \code{v_gene}, and optionally \code{count}, \code{sample_id}, plus
#'   any extra metadata columns present in the source.
#' @noRd
.extract_input <- function(input,
                           chains = "TRB",
                           group.by = NULL) {

    # ----- Seurat or SingleCellExperiment ------------------------------------
    if (inherits(input, "Seurat") ||
        inherits(input, "SingleCellExperiment")) {
        ir_data <- immApex::getIR(
            input.data = input,
            chains = chains,
            sequence.type = "aa",
            group.by = group.by
        )
        # getIR with group.by returns a list split by group
        if (is.list(ir_data) && !is.data.frame(ir_data)) {
            ir_data <- .combine_grouped_ir(ir_data, group.by)
        }
        df <- .standardize_colnames(as.data.frame(ir_data))
        return(df)
    }

    # ----- combineTCR / combineBCR list (list of data.frames) ----------------
    if (is.list(input) && !is.data.frame(input)) {
        ir_data <- immApex::getIR(
            input.data = input,
            chains = chains,
            sequence.type = "aa",
            group.by = group.by
        )
        if (is.list(ir_data) && !is.data.frame(ir_data)) {
            ir_data <- .combine_grouped_ir(ir_data, group.by)
        }
        df <- .standardize_colnames(as.data.frame(ir_data))
        return(df)
    }

    # ----- data.frame / data.table -------------------------------------------
    if (is.data.frame(input)) {
        return(.standardize_colnames(as.data.frame(input)))
    }

    stop("Unsupported input type: ", paste(class(input), collapse = "/"),
         ". Expected a data.frame, Seurat object, ",
         "SingleCellExperiment object, or combineTCR/combineBCR list.",
         call. = FALSE)
}


#' Combine grouped getIR output into a single data.frame
#'
#' When \code{immApex::getIR()} is called with \code{group.by}, it
#' returns a list split by the grouping variable. This helper row-binds
#' the list elements back together, preserving the group identity as a
#' column named \code{sample_id}.
#'
#' @param ir_list Named list of data.frames from getIR.
#' @param group.by The name of the grouping column used.
#' @return A single data.frame with a \code{sample_id} column.
#' @noRd
.combine_grouped_ir <- function(ir_list, group.by = NULL) {
    nms <- names(ir_list)
    for (i in seq_along(ir_list)) {
        if (!is.data.frame(ir_list[[i]])) next
        # If getIR already has the group column, keep it;
        # otherwise add sample_id from list names
        if (is.null(group.by) || !group.by %in% names(ir_list[[i]])) {
            ir_list[[i]][["sample_id"]] <- nms[i]
        }
    }
    do.call(rbind, ir_list)
}


#' Standardise column names to immNephila conventions
#'
#' Maps alternative column names (from immApex getIR, scRepertoire,
#' AIRR format, or common usage) to the canonical column names used
#' throughout immNephila.
#'
#' @param df A data.frame.
#' Canonical column names and the aliases that map onto them
#'
#' One source of truth, shared by `.standardize_colnames()`, which renames
#' columns, and `.canonical_col()`, which renames the *arguments* that point
#' at them. Keeping them apart is what let `build_network()` reject a
#' `v_col = "v"` whose column it had already renamed to `v_gene`.
#' @noRd
.IMMN_COL_MAP <- list(
        cdr3_aa   = c("cdr3_aa", "CDR3b", "cdr3", "CDR3.beta",
                       "cdr3b", "CDR3_beta", "junction_aa",
                       "CDR3.aa", "cdr3_b_aa"),
        v_gene    = c("v_gene", "v", "TRBV", "v_call", "v.gene",
                       "Vgene", "v_gene_beta", "v.segm"),
        cdr3_aa_alpha = c("cdr3_aa_alpha", "CDR3a", "cdr3a",
                           "CDR3.alpha", "CDR3_alpha",
                           "junction_aa_alpha", "cdr3_a_aa"),
        v_gene_alpha  = c("v_gene_alpha", "TRAV", "v_call_alpha",
                           "v.gene.alpha", "Vgene_alpha"),
        cdr3_aa_beta  = c("cdr3_aa_beta", "CDR3b_paired", "cdr3b_paired",
                           "CDR3.beta.paired", "junction_aa_beta",
                           "cdr3_b_aa_paired"),
        v_gene_beta   = c("v_gene_beta", "TRBV_paired", "v_call_beta",
                           "v.gene.beta", "Vgene_beta"),
        d_gene    = c("d_gene", "d", "TRBD", "d_call"),
        j_gene    = c("j_gene", "j", "TRBJ", "j_call"),
        c_gene    = c("c_gene", "c", "TRBC", "c_call"),
        count     = c("count", "counts", "clone_count", "cloneCount",
                       "frequency", "Frequency", "clonotype_count"),
        umi_alpha = c("umi_alpha", "UMI_alpha", "umi_a", "UMI_a"),
        umi_beta  = c("umi_beta", "UMI_beta", "umi_b", "UMI_b"),
        sample_id = c("sample_id", "sample.id", "patient",
                       "sample", "donor", "Sample"),
        barcode   = c("barcode", "cell_id", "cell.id")
)


#' Resolve a user-supplied column name to its canonical form
#'
#' `.standardize_colnames()` runs before validation and renames e.g. `v` to
#' `v_gene`, so a caller's `v_col = "v"` then named a column that no longer
#' existed and validation rejected it by name. This maps the argument through
#' the same table. A name already present in the data is returned untouched,
#' which matters when the data carries both an alias and its canonical name:
#' `.standardize_colnames()` deliberately does not rename in that case.
#'
#' @param name A column name, or NULL, or a length-2 vector in paired mode.
#' @param df The standardised data.
#' @return The canonical name where one applies, else `name` unchanged.
#' @noRd
.canonical_col <- function(name, df) {
    if (is.null(name)) return(NULL)
    nms <- names(df)
    vapply(name, function(nm) {
        if (is.na(nm) || nm %in% nms) return(nm)
        for (canonical in names(.IMMN_COL_MAP)) {
            if (nm %in% .IMMN_COL_MAP[[canonical]] && canonical %in% nms) {
                return(canonical)
            }
        }
        nm
    }, character(1), USE.NAMES = FALSE)
}


#' Standardise column names to the canonical set
#'
#' @param df A data.frame.
#' @return The same data.frame with column names remapped.
#' @noRd
.standardize_colnames <- function(df) {
    col_map <- .IMMN_COL_MAP

    current <- colnames(df)
    new_names <- current
    all_canonicals <- names(col_map)

    for (canonical in all_canonicals) {
        # Skip if the canonical name already exists
        if (canonical %in% current) next
        for (alt in col_map[[canonical]]) {
            idx <- which(current == alt)
            if (length(idx) > 0) {
                # Don't rename if this alternative is itself a canonical name
                # that exists in the data (e.g., don't rename "v_gene_beta"
                # to "v_gene" when "v_gene_beta" is its own canonical and
                # paired-chain columns are present)
                if (alt %in% all_canonicals && alt %in% current) next
                new_names[idx[1]] <- canonical
                break
            }
        }
    }

    colnames(df) <- new_names
    df
}


#' Extract paired-chain data from single-cell or scRepertoire input
#'
#' Calls \code{immApex::getIR()} separately for the alpha and beta
#' (or heavy and light) chains, then merges by barcode into a wide-format
#' data.frame with columns for both chains. Metadata from single-cell
#' objects is carried forward for use in downstream analyses (e.g.,
#' community analysis, PAGA partitions).
#'
#' @param input A Seurat object, SingleCellExperiment object, or a list
#'   from \code{combineTCR()}/\code{combineBCR()}.
#' @param chains A length-2 character vector specifying which chains to
#'   pair, e.g. \code{c("TRA", "TRB")} or \code{c("Heavy", "Light")}.
#' @param group.by Optional metadata column name for grouping/sample ID.
#' @param meta_cols Character vector of additional metadata column names
#'   to carry forward from the single-cell object. When \code{NULL}
#'   (the default), common columns like cluster labels and cell type
#'   annotations are auto-detected. Set to \code{character(0)} to skip.
#'
#' @return A data.frame with columns \code{cdr3_aa_alpha},
#'   \code{v_gene_alpha}, \code{cdr3_aa_beta}, \code{v_gene_beta},
#'   \code{barcode}, and any requested metadata columns. Rows with
#'   missing data on either chain are retained (as NA) so downstream
#'   functions can filter as needed.
#' @noRd
.extract_paired_input <- function(input,
                                  chains = c("TRA", "TRB"),
                                  group.by = NULL,
                                  meta_cols = NULL) {

    if (length(chains) != 2) {
        stop("`chains` must be length 2 for paired extraction ",
             "(e.g., c('TRA', 'TRB')).", call. = FALSE)
    }

    chain_alpha <- chains[1]
    chain_beta  <- chains[2]

    # --- Extract each chain via getIR ---
    ir_alpha <- immApex::getIR(
        input.data = input,
        chains = chain_alpha,
        sequence.type = "aa"
    )
    ir_beta <- immApex::getIR(
        input.data = input,
        chains = chain_beta,
        sequence.type = "aa"
    )

    # Handle grouped (list) returns
    if (is.list(ir_alpha) && !is.data.frame(ir_alpha)) {
        ir_alpha <- .combine_grouped_ir(ir_alpha, group.by)
    }
    if (is.list(ir_beta) && !is.data.frame(ir_beta)) {
        ir_beta <- .combine_grouped_ir(ir_beta, group.by)
    }

    ir_alpha <- as.data.frame(ir_alpha)
    ir_beta  <- as.data.frame(ir_beta)

    # Standardise column names on each chain individually
    ir_alpha <- .standardize_colnames(ir_alpha)
    ir_beta  <- .standardize_colnames(ir_beta)

    # Rename to alpha/beta suffixed columns
    alpha_rename <- c(cdr3_aa = "cdr3_aa_alpha", v_gene = "v_gene_alpha",
                      d_gene = "d_gene_alpha", j_gene = "j_gene_alpha",
                      c_gene = "c_gene_alpha")
    beta_rename <- c(cdr3_aa = "cdr3_aa_beta", v_gene = "v_gene_beta",
                     d_gene = "d_gene_beta", j_gene = "j_gene_beta",
                     c_gene = "c_gene_beta")

    for (old in names(alpha_rename)) {
        if (old %in% names(ir_alpha)) {
            names(ir_alpha)[names(ir_alpha) == old] <- alpha_rename[old]
        }
    }
    for (old in names(beta_rename)) {
        if (old %in% names(ir_beta)) {
            names(ir_beta)[names(ir_beta) == old] <- beta_rename[old]
        }
    }

    # Keep only relevant columns for each chain
    alpha_keep <- intersect(
        names(ir_alpha),
        c("barcode", "cdr3_aa_alpha", "v_gene_alpha",
          "d_gene_alpha", "j_gene_alpha", "c_gene_alpha")
    )
    beta_keep <- intersect(
        names(ir_beta),
        c("barcode", "cdr3_aa_beta", "v_gene_beta",
          "d_gene_beta", "j_gene_beta", "c_gene_beta")
    )

    ir_alpha <- ir_alpha[, alpha_keep, drop = FALSE]
    ir_beta  <- ir_beta[, beta_keep, drop = FALSE]

    # Merge by barcode (full outer join to keep cells with only one chain)
    if ("barcode" %in% names(ir_alpha) && "barcode" %in% names(ir_beta)) {
        paired <- merge(ir_alpha, ir_beta, by = "barcode", all = TRUE)
    } else {
        # If no barcode, fall back to row-wise cbind (same order assumed)
        paired <- cbind(ir_alpha, ir_beta)
    }

    # --- Carry forward metadata from single-cell objects ---
    if (inherits(input, "Seurat") ||
        inherits(input, "SingleCellExperiment")) {
        meta <- immApex:::.grabMeta(input)

        # Auto-detect useful metadata columns if not specified
        if (is.null(meta_cols)) {
            # Include group.by plus common annotation columns
            candidate_cols <- c(group.by, "cluster", "seurat_clusters",
                                "celltype", "cell_type", "CellType",
                                "orig.ident", "Phase", "nCount_RNA",
                                "nFeature_RNA")
            meta_cols <- intersect(candidate_cols, names(meta))
        }

        if (length(meta_cols) > 0 && "barcode" %in% names(paired)) {
            # Add barcode to meta if not present
            if (!"barcode" %in% names(meta)) {
                meta$barcode <- rownames(meta)
            }
            meta_subset <- meta[, c("barcode", meta_cols), drop = FALSE]
            meta_subset <- meta_subset[!duplicated(meta_subset$barcode), ]
            paired <- merge(paired, meta_subset, by = "barcode", all.x = TRUE)
        }
    }

    # Add sample_id from group.by if available
    if (!is.null(group.by) && group.by %in% names(paired) &&
        !"sample_id" %in% names(paired)) {
        paired$sample_id <- paired[[group.by]]
    }

    paired
}


#' Resolve a single chain identifier to a paired-chain vector
#'
#' Maps a single chain name (e.g., \code{"TRB"}) to the corresponding
#' alpha+beta pair (e.g., \code{c("TRA", "TRB")}). If already length 2,
#' returns as-is.
#'
#' @param chains Character vector of length 1 or 2.
#' @return Character vector of length 2: c(alpha/light, beta/heavy).
#' @noRd
.resolve_paired_chains <- function(chains) {
    if (length(chains) == 2) return(chains)
    chain_pairs <- list(
        TRA   = c("TRA", "TRB"),
        TRB   = c("TRA", "TRB"),
        Heavy = c("Light", "Heavy"),
        Light = c("Light", "Heavy"),
        IGH   = c("IGL", "IGH"),
        IGL   = c("IGL", "IGH")
    )
    if (chains %in% names(chain_pairs)) {
        return(chain_pairs[[chains]])
    }
    stop("Cannot resolve paired chains from '", chains,
         "'. Provide a length-2 vector, e.g., c('TRA', 'TRB').",
         call. = FALSE)
}


#' Check whether input requires getIR extraction
#'
#' Returns TRUE for Seurat, SingleCellExperiment, or scRepertoire
#' list objects.
#'
#' @param input Any R object.
#' @return Logical.
#' @noRd
.needs_extraction <- function(input) {
    inherits(input, "Seurat") ||
        inherits(input, "SingleCellExperiment") ||
        (is.list(input) && !is.data.frame(input))
}
