#' Build a multilayer network of TCR interactions
#'
#' @description This function constructs a multilayer graph representing
#' interactions between T-cell receptors (TCRs), Human Leukocyte Antigens (HLAs),
#' and peptides. This function is adapted from `immApex::buildNetwork` and
#' extends it with multilayer support and additional weighting schemes.
#'
#' @param x A data frame or similar object containing TCR, HLA, and peptide information.
#' @param tcr_col The name of the column containing the TCR sequences to use for distance and motif calculations.
#' @param hla_col The name of the column containing the HLA types.
#' @param peptide_col The name of the column containing the peptide sequences.
#' @param layers A character vector specifying the layers to build.
#'   Options include "tcr_tcr", "tcr_hla", and "tcr_pep".
#' @param weights A character vector specifying the weighting schemes to use for edges in the "tcr_tcr" layer.
#'   Options include "edit" (edit distance), "motif", and "aa_property".
#' @param thresholds A named list of numeric thresholds for filtering edges based on weights.
#'   For "edit", this is the edit distance (e.g., `list(edit = 1)`).
#'   For "aa_property", this is the maximum allowed difference in the property (e.g., `list(aa_property = 0.1)`).
#' @param aa_property The amino acid property to use for weighting. Defaults to "hydrophobicity".
#'   See `Peptides::aaComp` for available properties.
#'
#' @return An igraph object representing the multilayer network.
#' @export
#'
#' @importFrom igraph graph_from_data_frame make_empty_graph
#' @importFrom immApex buildNetwork calculateMotif
#' @importFrom utils combn
#' @importFrom stats dist
#' @importFrom Peptides hydrophobicity
#'
#' @examples
#' # Example usage (to be added)
build_multilayer_network <- function(x,
                                     tcr_col = "TCR_beta",
                                     hla_col = "HLA",
                                     peptide_col = "peptide",
                                     layers = c("tcr_tcr", "tcr_hla", "tcr_pep"),
                                     weights = c("edit"),
                                     thresholds = list(edit = 1),
                                     aa_property = "hydrophobicity") {

  # Input validation and data preparation
  if (inherits(x, "Seurat") || inherits(x, "SingleCellExperiment")) {
    x <- immApex::getIR(x)
  }
  if (!is.data.frame(x)) stop("`x` must be a data frame, Seurat, or SingleCellExperiment object.")
  if (!tcr_col %in% names(x)) stop("`tcr_col` not found in `x`.")
  x[[tcr_col]] <- as.character(x[[tcr_col]])
  if (hla_col %in% names(x)) x[[hla_col]] <- as.character(x[[hla_col]])
  if (peptide_col %in% names(x)) x[[peptide_col]] <- as.character(x[[peptide_col]])


  all_edges <- list()
  node_list <- list()

  # TCR nodes are always needed if we have TCR-based layers
  if (any(c("tcr_tcr", "tcr_hla", "tcr_pep") %in% layers)) {
    tcr_nodes <- unique(x[[tcr_col]])
    node_list[["TCR"]] <- data.frame(name = tcr_nodes, type = "TCR")
  }

  # TCR-TCR Layer
  if ("tcr_tcr" %in% layers) {
    tcr_nodes <- unique(x[[tcr_col]]) # Recalculate here to be safe

    # Edit distance weights
    if ("edit" %in% weights) {
      edit_threshold <- thresholds$edit %||% 1
      edge_list_edit <- immApex::buildNetwork(
        input.sequences = tcr_nodes,
        threshold = edit_threshold,
        output = "edges"
      )
      if (nrow(edge_list_edit) > 0) {
        # Map indices back to TCR sequences
        edge_list_edit$from <- tcr_nodes[as.integer(edge_list_edit$from)]
        edge_list_edit$to <- tcr_nodes[as.integer(edge_list_edit$to)]

        names(edge_list_edit)[names(edge_list_edit) == "dist"] <- "weight"
        edge_list_edit$layer <- "tcr_tcr"
        edge_list_edit$type <- "edit_distance"
        all_edges[["edit"]] <- edge_list_edit
      }
    }

    # Motif weights
    if ("motif" %in% weights) {
        message("Calculating shared motifs...")
        motifs <- immApex::calculateMotif(tcr_nodes, motif.lengths = 4, min.depth = 2)
        if (nrow(motifs) > 0) {
            motif_list <- split(motifs$motif, motifs$motif)
            tcr_by_motif <- lapply(motif_list, function(m) {
                which(sapply(tcr_nodes, grepl, pattern = m, fixed = TRUE))
            })

            shared_tcr_pairs <- do.call(rbind, lapply(tcr_by_motif, function(indices) {
                if (length(indices) > 1) {
                    t(utils::combn(indices, 2))
                }
            }))

            if (!is.null(shared_tcr_pairs) && nrow(shared_tcr_pairs) > 0) {
                edge_df <- as.data.frame(shared_tcr_pairs)
                edge_df_sorted <- t(apply(edge_df, 1, sort))
                edge_counts <- as.data.frame(table(paste(edge_df_sorted[,1], edge_df_sorted[,2], sep="-")))

                if(nrow(edge_counts) > 0) {
                    edge_pairs <- do.call(rbind, strsplit(as.character(edge_counts$Var1), "-"))
                    edge_list_motif <- data.frame(
                        from = tcr_nodes[as.integer(edge_pairs[,1])],
                        to = tcr_nodes[as.integer(edge_pairs[,2])],
                        weight = edge_counts$Freq
                    )
                    edge_list_motif$layer <- "tcr_tcr"
                    edge_list_motif$type <- "shared_motif"
                    all_edges[["motif"]] <- edge_list_motif
                }
            }
        }
    }

    # Amino acid property weights
    if ("aa_property" %in% weights) {
        message("Calculating amino acid property similarity...")
        prop_threshold <- thresholds$aa_property %||% 0.1

        tcr_props <- sapply(tcr_nodes, Peptides::hydrophobicity, scale = "KyteDoolittle")

        dist_matrix <- as.matrix(stats::dist(tcr_props))
        edge_list_prop <- which(dist_matrix <= prop_threshold, arr.ind = TRUE)

        if(nrow(edge_list_prop) > 0) {
            edge_list_prop <- as.data.frame(edge_list_prop)
            edge_list_prop <- edge_list_prop[edge_list_prop$row < edge_list_prop$col, ]

            if(nrow(edge_list_prop) > 0) {
                edge_list_aa <- data.frame(
                    from = tcr_nodes[edge_list_prop$row],
                    to = tcr_nodes[edge_list_prop$col],
                    weight = dist_matrix[as.matrix(edge_list_prop)]
                )
                edge_list_aa$layer <- "tcr_tcr"
                edge_list_aa$type <- "aa_property"
                all_edges[["aa_property"]] <- edge_list_aa
            }
        }
    }

    # Embedding weights
    if ("embed" %in% weights) {
        message("Embedding support is a placeholder and not fully implemented.")
    }
  }

  # TCR-HLA Layer
  if ("tcr_hla" %in% layers) {
    if (!hla_col %in% names(x)) stop("`hla_col` not found in `x` for 'tcr_hla' layer.")

    hla_nodes <- unique(x[[hla_col]])
    node_list[["HLA"]] <- data.frame(name = hla_nodes, type = "HLA")

    edge_list_hla <- as.data.frame(table(x[, c(tcr_col, hla_col)]))
    names(edge_list_hla) <- c("from", "to", "weight")
    edge_list_hla <- edge_list_hla[edge_list_hla$weight > 0, ]

    if (nrow(edge_list_hla) > 0) {
      edge_list_hla$layer <- "tcr_hla"
      edge_list_hla$type <- "co-occurrence"
      all_edges[["tcr_hla"]] <- edge_list_hla
    }
  }

  # TCR-Peptide Layer
  if ("tcr_pep" %in% layers) {
    if (!peptide_col %in% names(x)) stop("`peptide_col` not found in `x` for 'tcr_pep' layer.")

    pep_nodes <- unique(x[[peptide_col]])
    node_list[["Peptide"]] <- data.frame(name = pep_nodes, type = "Peptide")

    edge_list_pep <- as.data.frame(table(x[, c(tcr_col, peptide_col)]))
    names(edge_list_pep) <- c("from", "to", "weight")
    edge_list_pep <- edge_list_pep[edge_list_pep$weight > 0, ]

    if (nrow(edge_list_pep) > 0) {
      edge_list_pep$layer <- "tcr_pep"
      edge_list_pep$type <- "co-occurrence"
      all_edges[["tcr_pep"]] <- edge_list_pep
    }
  }

  if (length(all_edges) == 0) {
    message("No edges were created with the given parameters.")
    return(igraph::make_empty_graph(directed = FALSE))
  }

  final_edge_list <- do.call(rbind, all_edges)
  all_nodes <- do.call(rbind, node_list)
  all_nodes <- all_nodes[!duplicated(all_nodes$name), ]

  g <- igraph::graph_from_data_frame(d = final_edge_list, vertices = all_nodes, directed = FALSE)
  return(g)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
