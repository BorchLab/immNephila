## Code to generate the nephila_paired_example dataset
## Generates realistic paired-chain (alpha+beta) TCR repertoire data
set.seed(123)

aas <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
         "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

# V gene pools with frequencies
trbv_genes <- c("TRBV5-1", "TRBV7-2", "TRBV12-3", "TRBV20-1", "TRBV28",
                "TRBV6-1", "TRBV9", "TRBV11-2", "TRBV14", "TRBV19")
trbv_freq <- c(0.15, 0.12, 0.10, 0.10, 0.08, 0.08, 0.08, 0.10, 0.10, 0.09)

trav_genes <- c("TRAV1-2", "TRAV12-1", "TRAV8-3", "TRAV21", "TRAV26-1",
                "TRAV5", "TRAV13-1", "TRAV9-2", "TRAV17", "TRAV38-1")
trav_freq <- c(0.12, 0.11, 0.10, 0.10, 0.09, 0.09, 0.09, 0.10, 0.10, 0.10)

# CDR3 generators
generate_beta_template <- function(len = NULL) {
  if (is.null(len)) len <- sample(12:17, 1)
  middle_len <- len - 4
  middle <- paste0(sample(aas, middle_len, replace = TRUE), collapse = "")
  paste0("CAS", middle, "F")
}

generate_alpha_template <- function(len = NULL) {
  if (is.null(len)) len <- sample(11:15, 1)
  middle_len <- len - 4
  middle <- paste0(sample(aas, middle_len, replace = TRUE), collapse = "")
  paste0("CAV", middle, "F")
}

mutate_cdr3 <- function(template, n_mutations = 1) {
  chars <- strsplit(template, "")[[1]]
  mutable <- 4:(length(chars) - 1)
  if (length(mutable) < n_mutations) n_mutations <- length(mutable)
  pos <- sample(mutable, n_mutations)
  chars[pos] <- sample(aas, n_mutations, replace = TRUE)
  paste0(chars, collapse = "")
}

generate_cluster <- function(size, template) {
  seqs <- character(size)
  seqs[1] <- template
  for (i in seq_len(size - 1) + 1) {
    n_mut <- sample(1:2, 1)
    seqs[i] <- mutate_cdr3(template, n_mutations = n_mut)
  }
  unique(seqs)
}

generate_counts <- function(n) {
  raw <- ceiling(rexp(n, rate = 0.3))
  pmax(raw, 1L)
}

# Public cluster templates (shared across patients)
n_public <- 6
public_beta_templates <- vapply(seq_len(n_public), function(i) {
  generate_beta_template(sample(13:15, 1))
}, character(1))
public_alpha_templates <- vapply(seq_len(n_public), function(i) {
  generate_alpha_template(sample(12:14, 1))
}, character(1))
public_trbv <- sample(trbv_genes, n_public, replace = TRUE, prob = trbv_freq)
public_trav <- sample(trav_genes, n_public, replace = TRUE, prob = trav_freq)

# Design: 5 patients, 2 timepoints
patients <- paste0("patient_0", 1:5)
groups <- c("stable", "stable", "stable", "rejection", "rejection")

all_rows <- list()
row_idx <- 1

for (p in seq_along(patients)) {
  patient_id <- patients[p]
  group <- groups[p]

  # Private cluster templates per patient
  n_private <- sample(6:10, 1)
  priv_beta <- vapply(seq_len(n_private), function(i) generate_beta_template(), character(1))
  priv_alpha <- vapply(seq_len(n_private), function(i) generate_alpha_template(), character(1))
  priv_trbv <- sample(trbv_genes, n_private, replace = TRUE, prob = trbv_freq)
  priv_trav <- sample(trav_genes, n_private, replace = TRUE, prob = trav_freq)

  for (tp in c("pre", "post")) {
    cdr3_beta <- character(0)
    v_beta <- character(0)
    cdr3_alpha <- character(0)
    v_alpha <- character(0)

    # Overlap logic
    if (tp == "pre") {
      use_private <- seq_len(n_private)
    } else {
      overlap_frac <- if (group == "stable") 0.5 else 0.2
      n_keep <- max(1, round(n_private * overlap_frac))
      use_private <- sample(n_private, n_keep)
    }

    # Private clusters
    for (i in use_private) {
      cl_size <- sample(3:6, 1)
      b_seqs <- generate_cluster(cl_size, priv_beta[i])
      a_seqs <- generate_cluster(cl_size, priv_alpha[i])
      # Match lengths (clusters may differ due to uniqueness)
      n <- min(length(b_seqs), length(a_seqs))
      cdr3_beta <- c(cdr3_beta, b_seqs[seq_len(n)])
      v_beta <- c(v_beta, rep(priv_trbv[i], n))
      cdr3_alpha <- c(cdr3_alpha, a_seqs[seq_len(n)])
      v_alpha <- c(v_alpha, rep(priv_trav[i], n))
    }

    # New clusters for post
    if (tp == "post") {
      n_new <- sample(3:6, 1)
      for (i in seq_len(n_new)) {
        bt <- generate_beta_template()
        at <- generate_alpha_template()
        cl_size <- sample(3:5, 1)
        b_seqs <- generate_cluster(cl_size, bt)
        a_seqs <- generate_cluster(cl_size, at)
        n <- min(length(b_seqs), length(a_seqs))
        cdr3_beta <- c(cdr3_beta, b_seqs[seq_len(n)])
        v_beta <- c(v_beta, rep(sample(trbv_genes, 1, prob = trbv_freq), n))
        cdr3_alpha <- c(cdr3_alpha, a_seqs[seq_len(n)])
        v_alpha <- c(v_alpha, rep(sample(trav_genes, 1, prob = trav_freq), n))
      }
    }

    # Public clusters
    n_pub_use <- sample(3:5, 1)
    pub_idx <- sample(n_public, n_pub_use)
    for (i in pub_idx) {
      cl_size <- sample(2:4, 1)
      b_seqs <- generate_cluster(cl_size, public_beta_templates[i])
      a_seqs <- generate_cluster(cl_size, public_alpha_templates[i])
      n <- min(length(b_seqs), length(a_seqs))
      cdr3_beta <- c(cdr3_beta, b_seqs[seq_len(n)])
      v_beta <- c(v_beta, rep(public_trbv[i], n))
      cdr3_alpha <- c(cdr3_alpha, a_seqs[seq_len(n)])
      v_alpha <- c(v_alpha, rep(public_trav[i], n))
    }

    # Singletons
    n_sing <- sample(5:10, 1)
    for (i in seq_len(n_sing)) {
      cdr3_beta <- c(cdr3_beta, generate_beta_template())
      v_beta <- c(v_beta, sample(trbv_genes, 1, prob = trbv_freq))
      cdr3_alpha <- c(cdr3_alpha, generate_alpha_template())
      v_alpha <- c(v_alpha, sample(trav_genes, 1, prob = trav_freq))
    }

    counts <- generate_counts(length(cdr3_beta))
    sid <- paste0(patient_id, "_", tp)

    all_rows[[row_idx]] <- data.frame(
      cdr3_aa_beta = cdr3_beta,
      v_gene_beta = v_beta,
      cdr3_aa_alpha = cdr3_alpha,
      v_gene_alpha = v_alpha,
      count = as.integer(counts),
      sample_id = sid,
      timepoint = tp,
      group = group,
      stringsAsFactors = FALSE
    )
    row_idx <- row_idx + 1
  }
}

nephila_paired_example <- do.call(rbind, all_rows)
rownames(nephila_paired_example) <- NULL

cat("Dataset dimensions:", nrow(nephila_paired_example), "x",
    ncol(nephila_paired_example), "\n")
cat("Samples:", length(unique(nephila_paired_example$sample_id)), "\n")
cat("Unique beta CDR3s:", length(unique(nephila_paired_example$cdr3_aa_beta)), "\n")
cat("Unique alpha CDR3s:", length(unique(nephila_paired_example$cdr3_aa_alpha)), "\n")

usethis::use_data(nephila_paired_example, overwrite = TRUE)
