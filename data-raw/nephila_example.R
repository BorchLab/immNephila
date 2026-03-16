## Code to generate the nephila_example dataset
## Generates realistic TCR beta CDR3 sequences with cluster structure
set.seed(42)

aas <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
         "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

# Realistic V gene pool with frequencies
v_genes <- c("TRBV5-1", "TRBV7-2", "TRBV12-3", "TRBV20-1", "TRBV28",
             "TRBV6-1", "TRBV9", "TRBV11-2", "TRBV14", "TRBV19")
v_freq <- c(0.15, 0.12, 0.10, 0.10, 0.08, 0.08, 0.08, 0.10, 0.10, 0.09)

# Generate a "template" CDR3 and then mutate it to create cluster members
generate_template <- function(len = NULL) {
  if (is.null(len)) len <- sample(12:17, 1)
  middle_len <- len - 4
  middle <- paste0(sample(aas, middle_len, replace = TRUE), collapse = "")
  paste0("CAS", middle, "F")
}

mutate_cdr3 <- function(template, n_mutations = 1) {
  chars <- strsplit(template, "")[[1]]
  # Only mutate internal positions (not CAS or final F)
  mutable <- 4:(length(chars) - 1)
  if (length(mutable) < n_mutations) n_mutations <- length(mutable)
  pos <- sample(mutable, n_mutations)
  chars[pos] <- sample(aas, n_mutations, replace = TRUE)
  paste0(chars, collapse = "")
}

# Generate clusters: a template + variants within 1-2 edits
generate_cluster <- function(size, template = NULL) {
  if (is.null(template)) template <- generate_template()
  seqs <- character(size)
  seqs[1] <- template
  for (i in seq_len(size - 1) + 1) {
    n_mut <- sample(1:2, 1)
    seqs[i] <- mutate_cdr3(template, n_mutations = n_mut)
  }
  unique(seqs)
}

# Generate power-law counts
generate_counts <- function(n) {
  raw <- ceiling(rexp(n, rate = 0.3))
  pmax(raw, 1L)
}

# Create shared "public" cluster templates across patients
n_public_templates <- 8
public_templates <- vapply(seq_len(n_public_templates), function(i) {
  generate_template(sample(13:15, 1))
}, character(1))
public_vgenes <- sample(v_genes, n_public_templates, replace = TRUE,
                         prob = v_freq)

# Patients and design
patients <- paste0("patient_0", 1:5)
groups <- c("stable", "stable", "stable", "rejection", "rejection")
timepoints <- c("pre", "post")

all_rows <- list()
row_idx <- 1

for (p in seq_along(patients)) {
  patient_id <- patients[p]
  group <- groups[p]

  # Generate 8-12 private cluster templates per patient
  n_private_clusters <- sample(8:12, 1)
  private_templates <- vapply(seq_len(n_private_clusters), function(i) {
    generate_template()
  }, character(1))
  private_vgenes <- sample(v_genes, n_private_clusters, replace = TRUE,
                            prob = v_freq)

  # Pre timepoint: use private + public clusters
  pre_seqs <- character(0)
  pre_vgenes <- character(0)

  # Private clusters (3-8 members each)
  for (i in seq_len(n_private_clusters)) {
    cl_size <- sample(3:8, 1)
    cl_seqs <- generate_cluster(cl_size, private_templates[i])
    pre_seqs <- c(pre_seqs, cl_seqs)
    pre_vgenes <- c(pre_vgenes, rep(private_vgenes[i], length(cl_seqs)))
  }

  # Public clusters (2-4 members each from shared templates)
  n_pub_use <- sample(4:7, 1)
  pub_idx <- sample(n_public_templates, n_pub_use)
  for (i in pub_idx) {
    cl_size <- sample(2:4, 1)
    cl_seqs <- generate_cluster(cl_size, public_templates[i])
    pre_seqs <- c(pre_seqs, cl_seqs)
    pre_vgenes <- c(pre_vgenes, rep(public_vgenes[i], length(cl_seqs)))
  }

  # Add some fully random singletons (10-15)
  n_singletons <- sample(10:15, 1)
  singleton_seqs <- vapply(seq_len(n_singletons), function(i) {
    generate_template()
  }, character(1))
  singleton_vgenes <- sample(v_genes, n_singletons, replace = TRUE,
                              prob = v_freq)
  pre_seqs <- c(pre_seqs, singleton_seqs)
  pre_vgenes <- c(pre_vgenes, singleton_vgenes)

  pre_counts <- generate_counts(length(pre_seqs))
  sample_id_pre <- paste0(patient_id, "_pre")

  all_rows[[row_idx]] <- data.frame(
    cdr3_aa = pre_seqs,
    v_gene = pre_vgenes,
    count = as.integer(pre_counts),
    sample_id = sample_id_pre,
    timepoint = "pre",
    group = group,
    stringsAsFactors = FALSE
  )
  row_idx <- row_idx + 1

  # Post timepoint
  if (group == "stable") {
    overlap_frac <- 0.5
  } else {
    overlap_frac <- 0.2
  }

  # Keep some pre-clusters and add new ones
  n_keep <- round(n_private_clusters * overlap_frac)
  keep_idx <- sample(n_private_clusters, n_keep)

  post_seqs <- character(0)
  post_vgenes <- character(0)

  # Kept clusters (may have slight mutations)
  for (i in keep_idx) {
    cl_size <- sample(3:6, 1)
    cl_seqs <- generate_cluster(cl_size, private_templates[i])
    post_seqs <- c(post_seqs, cl_seqs)
    post_vgenes <- c(post_vgenes, rep(private_vgenes[i], length(cl_seqs)))
  }

  # New clusters for post
  n_new_clusters <- sample(5:9, 1)
  for (i in seq_len(n_new_clusters)) {
    tmpl <- generate_template()
    cl_size <- sample(3:7, 1)
    cl_seqs <- generate_cluster(cl_size, tmpl)
    vg <- sample(v_genes, 1, prob = v_freq)
    post_seqs <- c(post_seqs, cl_seqs)
    post_vgenes <- c(post_vgenes, rep(vg, length(cl_seqs)))
  }

  # Public clusters in post too
  n_pub_post <- sample(3:6, 1)
  pub_idx_post <- sample(n_public_templates, n_pub_post)
  for (i in pub_idx_post) {
    cl_size <- sample(2:4, 1)
    cl_seqs <- generate_cluster(cl_size, public_templates[i])
    post_seqs <- c(post_seqs, cl_seqs)
    post_vgenes <- c(post_vgenes, rep(public_vgenes[i], length(cl_seqs)))
  }

  # Singletons
  n_sing_post <- sample(8:12, 1)
  sing_seqs <- vapply(seq_len(n_sing_post), function(i) {
    generate_template()
  }, character(1))
  sing_vg <- sample(v_genes, n_sing_post, replace = TRUE, prob = v_freq)
  post_seqs <- c(post_seqs, sing_seqs)
  post_vgenes <- c(post_vgenes, sing_vg)

  post_counts <- generate_counts(length(post_seqs))
  sample_id_post <- paste0(patient_id, "_post")

  all_rows[[row_idx]] <- data.frame(
    cdr3_aa = post_seqs,
    v_gene = post_vgenes,
    count = as.integer(post_counts),
    sample_id = sample_id_post,
    timepoint = "post",
    group = group,
    stringsAsFactors = FALSE
  )
  row_idx <- row_idx + 1
}

nephila_example <- do.call(rbind, all_rows)
rownames(nephila_example) <- NULL

cat("Dataset dimensions:", nrow(nephila_example), "x", ncol(nephila_example), "\n")
cat("Samples:", length(unique(nephila_example$sample_id)), "\n")
cat("Unique CDR3s:", length(unique(nephila_example$cdr3_aa)), "\n")

usethis::use_data(nephila_example, overwrite = TRUE)
