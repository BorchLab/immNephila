# immNephila 0.99.5

## Bug fixes

* `matched_background()` drew the same COUNT from both pools and called it
  symmetric matching. It is not symmetric. The target pool in a (donor,
  stratum) cell holds exactly `need` clonotypes, so wherever the background
  could meet the need the target was returned whole while the background,
  holding far more, was thinned. Co-occurrence does not survive thinning at the
  same rate as membership: a clonotype in i cells retained with probability p
  is counted as shared with probability P(Binom(i, p) >= k) but counted at all
  with probability 1 - (1 - p)^i, so the ratio scales as roughly p^-(k-1). The
  direction depends only on which pool is larger, so the same code inflated
  where the background was deeper and deflated where it was shallower. On a
  fixture whose true enrichment is exactly 10 the old code returned 11.1 to
  6,650 as the background pool grew; the new default returns 10 at every size.
  `frac_capped` could not see any of this, because it reports only the
  `avail < need` direction and is exactly 0 while the bias is at its worst, so
  the documentation that named it the health check has been corrected too.
  `scheme = "none"` is now the default: both sides counted whole, abundance
  controlled by standardising the background onto the target's own stratum
  profile. `scheme = "equal_count"` restores the old behaviour for re-deriving
  published numbers and `scheme = "equal_fraction"` is there for comparison;
  both are biased and say so. The estimate is now deterministic, so `B` and
  `seed` do nothing under the default.

* `matched_background()`'s `p_perm` was not a test of donor sharing. It
  compared `r_target` against the spread of the BACKGROUND's own draws, which
  is Monte Carlo noise in a subsample, and with no overlap it pinned to
  1/(B+1) whatever the data said. Under the default scheme it now holds a
  one-sided Fisher exact test on the 2x2 of (shared, not shared) by (target,
  background), and the new `p_method` column says which test produced the
  value so no row is ambiguous. Clonotypes within a donor are correlated, so
  that p bounds counting noise only and is optimistic.

* New columns on `matched_background()`: `f_target_med` and `f_bg_med`, the
  per-cell retention fractions, which are the screen for the defect above;
  `n_bg_used`, `n_shared_target`, `n_shared_bg`, the counts a reader can check
  by hand; `enrichment_lo` and `enrichment_hi`, the Katz 95% interval on the
  log ratio; `r_bg_std` and `enrichment_std`, the abundance-standardised
  reading; and `enrichment_all`, the same ratio with no cell restriction.
  Quote `enrichment` with `enrichment_std` beside it.


* Eight functions that take a `seed` seeded the RNG without restoring the
  caller's stream, so a script that seeded once got a different answer
  depending on whether it called one of them at all. `matched_background()`,
  `purity_loo()`, `family_null()` and `noise_floor()` carried the defect; the
  save-and-restore that `detect_communities()`, `rarefy_counts()`,
  `depth_sensitivity()` and `map_repertoire_distribution()` already had is now
  one internal helper rather than four copies. All eight accept `seed = NULL`
  to draw from the ambient stream. `tests/testthat/test-seed-restore.R`
  asserts the contract on every one: the stream is identical after the call,
  the next draw is the draw the caller would have made, the result is still
  reproducible, and no `.Random.seed` is left behind in a session that had
  none.

* `normalize_v_gene()` now rewrites an Adaptive `TCRB` locus prefix to IMGT's
  `TRB`, so `TCRBV20-01` and `TRBV20-1` are recognised as one gene. The rule
  fires only on `TCR` followed by a locus letter and a segment letter, so
  nothing else beginning with those characters is touched. It also treats a
  comma tie, Adaptive's `TCRBV12-03,TCRBV12-04`, as an ambiguous call under
  every `ambiguous` setting. A comma never appears inside a single gene name,
  so unlike the slash it needs no dual-locus exception. The five TRA/TRD
  dual-locus names are still returned whole.

## New

* `summarize_network()` and `compare_networks()` take `min_block`, the
  smallest block counted by `block_largest_component_fraction`. A block of one
  node has a largest-component share of exactly 1 and nothing to connect, so
  on a graph with many tiny blocks the statistic reads high for a reason that
  has nothing to do with the threshold. Blocks below `min_block` are dropped
  from both terms. The default of `1L` keeps every block and reproduces the
  previous value exactly, which the tests assert.

## Changes

* The `epsilon = NULL` underflow clamp in the Sinkhorn solver is a warning
  rather than a message. It changes what is computed, and
  `suppressMessages()` in a pipeline hid it.

# immNephila 0.99.4

## New: diagnostics

Twelve exported functions, each of which pairs a measurement with the thing it
has to beat. In the immNephila analyses each of them overturned a result that
looked solid without it, and that is the reason they are in the package rather
than in an analysis script.

### Sharing

* `recurrence_spectrum()` pairs the observed cross-donor recurrence curve with
  an exact Poisson-binomial expectation computed within abundance strata, so a
  sharing number is not confounded by how abundant the clonotypes are or how
  deeply each donor was sampled.

* `private_fraction()` the leave-one-out complement, per donor, as both a
  clonotype share and a mass share. These come apart whenever private
  clonotypes differ in size from shared ones. Note that
  `map_repertoire_distribution()`'s `frac_unmatched` is identically zero against
  a reference built from the same donors, so it cannot serve this purpose.

* `matched_background()` the test the spectrum does not provide. Draws a
  comparison set from the same donors and the same abundance strata, with the
  draw size capped SYMMETRICALLY at `min(need, avail)` on both sides, and
  returns `frac_capped` so a thin comparison is visible rather than silent. A
  shared-pool null does not work on repertoire data; this is what replaces it.

* `min_detectable_enrichment()` the smallest enrichment a comparison could have
  seen, `-log(1 - power) / (n * r_bg)`, which is 1.609 / (n * r_bg) at 80%
  power. Report it next to every zero. It is what separates "measured as
  private" from "too few donors to tell".

* `size_stratum()` the abundance strata the three above share.

### Purity

* `cluster_purity()` in-sample purity, returned together with the cluster-size
  distribution because it has a floor of roughly 1/m. A random pairing scores
  0.5103 on the VDJdb benchmark, which beats tcrdist3's published 0.44. The
  published purity-retention tradeoff is partly that floor moving.

* `purity_loo()` the out-of-sample version, where a node is scored on its
  neighbours' labels with itself excluded, against a permutation null that holds
  the graph fixed. The same random pairing scores 0.0207 here and the true
  labelling scores exactly 1.0. The null is a permutation and not an analytic
  marginal because the scored set is degree-selected: the analytic version is
  biased by 27% on real data.

### Controls

* `size_regression()` regresses features on `log10(size + 1)` and returns
  R-squared, slope, Spearman and residual spread per feature. On the immNephila
  subsampling ladder 48 of 52 network features are size proxies at median
  |rho| 0.98.

* `family_null()` a family-wise null for the best feature in a set. Permutes the
  LABEL and leaves the feature matrix untouched, so the correlation structure
  between features is preserved exactly and the null is the distribution of the
  best-of-m statistic. At 33 donors with 9 responders and 53 features the best
  observed AUROC was 0.699 against a null median of 0.704 and a 95th percentile
  of 0.819. A best-of AUROC near 0.79 is what chance produces at that n.

* `constant_cost_control()` builds an edgeless graph on the same nodes truncated
  at the same radius, which IS a constant cost, and runs both through the same
  solver at the same epsilon. This separates what the graph's geometry
  contributes from what the entropic regulariser contributes. On Frischholz2026
  at theta 0.10 the graph and the edgeless control correlate at Pearson 0.9812.
  The constant arm also self-checks the solver, since the exact answer on a
  constant cost c is `c * TV`.

* `epsilon_audit()` places the epsilon in use between the two limits debiased
  Sinkhorn interpolates, `c * TV` as epsilon goes to 0 and `c * ||a-b||^2` as it
  goes to infinity, and labels the regime. These are different statistics, not
  one statistic at two scales. The package default sits nearer the MMD limit
  (Spearman 0.8895) than the transport limit (0.4355).

* `noise_floor()` both resampling constructions with their bias directions.
  `split_half` loses every singleton from the intersection so it reads too far
  apart; `independent_draw` can take the same template twice so it reads too
  close, and that bias grows as the library gets shallower. An observation
  between the two is not resolvable in either direction.


## Breaking changes

Four changes move a returned number or a returned type. Each is listed with
what moves and why the old behaviour was wrong.

* **`epsilon = NULL` now uses one rule for every cost.** `.as_ot_kernel()` had
  two: 5% of the median positive cost for a dense matrix, 5% of the truncation
  radius for an `immNephila_truncated_cost`. Those disagree, so the same
  repertoires gave a truncated/dense distance ratio of 0.6655 at the default
  against 1.0000 at a matched epsilon, and the disagreement reordered which
  samples were nearest (Spearman 0.9231, not 1). Both paths now take 5% of the
  median of the full cost, computed exactly for a truncated cost without
  densifying it: every unstored pair sits at exactly the radius, so the median
  is available in closed form. On a subcritical graph the median *is* the
  radius, so nothing moves there, which covers most repertoire maps. Transport
  numbers computed on a truncated cost from a well-connected graph do move.
  Anything that passed `epsilon` explicitly is unaffected.

* **`detect_communities()` and `chain_partition_consistency()` default to
  `resolution = NULL`, resolving to 0.05 under CPM and 1.0 under modularity.**
  The old flat 1.0 was degenerate by construction: CPM joins two nodes linked
  by weight *w* only when *w > resolution*, and `build_network()` similarity
  weights lie in (0, 1], so any resolution at or above the largest edge weight
  returns one community per node. Verified twice on real data: 351,082
  communities on a 351,082-node subgraph, and 1,813,695 on the 1,813,695-node
  pooled reference. The default is objective-aware rather than a flat 0.05 so
  the modularity path stays bit-identical. Community counts from the default
  move. `summarize_network()` and `compare_networks()` are unaffected, because
  `.detect_communities_internal()` hardcodes modularity, where 1.0 is standard.

* **`build_edge_list()` returns one schema on every path.** `from` and `to` are
  always 1-based integer indices into `sequences`, always with `from < to`, and
  `v_gene` is present exactly when `filter_v = TRUE` and `v_genes` is supplied,
  including on the empty returns. The ungrouped path previously passed the
  distance backend's character endpoints through untouched. **This was a
  correctness bug, not only an inconvenience:** the weight block computes
  `nchar(sequences[edges$from])`, which on character endpoints is a name lookup
  into an unnamed vector and returns NA, so
  `build_edge_list(filter_v = FALSE, weight_mode = "weighted", method =
  "levenshtein")` returned every weight as NA, the graph carried all-NA edge
  weights, and `compute_graph_distances()` then failed with the misleading
  "Edge weights must be positive similarities". The default
  `normalized_levenshtein` was unaffected.

* **`summarize_network()`'s `clustering_coefficient` is deprecated.** It is an
  alias of `global_transitivity`; both are
  `igraph::transitivity(graph, type = "global")`. The value is retained for one
  release so existing readers do not silently get NA, and will be removed in
  0.99.5. Read `global_transitivity`.

Also changed, without moving an existing number: `map_repertoire_distribution()`
names its result by the composite `(sequence, V gene)` key when a V gene is in
use, because the sequence alone was not unique under `filter_v = TRUE` and
indexing by it returned the first matching coordinate rather than the right one.
Sequence-only references keep sequence names. `ref_cdr3` and `ref_v_gene`
attributes hold the components, and positional indexing is always safe.

## Bug fixes (correctness)

* **V gene vocabularies are now checked, and can be normalised.** There was no
  V gene normaliser anywhere in the package. The reference map writes
  `TRBV9-1`; Adaptive immunoSeq archives write `TRBV02-01`. Both
  `build_network(filter_v = TRUE)` and `map_repertoire_distribution(v_col = )`
  matched on the raw string, so across two sources they matched nothing and
  reported it as a result: a cohort against the pooled reference gave 0.0000,
  against 0.0272 after normalising. A silent zero is indistinguishable from a
  biological finding. New `normalize_v_gene()` folds toward IMGT by stripping
  zero-padding, so `TRBV02-01` and `TRBV2-1` agree while `TRBV10-3` is left
  alone. The five dual-locus IMGT names (`TRAV14/DV4`, `TRAV23/DV6`,
  `TRAV29/DV5`, `TRAV36/DV7`, `TRAV38-2/DV8`) survive intact, because the
  slash in a gene's name is distinguished from the slash in an ambiguous call
  by what follows it. `normalize_v = FALSE` everywhere, so no existing edge set
  moves, but the vocabulary check runs unconditionally and warns when the two
  vocabularies barely intersect while they would match after normalisation.
  New `v_vocabulary_overlap()` reports the raw and normalised Jaccard.

* **A distance matrix passed where a similarity matrix is needed is now
  refused.** immApex's `nw` and `sw` aligners require a substitution matrix.
  Passing a distance matrix returned every pair at distance exactly 0, with no
  warning, which is indistinguishable from a perfectly similar cohort.
  `build_edge_list()` now checks that each diagonal entry is the largest in its
  row, which BLOSUM62 and PAM250 satisfy and a distance matrix cannot.

* **`compute_graph_distances()` warns when the cost is nearly constant.** On a
  V-blocked graph `filter_v = TRUE` makes the graph a disjoint union, so a
  geodesic is infinite between blocks and every such pair takes the same
  truncated cost. Measured on the pooled map: 459,972 components, only 2.00% of
  node pairs sharing one, and a ceiling of 8.21% that no threshold can raise.
  Transport against such a cost is close to a total-variation statistic rather
  than an optimal-transport one. The new `same_component_fraction` is attached
  to the result, `cost_truncation()` reports it alongside the share of pairs at
  the radius, and the print method shows both.

* **`repertoire_wasserstein()` sets `epsilon` both ways on every path.** It
  returned epsilon as a list element while `cohort_ot_matrix()` set it as an
  attribute, so `attr(v, "epsilon")` was NULL and silently recorded NA; the
  `method = "exact"` path had no epsilon at all. Both are now set on all
  paths, with `NA_real_` for the exact method.

* **A valid `v_col` or `seq_col` alias is no longer rejected.**
  `.standardize_colnames()` renamed `v` to `v_gene`, after which
  `validate_input()` rejected `v_col = "v"` by naming a column the caller did
  supply. Every alias was affected (`v`, `TRBV`, `v_call`, `v.gene`, `Vgene`,
  `v.segm`, and the sequence-column equivalents), and only under
  `filter_v = TRUE`, so it was silent in the common path. The arguments are now
  canonicalised through the same alias table, which is one shared constant.

* **The achieved marginal error is reported.** `max_iter = 5000` with
  `tol = 1e-6` is unreachable at the small epsilon that the transport regime
  needs, so the warning fired on answers that were fine: the error settled near
  1e-4. `repertoire_wasserstein()` now returns `marginal_error`, and the
  warning quotes it and says whether an error that size matters. `max_iter`
  stays at 5000, because raising it would slow every call to buy a tolerance
  the caller can now see they do not need.

* **Per-call warnings no longer collapse in loops.** `build_network()`'s
  singleton and edge-count warnings are gated on `verbose` and the facts are
  always recorded as the graph attributes `n_singletons` and
  `singleton_fraction`, so a 96-rung subsampling ladder can aggregate instead
  of emitting "There were 50 or more warnings". `constant_cost_control()` and
  `epsilon_audit()` likewise aggregate Sinkhorn non-convergence into one
  warning and an `n_not_converged` column, following `cohort_ot_matrix()`.

* A degenerate partition now warns from one shared message, whichever function
  produced it, and names the cause: a CPM resolution at or above the largest
  edge weight. `multires_paga_features()` no longer warns a second time for the
  same level; its `$degenerate` field carries the consequence.

## New features

* `normalize_v_gene()`, `v_vocabulary_overlap()` and
  `validate_reference_graph()`. The last reads the `samples_key` provenance
  stamp and, on a reference built before 0.99.2, falls back to detecting the
  positive signature of the key-attribution bug: byte-identical `samples` across
  every V-variant of a multi-V sequence. 11.78% of nodes on the pooled map
  carried a borrowed donor set.

* `build_reference_graph()` stamps `samples_key`, `v_normalized`,
  `reference_built_by` and `immNephila_version` on the graph, so a stored `.rds`
  says how its keys were built.

* `cost_truncation()` returns the truncation diagnostics as data:
  `radius`, `n_near`, `frac_near`, `frac_at_radius`, `median_cost` and
  `same_component_fraction`.

* `summarize_network()` adds `largest_block_fraction` and
  `block_largest_component_fraction`. On a blocked graph the global
  `largest_component_fraction` is capped by the largest block's share of the
  nodes, which made a benchmark gate demanding more than 0.5 fail for all 150
  parameter combinations on structural grounds rather than on anything about
  the parameters. The first is that ceiling; the second is the connectivity
  question the global figure cannot answer.

* `build_edge_list(block_by = )` and `build_network(block_by = )` make
  blocking explicit. Passing a non-V vector as `v_genes` already blocked by
  that vector, undocumented, and the manuscript's Phase 2 relied on it. A list
  of vectors runs one pass per element and unions the edge sets, which is how
  an overlapping grouping is expressed: a band admitting one indel is
  `list(len %/% 2L, (len + 1L) %/% 2L)`, and `list(len, len - 1L)` is not one,
  because a constant shift gives the same partition twice. The labelling
  column and vertex attribute are named `block`. Blocking changes what an edge
  means, so the documentation states the measured costs: exact length gives a
  0.2438 component ceiling for 4.7x the comparisons, and a band reaches full
  recovery only at 64% of the unblocked cost.

* `rarefy_counts(reps = )` returns one draw per column instead of making every
  caller write the same loop. The draws are not averaged, because averaging
  belongs after the distance.

* `@examples` on every exported diagnostic.

## Documentation

Four places where the documentation described something the code does not do.

* `coarse = TRUE` changes the transport problem rather than approximating it.
  It needs community-level distributions, so it is different mass over a
  different ground space: Spearman 0.5986 against node-level distances, at 27%
  of their magnitude. `sparse = TRUE` is the option that keeps the sample
  geometry.

* `longitudinal_transport(decompose = TRUE)` needs a between-sample control.
  Its short-range component does not separate same-donor from different-donor
  pairs (Wilcoxon p = 0.1249) and its persistent component tracks plain
  clonotype overlap at Spearman 0.9382.

* `frac_unmatched` cannot measure privateness. Against a reference built from
  the same donors it is identically zero. `private_fraction()` is the
  leave-one-out quantity it is mistaken for.

* `map_repertoire_distribution()` averages occupancy across `rarefy_reps` draws
  before the distance is taken, which tripled nonzero bins from 42.6 to 129.3
  and shortened every distance from 6.0738 to 4.6919. Valid as a point
  estimate, but distances taken at different `rarefy_reps` are not comparable.

Also: `detect_communities()`'s `resolution` guidance no longer recommends
ranges that are degenerate under CPM, and `size_stratum(0)` returning `NA` is
documented as deliberate.

## Validation

1020 assertions, no failures and no warnings. New coverage: V gene
normalisation including every dual-locus name and each ambiguity mode; the
edge-list schema across the `filter_v` by `v_genes` by `return_distances` cross
product; the NA-weight regression on all three unnormalised distance methods;
column-alias acceptance for all six V aliases; distribution-name uniqueness on
a multi-V reference; the exact truncated median against a densified cost; the
degeneracy guard at both `K == 1` and `K == n`; and `block_by` against the
undocumented hack it replaces, with the band's coverage checked pair by pair
against the unblocked edge set.

The manuscript repo's `R/21_verify_diagnostics.R` is the end-to-end acceptance
test: 25 checks against the real cohorts, all passing. Every figure it asserts
is unchanged by this release, including the Frischholz graph at 7,256 nodes and
1,095 edges, which is what confirms that opt-in V normalisation left every edge
set alone.

## Known issues

None open.

Two behaviours are documented rather than changed, and are not defects:
`coarse = TRUE` changes the transport problem rather than approximating it, and
`map_repertoire_distribution()` averages occupancy before the distance when
`rarefy_reps > 1`. Both are stated at the point of use.

### For analyses built on 0.99.3 or earlier

Recompute transport numbers taken on a truncated cost from a well-connected
graph, and community counts that relied on the old default resolution.
Subcritical graphs and explicit resolutions are unaffected. No edge set moves,
because V normalisation defaults to off; re-running with `normalize_v = TRUE`
is a new analysis rather than a correction. A reference graph built before
0.99.2 should be checked with `validate_reference_graph()`.


# immNephila 0.99.3

## Bug fixes (correctness, affects paired-chain graphs)

This closes the `.modulate_weights_alpha()` item listed under Known issues in
0.99.2. It changes edge weights on any paired reference built with a
`seq_col_alpha`, and it changes them most on the edges that should have been
boosted most.

* `build_reference_graph()` passed `sample_map[[seq_col_alpha]]` to
  `.modulate_weights_alpha()`. `sample_map` holds one row per full node (both
  CDR3s and both V genes), while `build_network()` collapses the beta backbone
  onto (beta sequence, beta V gene), so several alpha variants legitimately
  share one vertex and `sample_map` is longer than the vertex set. The alpha
  edge list was built by indexing into that longer vector and then looked up
  against graph vertex indices, so it addressed a different set of things than
  the graph did. On the package's own `make_paired_cohort()` fixture, 7 unique
  (beta, alpha) pairs over 5 unique beta CDR3s, the two vertices that share an
  alpha chain sit at alpha distance exactly 0 and must take the full lambda
  boost. They returned `sim_alpha = 0` and weight 0.7142857 instead of
  `sim_alpha = 1` and weight 0.8571429, because the misaligned lookup found no
  alpha edge and substituted `threshold_alpha`. The modulation was silently
  dropped on exactly the edges it exists for. The alpha annotation is now
  derived in vertex order through the same `match()` index used for the rest of
  the vertex attributes, and is stored on the graph as `V(g)$cdr3_aa_alpha` and
  `V(g)$v_gene_alpha`.

* `.modulate_weights_alpha()` built its pair key with `pmin()` and `pmax()` on
  the raw edge endpoints. `build_edge_list()` returns integer endpoints on the
  `filter_v = TRUE` path and character ones when ungrouped, and `pmin()` on
  character orders lexicographically, so "10" sorted below "9" and the alpha key
  stopped matching the integer key built on the beta side. Endpoints are now
  coerced to integer before the key is built. This bug was reachable only
  through the ungrouped path, which is why it had not surfaced.

## Validation

* `.modulate_weights_alpha()` now checks `alpha_seqs` and `v_genes_alpha`
  against `vcount(g)` and errors with the expected and actual lengths. The old
  behaviour on a length mismatch was to recycle or truncate and return a graph
  whose weights looked plausible, which is how the bug above survived two
  releases.


# immNephila 0.99.2

## Bug fixes (correctness, affects published numbers)

Both fixes change results on any reference built with `filter_v = TRUE`, which
makes the graph a disjoint union of V-gene blocks with one vertex per
(sequence, V gene) pair. Measured on the pooled Huuhtanen2023 map at threshold
0.10 (1,813,695 nodes, 1,599,983 distinct CDR3s): 116,122 CDR3s (7.26%) carry
more than one V gene, spanning 329,834 nodes (18.19%) and 30.73% of count mass.

* `build_reference_graph()` attributed the `samples` vertex attribute by
  `match()` on the sequence alone, while `sample_map` was keyed on
  (sequence, V gene). `match()` returns the first hit, so every V-variant of a
  multi-V sequence inherited the first variant's sample set. 213,712 nodes
  (11.78%) carried a borrowed sample set, and all 116,122 multi-V sequences had
  byte-identical `samples` across their V-variants, which is impossible under
  correct attribution. Any cross-donor recurrence or publicness statistic read
  from `samples` was wrong. Now matched on the full composite key.

* `build_reference_graph()` paired references (`seq_col_alpha` supplied) keyed
  `sample_map` on up to four columns (both CDR3s and both V genes) but matched
  on the beta CDR3 alone, so `cdr3_aa_alpha`, `v_gene_alpha` and `samples` were
  all taken from an arbitrary first row. `build_network()` collapses the beta
  backbone onto (beta sequence, beta V gene), so several alpha variants
  legitimately share one vertex. `samples` is now the union over that beta key,
  and the alpha annotation is the most abundant variant rather than an
  arbitrary one, making it deterministic.

* `map_repertoire_distribution()` documented and accepted `v_col` but never
  used it: the match was `match(patient_seqs, ref_seqs)` on the sequence alone.
  A clonotype's mass was deposited on the first V-variant node, which sits in a
  different V block, hence a different component and a different community. It
  also counted a (sequence, V gene) pair absent from the reference as matched
  whenever the sequence was present, understating `frac_unmatched` and
  `mass_unmatched`. Now matched on (sequence, V gene) whenever both the
  reference and the patient data carry a V gene, and falls back to
  sequence-only otherwise.

## Known issues

* `map_repertoire_distribution()` still sets `names(dist_vec)` from the
  reference sequences, which are not unique when `filter_v = TRUE`. Index the
  result positionally, or pass `membership` to aggregate to communities.

* `.modulate_weights_alpha()` receives `alpha_seqs` positionally from
  `sample_map`, whose row count exceeds the beta-backbone vertex count whenever
  several alpha variants share a beta node. Alpha modulation of edge weights is
  therefore misaligned on such graphs and is not yet fixed.

* `summarize_network()`, `detect_communities()`, `compare_networks()` and
  `chain_partition_consistency()` still default to `resolution = 1.0`, which is
  degenerate under CPM with weights in (0, 1] and returns one community per
  node. Verified: resolution 1.0 on a 351,082-node subgraph returns
  K = 351,082. Pass an explicit resolution.

# immNephila 0.99.1

## Scaling to 100,000+ clones

* `paga_connectivity()`, `build_paga_graph()` and `multires_paga_features()`
  aggregate edges to community pairs with one sparse accumulate. Time and
  memory are O(m + K), down from an interpreted loop over edges plus three
  dense K x K matrices. `paga_connectivity()` gains `sparse = TRUE`.
* `hierarchical_consistency()` (ARI, NMI, VI) works from the non-empty cells
  of the contingency table: O(n) per pair of partitions.
* `compute_graph_distances(coarse = TRUE)` is now implemented. It returns a
  K x K cost between communities (it was validated and ignored before).
* `compute_graph_distances(sparse = TRUE, max_dist = r)` returns a truncated
  node-level cost `min(d, r)` that stores only pairs closer than `r`. The
  pairs come from a new compiled bounded-Dijkstra kernel (Rcpp, OpenMP when
  available, forked workers otherwise).
* The Sinkhorn solver runs on that truncated cost without densifying it: the
  kernel is a sparse matrix plus a constant, so a product costs
  O(nnz + n). `repertoire_wasserstein()`, `cohort_ot_matrix()`,
  `longitudinal_transport()`, `transport_features()` and
  `depth_sensitivity()` accept either cost type.
* `cohort_ot_matrix()` solves pairs in batches (`batch_size`), one
  matrix-matrix product per iteration for the whole batch.
* `class_diversity()` keeps a graph similarity sparse (one sparse
  matrix-vector product).
* `summarize_network()`, `compare_networks()` and `public_hubs()` gain
  `centrality_cutoff`. Above 10,000 nodes betweenness and closeness use paths
  of at most 2 hops, with a message, and the cutoff is returned.
* Functions that would allocate a dense n x n matrix stop first with the
  estimated size and the alternative. `options(immNephila.max_dense_gb = 4)`
  sets the limit.
* New benchmark script `data-raw/benchmark_scaling.R`.

## Breaking changes

* `debias = TRUE` is the default in `repertoire_wasserstein()`,
  `cohort_ot_matrix()` and `longitudinal_transport()`.
* The Sinkhorn divergence is computed from the entropic objective
  `<a, f> + <b, g>`, for which `S(a, a) = 0` and `S >= 0` hold. It was
  computed from the transport cost `<P, C>` and clamped at 0. Debiased values
  change. `<P, C>` is returned as `transport_cost`.
* An `epsilon` small enough to underflow `exp(-cost / epsilon)` is an error.
  It used to cap the cost silently. The default is now `epsilon = NULL`,
  which picks 5% of the median cost and returns the value used (it was
  0.01). Sinkhorn stops on marginal error (`tol`), reports `converged`, and
  warns when it hits `max_iter` (default raised to 5000).
* `multires_paga_features()` default resolutions are `c(0.05, 0.5)`. The old
  top level 5.0 gives one community per node under CPM for any graph with
  similarity weights in (0, 1]. Degenerate levels (K = 1 or K = n) now return
  `NA` features with a warning.
* `compute_graph_distances()` returns a dense base matrix by default
  (`sparse = FALSE`). `sparse = TRUE` used to wrap a fully dense matrix in a
  `Matrix`; it now returns the truncated cost and needs a finite `max_dist`.
  Non-positive edge weights are an error.
* `compute_graph_distances(method = "diffusion")` is an error. It returned
  shortest paths under that name.
* `compare_networks(test = "permutation")` and `n_perm` are errors. They were
  accepted and ignored.
* `class_diversity(similarity = <igraph>)` uses `Z = I + A` with edge weights
  as similarities. The old `exp(-w / threshold)` treated similarity weights
  as distances and gave unconnected clonotypes similarity 1. `threshold` is
  deprecated. `q = 0` uses the general formula `sum(p / Zp)`.
* Betweenness and closeness count hops. Edge weights are similarities and
  were being read as path lengths.
* The Erdos-Renyi expectation in `paga_connectivity()` uses total weight per
  possible pair on weighted graphs, so observed and expected share units.
  The configuration model uses vertex strength.

## New features

* `multires_paga_features(features_only = TRUE)` returns a flat named vector
  of fixed length: 12 features per resolution (15 for paired graphs) plus ARI
  and NMI per pair of resolutions. `seed` makes the partitions reproducible.
* `map_repertoire_distribution()` returns `frac_unmatched`, `mass_unmatched`
  and `n_matched` as attributes. `unmatched_mass()` reads them.
* `detect_communities()` and `chain_partition_consistency()` gain `seed`.

## Bug fixes

* `repertoire_wasserstein(method = "exact")` used two uniform point patterns
  and ignored the input distributions.
* Removed a discarded `paga_connectivity()` call in
  `multires_paga_features()` and an unused per-community pass in
  `build_paga_graph()`. `node_sizes` was never used and is deprecated.
* The stringdist fallback in `build_edge_list()` refuses blocks above 5,000
  sequences instead of starting an all-pairs computation.

# immNephila 0.99.0

## Features

* `build_network()` constructs TCR sequence-similarity networks with binary
  or weighted edges and V-gene partitioning.
* `build_edge_list()` provides low-level edge list computation using
  immApex's C++ distance backend.
* `summarize_network()` computes comprehensive topological summary
  statistics (degree, clustering, centrality, community metrics).
* `compare_networks()` compares topological features between networks.
* `detect_communities()` wraps Leiden/Louvain/walktrap community detection.
* `paga_connectivity()` and `build_paga_graph()` implement PAGA-style
  graph abstraction for hierarchical network representation.
* `multires_paga_features()` extracts topological features at multiple
  resolution levels.
* `class_diversity()` computes Leinster-Cobbold similarity-sensitive
  diversity (generalized Hill numbers).
* `build_reference_graph()` constructs cohort-level reference graphs for
  optimal transport analysis.
* `repertoire_wasserstein()` computes Wasserstein distances between
  repertoire distributions using Sinkhorn approximation or exact methods.
* `longitudinal_transport()` decomposes transport plans into persistent,
  short-range, and long-range components.
* Visualization functions: `plot_network()`, `plot_degree_distribution()`,
  `plot_edge_weight_distribution()`, `plot_paga_graph()`, `plot_transport()`.
* I/O functions: `export_graphml()`, `export_edge_list()`, `read_network()`.
* Utility functions: `filter_network()`, `merge_networks()`.

## Depth / batch-effect robustness

* `repertoire_wasserstein()`, `cohort_ot_matrix()`, and
  `longitudinal_transport()` gain a `debias` argument that returns the
  entropic **Sinkhorn divergence**
  `S = OT_eps(a,b) - 0.5 OT_eps(a,a) - 0.5 OT_eps(b,b)` instead of the raw
  regularized cost. This removes the entropic bias (raw Sinkhorn gives
  `OT_eps(a,a) != 0`, with the bias growing with marginal entropy and thus
  correlating with repertoire depth). `cohort_ot_matrix()` computes each
  sample's self-term once, so debiasing costs `n` extra solves, not `n^2`.
* `rarefy_counts()` subsamples an integer count vector to a common depth via a
  multivariate hypergeometric draw, the standard control for sequencing-depth
  batch effects.
* `map_repertoire_distribution()` gains `rarefy_to` / `rarefy_reps` / `seed`
  to rarefy mapped clonotype counts to a common depth (averaged over draws)
  before building the distribution, and `hill_q` to reweight abundances via
  `p_i^q` (q=1 frequencies, q>1 suppresses the depth-inflated singleton tail,
  q=0 presence/absence).
* `depth_sensitivity()` rarefies a repertoire across a depth ladder and
  measures the OT distance back to its full-depth distribution, returning a
  tidy data.frame (with a fitted `slope`) that quantifies how much of a
  distance is a depth artefact rather than biology.
* `plot_depth_sensitivity()` plots the `depth_sensitivity()` rarefaction
  curve (per-draw points plus the per-depth mean), with the fitted slope as a
  subtitle.

## Performance

* `cohort_ot_matrix()` builds the Sinkhorn kernel `exp(-C / epsilon)` once and
  reuses it across all sample pairs instead of rebuilding it per pair (~2.5x
  faster on the bundled example cohort). Distribution lengths are validated
  once against the cost matrix up front.
* The Sinkhorn solver skips materializing the full transport plan when only the
  scalar distance is requested, recovering it directly as `u' (K * C) v`, and
  builds the plan as an outer-scaled Hadamard product rather than three dense
  matrix products when a plan is returned.
* `longitudinal_transport()` decomposes the transport plan over its nonzero
  off-diagonal entries instead of scanning the full dense matrix.
* `community_epitope()` matches sequences to the reference database with a keyed
  `data.table` join and computes reference-wide counts once instead of per
  community.
* Dual-alpha clonotype expansion in the network builder is vectorized, removing
  per-element vector growth.

All changes preserve numerical results to floating-point tolerance.
