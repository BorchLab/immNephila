# Entropic optimal transport solver.
#
# The solver only ever needs three products with the Gibbs kernel
# K = exp(-C / epsilon): K v, K' u and (K o C) v. A "kernel operator" bundles
# those three closures, so the same Sinkhorn loop runs on a dense K x K cost
# and on a truncated node-level cost that is never densified.

#' Dimension of any accepted cost object
#' @noRd
.cost_n <- function(cost) {
  if (inherits(cost, "immNephila_ot_kernel")) return(cost$n)
  if (inherits(cost, "immNephila_truncated_cost")) return(cost$n)
  d <- dim(cost)
  if (is.null(d) || d[1] != d[2]) {
    stop("`cost_matrix` must be a square matrix or a truncated cost from ",
         "compute_graph_distances(sparse = TRUE).", call. = FALSE)
  }
  d[1]
}
#' Median positive entry of a truncated cost, without densifying it
#'
#' `as.matrix()` on a truncated cost gives `2 * nnz` near values and
#' `2 * (n(n-1)/2 - nnz)` copies of the radius, with the zero diagonal
#' excluded by `> 0`. Every unstored pair sits at exactly the radius and the
#' radius bounds every stored value from above, so the median of that
#' multiset needs only the sorted stored values and a count. This reproduces
#' the dense branch's `stats::median(pos)` exactly, including R's averaging
#' of the two middle order statistics.
#'
#' The compiled kernel emits each unordered pair once and skips the diagonal
#' (`if (w > s)` in src/truncated_distances.cpp), so `length(cost$D@x)` is
#' the count of distinct off-diagonal near pairs.
#'
#' @param cost An `immNephila_truncated_cost`.
#' @return A single positive number.
#' @noRd
.truncated_cost_median <- function(cost) {
  tot <- cost$n * (cost$n - 1) / 2
  if (tot <= 0) return(cost$radius)
  xs <- sort(cost$D@x)
  m <- 2 * tot
  kth <- function(k) {
    i <- ceiling(k / 2)
    if (i <= length(xs)) xs[i] else cost$radius
  }
  0.5 * (kth(m / 2) + kth(m / 2 + 1))
}




#' Build the kernel operator for a cost
#'
#' Dense cost: K and K o C are stored once and reused by every solve.
#'
#' Truncated cost c_ij = min(d_ij, r): with kappa = exp(-r / epsilon), every
#' far pair has kernel value kappa, so
#'   K     = S + kappa * 1 1',      S_ij = exp(-d_ij / eps) - kappa  (near)
#'   K o C = T + kappa * r * 1 1',  T_ij = d_ij exp(-d_ij / eps) - kappa r
#' and a product costs O(nnz + n) instead of O(n^2). The diagonal (d = 0) is
#' handled in closed form: S_ii = 1 - kappa, T_ii = -kappa r.
#'
#' @param cost Dense matrix, `Matrix`, truncated cost, or an existing operator.
#' @param epsilon Entropic regularisation.
#' @return List of class `immNephila_ot_kernel` with `mv`, `tmv`, `cmv`
#'   (each maps an n x P matrix to an n x P matrix), `n`, `epsilon`, `type`
#'   and `symmetric`.
#' @noRd
.as_ot_kernel <- function(cost, epsilon) {
  if (inherits(cost, "immNephila_ot_kernel")) {
    if (!is.null(epsilon) && !isTRUE(all.equal(cost$epsilon, epsilon))) {
      stop("Kernel was built with epsilon = ", cost$epsilon,
           ", not ", epsilon, ".", call. = FALSE)
    }
    return(cost)
  }
  tiny <- 1e-300
  truncated <- inherits(cost, "immNephila_truncated_cost")
  if (!truncated) cost <- as.matrix(cost)

  # Scale of the cost: epsilon only means something relative to it
  if (truncated) {
    c_max <- cost$radius
    # One rule for both cost types: 5% of the median of the full cost. The
    # old rule used the radius here and the median there, which are not
    # comparable, and the two disagreed by a factor of 1.5 on a connected
    # graph and reordered which samples were nearest. On a subcritical
    # graph the median IS the radius, so that case is unchanged.
    c_typ <- .truncated_cost_median(cost)
  } else {
    pos <- cost[is.finite(cost) & cost > 0]
    c_max <- if (length(pos)) max(pos) else 0
    c_typ <- if (length(pos)) stats::median(pos) else 1
  }
  auto_epsilon <- is.null(epsilon)
  if (auto_epsilon) {
    epsilon <- 0.05 * c_typ
    # A well-connected cost can have a median far below its maximum, and 5%
    # of that median can underflow exp(-cost / epsilon). Erroring here would
    # be an error about an argument the caller never passed, so clamp and
    # say so instead.
    if (c_max / epsilon > 700) {
      epsilon <- c_max / 500
      # A warning, not a message: this silently changes what is computed, and
      # suppressMessages() in a pipeline would hide it. The caller has to be
      # able to see that the epsilon it got is not the one the rule names.
      warning("5% of the median cost (", signif(0.05 * c_typ, 3),
              ") would underflow exp(-cost / epsilon) against a maximum ",
              "cost of ", signif(c_max, 3), ". Using epsilon = ",
              signif(epsilon, 3), ". Pass `epsilon` to override.",
              call. = FALSE)
    }
  }
  if (!is.numeric(epsilon) || length(epsilon) != 1 || !(epsilon > 0)) {
    stop("`epsilon` must be a single positive number, or NULL for 5% of ",
         "the median cost.", call. = FALSE)
  }
  # exp(-700) is about the smallest positive double. Below that the kernel
  # entry becomes 0, which acts like a smaller cost and corrupts the result.
  if (c_max / epsilon > 700) {
    stop("`epsilon = ", signif(epsilon, 3), "` is too small for a cost of up ",
         "to ", signif(c_max, 3), ": exp(-cost / epsilon) underflows to 0, ",
         "which silently caps the cost at ", signif(700 * epsilon, 3),
         ". Use `epsilon >= ", signif(c_max / 700, 3), "`, or ",
         "`epsilon = NULL` for 5% of the median cost (",
         signif(0.05 * c_typ, 3), ").", call. = FALSE)
  }

  if (truncated) {
    n <- cost$n
    r <- cost$radius
    kappa <- exp(-r / epsilon)
    D <- cost$D
    near_k <- exp(-D@x / epsilon)
    S <- D
    S@x <- near_k - kappa
    Tm <- D
    Tm@x <- D@x * near_k - kappa * r
    far <- function(V) rep(colSums(V), each = n)
    op <- list(
      mv = function(V) {
        as.matrix(S %*% V) + (1 - kappa) * V + kappa * far(V)
      },
      cmv = function(V) {
        as.matrix(Tm %*% V) - kappa * r * V + kappa * r * far(V)
      },
      type = "truncated", symmetric = TRUE, kappa = kappa, cost = cost
    )
    op$tmv <- op$mv
  } else {
    C <- cost
    n <- nrow(C)
    .check_dense(n, n, n_matrices = 3,
                 what = "Dense Sinkhorn (cost, kernel and their product)",
                 hint = paste("Use a community-level cost",
                              "(`coarse = TRUE`) or a truncated cost",
                              "(`sparse = TRUE`)."))
    K <- exp(-C / epsilon)
    K[!is.finite(K) | K == 0] <- tiny
    KC <- K * C
    op <- list(
      mv = function(V) K %*% V,
      tmv = function(U) crossprod(K, U),
      cmv = function(V) KC %*% V,
      type = "dense", symmetric = isSymmetric(unname(C)), K = K, C = C
    )
  }
  op$n <- n
  op$epsilon <- epsilon
  class(op) <- "immNephila_ot_kernel"
  op
}


#' Batched Sinkhorn
#'
#' Solves P independent problems that share one kernel. Scalings are stored
#' as n x P matrices, so each iteration is two matrix-matrix products
#' (BLAS-3 for a dense kernel) instead of 2P matrix-vector products.
#'
#' The coupling is P = diag(u) K diag(v). Iterations stop when the L1 error
#' of the column marginal, sum_j |v_j (K'u)_j - b_j|, is below `tol` for every
#' problem. The row marginal is exact after each u update.
#'
#' Two values are returned per problem:
#'   cost = <P, C>                               (the "sharp" transport cost)
#'   dual = <a, f> + <b, g>,  f = -eps log(Kv),  g = -eps log(K'u)
#' `dual` is the entropic objective OT_eps = <P, C> + eps KL(P | a x b) at the
#' optimum. The Sinkhorn divergence is defined on `dual`, not on `cost`.
#'
#' @param op Kernel operator.
#' @param A,B n x P matrices whose columns are probability vectors.
#' @return List with `U`, `V`, `cost`, `dual`, `err` (length P), `iter` and
#'   `converged`.
#' @noRd
.sinkhorn_solve <- function(op, A, B, max_iter = 5000, tol = 1e-6) {
  tiny <- 1e-300
  eps <- op$epsilon
  V <- matrix(1, nrow(A), ncol(A))
  KV <- pmax(as.matrix(op$mv(V)), tiny)
  U <- A / KV
  converged <- FALSE
  iter <- 0L
  for (iter in seq_len(max_iter)) {
    KtU <- pmax(as.matrix(op$tmv(U)), tiny)
    err <- colSums(abs(V * KtU - B))
    if (all(is.finite(err)) && max(err) < tol) {
      converged <- TRUE
      break
    }
    V <- B / KtU
    KV <- pmax(as.matrix(op$mv(V)), tiny)
    U <- A / KV
  }
  if (!converged) {
    KtU <- pmax(as.matrix(op$tmv(U)), tiny)
    err <- colSums(abs(V * KtU - B))
  }
  list(
    U = U, V = V,
    cost = colSums(U * as.matrix(op$cmv(V))),
    dual = -eps * (colSums(A * log(KV)) + colSums(B * log(KtU))),
    err = err, iter = iter, converged = converged
  )
}


#' Batched symmetric Sinkhorn for the self terms OT_eps(a, a)
#'
#' With b = a and a symmetric kernel the optimal scalings coincide (u = v),
#' and the averaged fixed point u <- sqrt(u * a / (K u)) converges in a
#' handful of iterations. Falls back to the general solver for a
#' non-symmetric cost.
#' @return List with `dual` (OT_eps(a_p, a_p) for each column), `cost`, `U`,
#'   `V`, `err`, `iter` and `converged`.
#' @noRd
.sinkhorn_self <- function(op, A, max_iter = 5000, tol = 1e-6) {
  if (!isTRUE(op$symmetric)) {
    return(.sinkhorn_solve(op, A, A, max_iter = max_iter, tol = tol))
  }
  tiny <- 1e-300
  U <- sqrt(A)
  converged <- FALSE
  iter <- 0L
  for (iter in seq_len(max_iter)) {
    KU <- pmax(as.matrix(op$mv(U)), tiny)
    err <- colSums(abs(U * KU - A))
    if (all(is.finite(err)) && max(err) < tol) {
      converged <- TRUE
      break
    }
    U <- sqrt(U * A / KU)
  }
  KU <- pmax(as.matrix(op$mv(U)), tiny)
  list(U = U, V = U,
       cost = colSums(U * as.matrix(op$cmv(U))),
       dual = -2 * op$epsilon * colSums(A * log(KU)),
       err = colSums(abs(U * KU - A)), iter = iter, converged = converged)
}


#' Sinkhorn divergence from the three entropic objectives
#'
#' S = OT_eps(a, b) - (OT_eps(a, a) + OT_eps(b, b)) / 2. Values that are
#' negative only within solver tolerance are set to 0. A materially negative
#' value is returned as is with a warning, because it means the kernel is not
#' positive definite for this cost and epsilon, or the solver did not
#' converge. It is not clamped away.
#' @noRd
.sinkhorn_divergence <- function(ot_ab, ot_aa, ot_bb, warn = TRUE) {
  s <- ot_ab - 0.5 * ot_aa - 0.5 * ot_bb
  slack <- 1e-6 * pmax(1, abs(ot_ab))
  bad <- is.finite(s) & s < -slack
  if (warn && any(bad)) {
    warning(sum(bad), " Sinkhorn divergence value(s) are negative (min ",
            signif(min(s[bad]), 3), "). Check convergence, or raise ",
            "`epsilon`.", call. = FALSE)
  }
  s[is.finite(s) & s < 0 & !bad] <- 0
  s
}


# --- Transport plans --------------------------------------------------------
#
# A dense plan is a base matrix. A plan on a truncated cost is stored as
#   near : sparse matrix of the flows on near pairs (same pattern as the cost)
#   diag : flows that stay in place
#   u, v, kappa : every far pair (i, j) carries kappa * u_i * v_j
# so far flows are known exactly without storing n^2 numbers.

#' Build the plan for one solved problem
#' @noRd
.sinkhorn_plan <- function(op, u, v, a, b) {
  if (op$type == "dense") {
    plan <- (u * op$K) * rep(v, each = op$n)
    plan[!is.finite(plan)] <- 0
    return(plan)
  }
  Dg <- methods::as(op$cost$D, "generalMatrix")
  ri <- Dg@i + 1L
  cj <- rep(seq_len(op$n), diff(Dg@p))
  near <- Dg
  near@x <- u[ri] * exp(-Dg@x / op$epsilon) * v[cj]
  structure(
    list(near = near, diag = u * v, u = u, v = v, kappa = op$kappa,
         radius = op$cost$radius, n = op$n, row = a, col = b,
         near_cost = Dg@x, near_i = ri, near_j = cj),
    class = "immNephila_sparse_plan"
  )
}

#' @exportS3Method print immNephila_sparse_plan
print.immNephila_sparse_plan <- function(x, ...) {
  near_mass <- sum(x$near@x)
  stay <- sum(x$diag)
  cat("immNephila sparse transport plan\n")
  cat(strrep("-", 32), "\n")
  cat("Nodes:", format(x$n, big.mark = ","), "\n")
  cat("Mass staying in place:", signif(stay, 4), "\n")
  cat("Mass on near pairs:", signif(near_mass, 4), "\n")
  cat("Mass on far pairs:", signif(max(0, sum(x$row) - stay - near_mass), 4),
      "\n")
  invisible(x)
}

#' @exportS3Method dim immNephila_sparse_plan
dim.immNephila_sparse_plan <- function(x) c(x$n, x$n)

#' @exportS3Method as.matrix immNephila_sparse_plan
as.matrix.immNephila_sparse_plan <- function(x, ...) {
  .check_dense(x$n, x$n, what = "Densifying a sparse transport plan")
  m <- x$kappa * outer(x$u, x$v)
  m[cbind(x$near_i, x$near_j)] <- x$near@x
  diag(m) <- x$diag
  m
}

#' Row and column sums of a plan
#' @noRd
.plan_marginals <- function(plan) {
  if (inherits(plan, "immNephila_sparse_plan")) {
    list(row = plan$row, col = plan$col)
  } else {
    list(row = rowSums(plan), col = colSums(plan))
  }
}

#' Plan entries at given (i, j) positions
#' @noRd
.plan_lookup <- function(plan, i, j) {
  if (!inherits(plan, "immNephila_sparse_plan")) return(plan[cbind(i, j)])
  out <- plan$kappa * plan$u[i] * plan$v[j]
  is_diag <- i == j
  out[is_diag] <- plan$diag[i[is_diag]]
  key <- (plan$near_j - 1) * plan$n + plan$near_i
  hit <- match((j - 1) * plan$n + i, key)
  found <- !is.na(hit) & !is_diag
  out[found] <- plan$near@x[hit[found]]
  out
}

#' Split a plan into mass that stays, moves a short way, or moves far
#'
#' @param threshold Cost at or below which a flow counts as short range.
#'   NULL means the median positive cost for a dense plan, and "every near
#'   pair" for a sparse plan (far pairs are long range by construction).
#' @noRd
.plan_decompose <- function(plan, cost, threshold = NULL) {
  if (inherits(plan, "immNephila_sparse_plan")) {
    persistent <- sum(plan$diag)
    is_short <- if (is.null(threshold)) {
      rep(TRUE, length(plan$near_cost))
    } else {
      plan$near_cost <= threshold
    }
    short_range <- sum(plan$near@x[is_short])
    total <- sum(plan$row)
    long_range <- max(0, total - persistent - short_range)
    if (is.null(threshold)) threshold <- plan$radius
  } else {
    cost_mat <- as.matrix(cost)
    if (is.null(threshold)) {
      threshold <- stats::median(cost_mat[cost_mat > 0])
    }
    stay <- diag(plan)
    persistent <- sum(stay)
    near <- cost_mat <= threshold
    short_range <- sum(plan[near]) - sum(stay[diag(near)])
    long_range <- sum(plan[!near]) - sum(stay[!diag(near)])
  }
  list(persistent = persistent, short_range = short_range,
       long_range = long_range, threshold = threshold)
}

#' Entropy, largest flow and number of active flows of a plan
#'
#' For a sparse plan the far block is kappa * u v' minus the entries on the
#' near pattern, so its sums have closed forms:
#'   sum_ij phi(kappa u_i v_j)
#'     = kappa [log2(kappa) su sv + sv sum(u log2 u) + su sum(v log2 v)]
#' with phi(p) = p log2 p, su = sum(u), sv = sum(v).
#' @noRd
.plan_stats <- function(plan, active = 1e-10) {
  if (!inherits(plan, "immNephila_sparse_plan")) {
    return(c(flow_entropy = shannon_entropy(as.vector(plan)),
             max_flow = max(plan), n_active_flows = sum(plan > active)))
  }
  u <- plan$u
  v <- plan$v
  kap <- plan$kappa
  phi <- function(p) ifelse(p > 0, p * log2(p), 0)
  xlog <- function(x) sum(ifelse(x > 0, x * log2(x), 0))
  su <- sum(u)
  sv <- sum(v)

  # kappa * u_i * v_j on the stored pattern (near pairs and the diagonal):
  # what the rank-one term would put there, to be removed from the far sums
  shadow <- c(kap * u[plan$near_i] * v[plan$near_j], kap * u * v)
  stored <- c(plan$near@x, plan$diag)

  all_phi <- (kap * su) * sv * log2(kap) + (kap * sv) * xlog(u) +
    (kap * su) * xlog(v)
  sum_phi <- all_phi - sum(phi(shadow)) + sum(phi(stored))
  total <- (kap * su) * sv - sum(shadow) + sum(stored)
  entropy <- -sum_phi / total + log2(total)

  # Far pairs above the activity threshold: count u_i v_j > active / kappa
  v_sorted <- sort(v)
  lim <- (active / kap) / u[u > 0]
  n_all <- sum(length(v) - findInterval(lim, v_sorted))
  n_active <- n_all - sum(shadow > active) + sum(stored > active)

  # Largest far flow: search the largest scalings, skipping stored positions
  top_u <- utils::head(order(-u), 50)
  top_v <- utils::head(order(-v), 50)
  cand <- expand.grid(i = top_u, j = top_v)
  key <- (plan$near_j - 1) * plan$n + plan$near_i
  is_far <- cand$i != cand$j &
    is.na(match((cand$j - 1) * plan$n + cand$i, key))
  far_max <- if (any(is_far)) {
    max(kap * u[cand$i[is_far]] * v[cand$j[is_far]])
  } else {
    0
  }

  c(flow_entropy = entropy, max_flow = max(stored, far_max),
    n_active_flows = n_active)
}


#' Count Sinkhorn non-convergence across a loop instead of warning per call
#'
#' `cohort_ot_matrix()` aggregates into an `n_not_converged` attribute, which
#' is the right behaviour: a sweep over 406 sample pairs otherwise emits up to
#' 406 warnings and R collapses them to "There were 50 or more warnings",
#' which hides every one. This gives the one-pair-at-a-time callers the same
#' behaviour by catching the classed condition
#' `immNephila_sinkhorn_nonconvergence` that `repertoire_wasserstein()`
#' signals.
#'
#' @param expr An expression that may call `repertoire_wasserstein()` many
#'   times.
#' @return A list with `value` and `n_not_converged`.
#' @noRd
.collect_nonconvergence <- function(expr) {
  n_bad <- 0L
  worst <- 0
  val <- withCallingHandlers(
    expr,
    immNephila_sinkhorn_nonconvergence = function(w) {
      n_bad <<- n_bad + 1L
      invokeRestart("muffleWarning")
    }
  )
  if (n_bad > 0) {
    warning(n_bad, " of the Sinkhorn solves in this call did not reach the ",
            "marginal-error tolerance. Read `n_not_converged` for the count ",
            "and raise `max_iter` or `epsilon` if it matters.",
            call. = FALSE)
  }
  list(value = val, n_not_converged = n_bad)
}
