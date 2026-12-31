source("src/motifs.R")
m <- network_motifs("build")

# Count every choice of center on each triple and quadruple.
# A triangle also has three wedge centers.
oracle <- function(A, ids) {
    B <- A[ids, ids, drop = FALSE]
    out <- c(sum(B[upper.tri(B)]), 0, 0, 0)
    if (length(ids) >= 3) for (s in combn(seq_along(ids), 3, simplify = FALSE)) {
        tri <- B[s, s]
        for (v in 1:3)
            out[2] <- out[2] + all(tri[v, -v] == 1)
        out[3] <- out[3] + all(tri[upper.tri(tri)] == 1)
    }
    if (length(ids) >= 4) for (s in combn(seq_along(ids), 4, simplify = FALSE)) {
        four <- B[s, s]
        for (v in 1:4)
            out[4] <- out[4] + all(four[v, -v] == 1)
    }
    out
}
reference <- function(G, draws) {
    k <- nrow(draws)
    raw <- t(vapply(seq_len(ncol(draws)), function(j) oracle(G, draws[, j]), numeric(4)))
    result <- raw[, 2:4, drop = FALSE]
    possible <- c(choose(k, 3), choose(k, 3), choose(k, 4))
    for (j in which(possible > 0))
        result[, j] <- result[, j] / possible[j]
    result[raw[, 1] == 0, ] <- NA_real_
    list(raw = raw, moments = result)
}
check <- function(G, draws) {
    ref <- reference(G, draws)
    stopifnot(identical(unname(m$counts(G, draws)), ref$raw),
              identical(unname(m$fixed(G, draws)), ref$moments))
}

# Batch disjoint components to keep the number of processes small.
for (start in seq.int(0L, 1023L, by = 64L)) {
    G <- matrix(0, 320, 320)
    for (i in 0:63) {
        A <- matrix(0, 5, 5)
        A[upper.tri(A)] <- as.integer(intToBits(start + i)[1:10])
        ids <- 5L * i + 1:5
        G[ids, ids] <- A + t(A)
    }
    check(G, matrix(1:320, nrow = 5))
    fours <- do.call(cbind, lapply(0:63, function(i) combn(5L * i + 1:5, 4)))
    check(G, fours)
}
cat("All 1024 labeled five-vertex graphs and their four-vertex subsets passed.\n")

set.seed(58)
G <- matrix(0, 11, 11)
G[upper.tri(G)] <- rbinom(55, 1, 0.35)
G <- G + t(G)
for (k in 1:3) check(G, matrix(1:(k * 3L), nrow = k))
draws <- cbind(1:5, 5:1, 1:5, 7:11)
check(G > 0, draws)
tied <- m$fixed(G, draws)
stopifnot(identical(tied[1, ], tied[2, ]), identical(tied[1, ], tied[3, ]))
stopifnot(all(is.na(m$fixed(matrix(0, 5, 5), matrix(1:4)))))

serial <- function(input, k, reps) {
    set.seed(912)
    draws <- vapply(seq_len(reps), function(j) sample.int(11L, k), integer(k))
    after <- .Random.seed
    next_draw <- sample.int(11L, k)
    ref <- reference(G, draws)
    set.seed(912)
    x <- m$subsample(input, k, reps, keep_draws = TRUE)
    stopifnot(identical(x$draws, draws), identical(.Random.seed, after),
              identical(unname(x$moments), ref$moments),
              identical(x$motif_names, c("v_shape", "triangle", "star3")),
              identical(x$rho, sum(G) / 110), identical(x$b, k),
              identical(m$fixed(input, draws), x$moments),
              identical(.Random.seed, after), identical(sample.int(11L, k), next_draw))
}
serial(G, 3L, 1L)
serial(G > 0, 6L, 30L)
if (requireNamespace("Matrix", quietly = TRUE)) {
    serial(Matrix::Matrix(G, sparse = TRUE), 5L, 30L)
    serial(Matrix::Matrix(G > 0, sparse = TRUE), 5L, 30L)
    edges <- which(G == 1, arr.ind = TRUE)
    serial(Matrix::sparseMatrix(i = edges[, 1], j = edges[, 2], dims = dim(G)), 5L, 30L)
    # Triplet inputs may list a single structural edge more than once.
    ii <- rep(edges[, 1], 2L)
    jj <- rep(edges[, 2], 2L)
    serial(Matrix::sparseMatrix(i = ii, j = jj, repr = "T", dims = dim(G)), 5L, 30L)
    serial(Matrix::sparseMatrix(i = ii, j = jj, x = rep(TRUE, length(ii)),
                                repr = "T", dims = dim(G)), 5L, 30L)
    cat("Sparse double, logical and pattern inputs passed.\n")
} else cat("Matrix unavailable. Sparse checks skipped.\n")
cat("Ties, empty samples, replay, RNG state and next draw passed.\n")

K <- matrix(1, 400, 400)
diag(K) <- 0
for (k in c(216L, 217L, 309L)) {
    product <- suppressWarnings(k * (k - 1L) * (k - 2L) * (k - 3L))
    stopifnot(is.na(product) == (k >= 217L),
              identical(unname(m$subsample(K, k, 1)$moments[1, ]), c(3, 1, 4)))
}
stopifnot(m$counts(K, matrix(1:400))[1, "star3"] == 4202959600)
cat("Denominator and raw count overflow witnesses passed.\n")

reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
bad <- G
bad[1, 2] <- 1 - bad[2, 1]
for (x in list(G[, 1:2], 2 * G, -G, G * NA, diag(11), bad, G + 1i, "x"))
    reject(m$fixed(x, matrix(1:4)))
for (d in list(c(1L, 1L), c(1L, 12L), c(0L, 2L), c(1L, NA_integer_), c(1, 2), integer()))
    reject(m$fixed(G, matrix(d, ncol = 1)))
reject(m$fixed(G, 1:5))
reject(m$fixed(G, matrix(integer(), 4, 0)))
reject(m$subsample(G, 2, 1))
reject(m$subsample(G, 11, 1))
reject(m$subsample(G, 3.5, 1))
reject(m$subsample(G, 4, 0))
reject(m$subsample(G, 4, 2e7))
cat("Invalid graph, draw and batch checks passed.\n")
