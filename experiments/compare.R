# Optional check against the separately installed serial R reference.
# Run from the checkout after compiling build/motifs.
suppressPackageStartupMessages(library(Matrix))
stopifnot(as.character(packageVersion("netsubsamp")) == "1.0.0")
loadNamespace("netsubsamp") |> invisible()
source("src/motifs.R")
m <- network_motifs("build")

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(762389)
n <- 238L
random <- matrix(rbinom(n * n, 1L, 0.15), n, n)
random[lower.tri(random, diag = TRUE)] <- 0
random <- random + t(random)
complete <- matrix(1, 218, 218)
diag(complete) <- 0
graphs <- list(empty = matrix(0, 6, 6), complete = complete,
               dense = random, sparse = Matrix(random, sparse = TRUE))
cases <- data.frame(graph = c("empty", "complete", "complete", "dense",
                              "dense", "dense", "sparse", "sparse"),
                    b = c(4L, 216L, 217L, 3L, 9L, 217L, 33L, 223L),
                    reps = c(5L, 5L, 3L, 59L, 51L, 4L, 95L, 4L))

compare <- function(name, b, reps, seed) {
    g <- graphs[[name]]
    set.seed(seed)
    ref <- netsubsamp::subsample_moments(g, b, reps, parallel = FALSE)
    after <- .Random.seed
    following <- runif(9)

    set.seed(seed)
    result <- m$subsample(g, b, reps, keep_draws = TRUE)
    replay <- m$fixed(g, result$draws)
    stopifnot(identical(after, .Random.seed), identical(following, runif(9)),
              identical(result$moments, replay), identical(result$rho, ref$rho),
              identical(result$b, ref$b), identical(result$motif_names, ref$motif_names))

    # Reconstruct the serial sequence separately. The reference returns no IDs.
    set.seed(seed)
    expected <- vapply(seq_len(reps), function(i) sample(nrow(g), b), integer(b))
    stopifnot(identical(expected, result$draws), identical(after, .Random.seed))
    stopifnot(identical(replay[, 1:2], ref$moments[, 1:2]))
    lost <- is.na(ref$moments[, 3]) & is.finite(replay[, 3])
    stopifnot(identical(replay[!lost, , drop = FALSE],
                        ref$moments[!lost, , drop = FALSE]))
    if (name == "complete") {
        stopifnot(all(replay == matrix(c(3, 1, 4), reps, 3, byrow = TRUE)))
    }
    data.frame(seed = seed, graph = name, vertices = nrow(g), size = b,
               draws = reps, repeated = sum(duplicated(replay)),
               edgeless = sum(is.na(replay[, 1])), reference_star_missing = sum(lost),
               same_rng = identical(after, .Random.seed))
}

rows <- list()
for (seed in c(774898L, 893271L)) {
    for (i in seq_len(nrow(cases))) {
        x <- cases[i, ]
        rows[[length(rows) + 1L]] <- compare(x$graph, x$b, x$reps, seed)
    }
}
write.csv(do.call(rbind, rows), stdout(), row.names = FALSE, quote = FALSE)
