# Can we repeat the same draws and continue the original random stream?
source("src/motifs.R")
m <- network_motifs("build")
g <- matrix(0, 6, 6)
g[1, 2:4] <- 1
g[2, 3] <- 1
g <- g + t(g)
h <- g
h[2, 3] <- h[3, 2] <- 0

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(42)
x <- m$subsample(g, b = 4L, N_sub = 10L, keep_draws = TRUE)
after <- .Random.seed
first <- m$fixed(g, x$draws)
second <- m$fixed(h, x$draws)
counts <- m$counts(h, x$draws)
stopifnot(identical(first, x$moments), identical(after, .Random.seed))
following <- sample.int(6L, 4L)

set.seed(42)
ids <- replicate(10L, sample.int(6L, 4L))
stopifnot(identical(ids, x$draws), identical(after, .Random.seed),
          identical(following, sample.int(6L, 4L)))
cat("10 draws, replay and next draw matched\n")
cat("draws containing both ends of the removed edge: ",
    sum(apply(ids, 2, function(d) all(c(2L, 3L) %in% d))), "\n", sep = "")
cat("edgeless draws after removal: ", sum(counts[, "edges"] == 0), "\n", sep = "")
cat("unchanged rows including ties: ",
    sum(vapply(seq_len(nrow(first)),
               function(i) identical(first[i, ], second[i, ]), logical(1))), "\n", sep = "")
