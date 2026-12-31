source("src/motifs.R")
m <- network_motifs("build")
G <- matrix(1, 218, 218)
diag(G) <- 0
set.seed(42)
x <- m$subsample(G, b = 217, N_sub = 2, keep_draws = TRUE)
raw <- m$counts(G, x$draws)
cat("Raw counts for each draw of 217 vertices\n")
print(raw)
cat("Moments per triple, triple and four-set\n")
print(x$moments)
stopifnot(all(raw == matrix(c(23436, 5038740, 1679580, 359430120), 2, 4, byrow = TRUE)))
stopifnot(all(x$moments == matrix(c(3, 1, 4), 2, 3, byrow = TRUE)))
stopifnot(identical(x$moments, m$fixed(G, x$draws)))
for (k in c(216L, 217L)) {
    product <- prod(as.double(k) - 0:3)
    cat(sprintf("b = %d   product = %.0f   fits signed 32 bits = %s\n",
                k, product, product <= .Machine$integer.max))
}

# At 400 vertices even the raw number of centered three-stars exceeds INT_MAX.
K <- matrix(1, 400, 400)
diag(K) <- 0
cat("Raw counts for the complete graph on 400 vertices\n")
print(m$counts(K, matrix(1:400)))
