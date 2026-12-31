# The first four machines have three links in either wiring.
source("src/motifs.R")
m <- network_motifs("build")

network <- function(a, b) {
    g <- matrix(0, 5, 5)
    g[cbind(a, b)] <- 1
    g + t(g)
}
chain <- network(1:3, 2:4)
hub <- network(c(1L, 1L, 1L), 2:4)
draws <- cbind(1:4, 2:5, 4:1)

cat("layout draw edges wedges triangles stars wedge_mean triangle_mean star_mean\n")
for (layout in c("chain", "hub")) {
    g <- if (layout == "chain") chain else hub
    counts <- m$counts(g, draws)
    means <- m$fixed(g, draws)
    stopifnot(identical(counts[1, ], counts[3, ]),
              identical(means[1, ], means[3, ]))
    for (i in seq_len(ncol(draws))) {
        cat(layout, i, counts[i, ], means[i, ], sep = " ")
        cat("\n")
    }
}
stopifnot(all(counts[1, ] == c(3, 3, 0, 1)),
          all(counts[2, ] == 0), all(is.na(means[2, ])))
