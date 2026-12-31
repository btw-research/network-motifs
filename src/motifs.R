# One external process per batch. R owns the random draws and normalization.
network_motifs <- function(directory = ".") {
    executable <- normalizePath(file.path(directory, "motifs"), mustWork = TRUE)
    labels <- c("v_shape", "triangle", "star3")

    one <- function(x, limit, name) {
        if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
            x != trunc(x) || x < 1 || x > limit) {
            stop(name, " must be a positive integer at most ", limit)
        }
        as.integer(x)
    }

    graph <- function(G) {
        if (isS4(G) && inherits(G, "Matrix")) {
            if (!requireNamespace("Matrix", quietly = TRUE)) stop("install Matrix")
            methods::validObject(G)
            if (!inherits(G, c("dMatrix", "lMatrix", "nMatrix")))
                stop("expected a double, logical or pattern Matrix")
            sparse <- TRUE
        } else {
            if (!is.matrix(G) || is.object(G) || !(is.numeric(G) || is.logical(G)))
                stop("expected a real or logical base matrix")
            sparse <- FALSE
        }
        n <- nrow(G)
        if (n != ncol(G) || n < 1L || n > 1e7) stop("expected 1 to 10^7 rows and columns")
        if (sparse) {
            A <- methods::as(methods::as(methods::as(G, "dMatrix"),
                                        "generalMatrix"), "CsparseMatrix")
            A <- Matrix::drop0(A)
            if (anyNA(A@x) || any(A@x != 1)) stop("expected a binary graph")
            return(list(n = n, p = A@p, i = A@i))
        }
        if (anyNA(G) || any(G != 0 & G != 1)) stop("expected a binary graph")
        p <- c(0, cumsum(as.double(colSums(G))))
        if (p[n + 1L] > .Machine$integer.max) stop("too many adjacency entries")
        list(n = n, p = as.integer(p), i = as.integer((which(G == 1) - 1) %% n))
    }

    write_batch <- function(path, A, draws) {
        con <- file(path, "w")
        on.exit(close(con))
        write(c(A$n, length(A$i), dim(draws)), con)
        write(A$p, con, ncolumns = 32L)
        write(A$i, con, ncolumns = 32L)
        write(as.vector(draws), con, ncolumns = 32L)
    }

    batch <- function(A, draws) {
        if (!is.matrix(draws) || is.object(draws) || !is.integer(draws) ||
            !nrow(draws) || !ncol(draws) || nrow(draws) > min(A$n, 15000L) ||
            length(draws) > 5e7 || anyNA(draws)) stop("invalid integer draw matrix")
        input <- tempfile()
        output <- tempfile()
        errors <- tempfile()
        on.exit(unlink(c(input, output, errors)))
        write_batch(input, A, draws)
        status <- system2(executable, stdin = input, stdout = output, stderr = errors)
        if (status != 0L) stop(paste(readLines(errors, warn = FALSE), collapse = "\n"))
        y <- scan(output, what = double(), quiet = TRUE)
        if (length(y) != 4 * ncol(draws) || any(!is.finite(y))) stop("bad count output")
        matrix(y, ncol = 4L, byrow = TRUE, dimnames = list(NULL, c("edges", labels)))
    }

    normalize <- function(counts, size) {
        k <- as.double(size)
        ans <- counts[, labels, drop = FALSE]
        if (k >= 3) {
            triples <- k * (k - 1) * (k - 2) / 6
            ans[, 1:2] <- ans[, 1:2] / triples
            if (k >= 4) ans[, 3] <- ans[, 3] / (triples * (k - 3) / 4)
        }
        ans[counts[, 1] == 0, ] <- NA_real_
        ans
    }

    counts <- function(G, draws) batch(graph(G), draws)
    fixed <- function(G, draws) normalize(counts(G, draws), nrow(draws))

    subsample <- function(G, b, N_sub, keep_draws = FALSE) {
        A <- graph(G)
        n <- A$n
        k <- one(b, min(15000L, n - 1L), "b")
        if (k < 3L) stop("b must be at least three")
        reps <- one(N_sub, .Machine$integer.max, "N_sub")
        if (as.double(k) * reps > 5e7) stop("use smaller batches of draws")
        if (!is.logical(keep_draws) || length(keep_draws) != 1L || is.na(keep_draws))
            stop("keep_draws must be TRUE or FALSE")
        draws <- vapply(seq_len(reps), function(i) sample.int(n, k), integer(k))
        moments <- normalize(batch(A, draws), k)
        ans <- list(rho = length(A$i) / (as.double(n) * (n - 1)),
                    moments = moments, motif_names = labels, b = k)
        if (keep_draws) ans$draws <- draws
        ans
    }
    list(counts = counts, fixed = fixed, subsample = subsample)
}
