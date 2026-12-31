# Integrate Network Motifs

The caller wants to compare the same groups of vertices before and after a change. Redrawing the groups or dropping an empty row silently changes the question. Keep the vertex order, group IDs and every result row together so the caller can locate the first changed group.

## Build and check the checkout

Use the root of a clean checkout on Linux with R and a C++17 compiler. The dense path needs no add-on packages. The [sparse tests](tests/check.R) run with Matrix installed. Tested versions are in [evidence](evidence/README.md).

```sh
mkdir -p build
c++ -std=c++17 -O2 -Wall -Wextra -pedantic src/motifs.cpp -o build/motifs
Rscript --vanilla examples/replay.R
Rscript --vanilla examples/serial.R
Rscript --vanilla examples/complete.R
Rscript --vanilla tests/check.R
```

Expect the [six comparison rows](README.md#try-the-comparison), ten matching serial draws and the next draw, four stars per four-set in the complete graph and 4,202,959,600 raw stars on 400 vertices. The last command checks 1,024 five-vertex graphs and their four-vertex subsets. An explicit skip means the sparse path still needs checking.

The runtime consists of [the R file](src/motifs.R) and the executable built from [the counter](src/motifs.cpp). Source them from a trusted checkout. There is no R package installation step. Keep the license and notices with distributed copies. Examples, tests, proofs, results and the optional reference comparison stay in the checkout.

## Use from a different working directory

From the checkout root set `export MOTIF_ROOT="$PWD"`. In your own working directory save the following as `caller.R` and run `Rscript --vanilla caller.R`.

```r
root <- Sys.getenv("MOTIF_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "src", "motifs.R"))
m <- network_motifs(file.path(root, "build"))
g <- matrix(0, 6, 6)
g[1, 2:4] <- 1
g[2, 3] <- 1
g <- g + t(g)
d <- cbind(1:4, 3:6, 4:1)
print(m$counts(g, d))
print(m$fixed(g, d))
set.seed(42)
x <- m$subsample(g, 4L, 10L, keep_draws = TRUE)
stopifnot(identical(x$moments, m$fixed(g, x$draws)))
```

In the first group the degrees are 3, 2, 2, 1. Their sum divided by two gives four edges. The wedge count is 3 + 1 + 1 + 0 = 5. Only 1, 2, 3 form a triangle. Only vertex 1 centers a three-star. Expect `4 5 1 1` and moments `1.25 0.25 1`. The middle row has no edges and three missing moments. The final row repeats the first.

Remove `g[2, 3] <- 1` **before** symmetrizing. The first and last groups now have three edges, three wedges, no triangle and one star. The moment row becomes `0.75 0 1`. If editing the finished matrix instead, clear both symmetric entries. The [serial example](examples/serial.R) shows how to reuse the exact draws on this change.

## Preserve the contract

- Input `G` is a symmetric binary base matrix (real or logical) or a double, logical or pattern Matrix. Diagonal entries must be zero. IDs are row positions from 1 to `n`. The code ignores names. Match both axes explicitly before replay.
- Use an **integer matrix** with one draw per column. For a single draw use `matrix(c(1L, 3L, 4L), ncol = 1)`. Use distinct vertices in each column. Duplicates across columns are valid. Preserve the two dimensions when subsetting with `drop = FALSE`.
- `counts` returns edges, `v_shape`, `triangle` and `star3` in that order. `fixed` returns the last three normalized per triple, triple and four-set. See the [counting rules](README.md#counting-and-proof). Zero edges means three `NA` entries. With edges present, a pattern too large to fit scores zero.
- `subsample` takes a group size `b` with `3 ≤ b < n` and a positive integer `N_sub`. It returns the full graph density `rho`, one row of `moments` per draw, `motif_names` and `b`. Set `keep_draws = TRUE` for `draws`. Each draw uses `sample.int(n, b)` without replacement. On success the next serial draw is unchanged relative to the direct loop. `fixed` and `counts` consume no random draws. A failed sampling call can advance the stream, since topology checks take place in the counter.

## Limits and failures

Each group has 1 to 15,000 vertices and cannot exceed the graph size. The limits are ten million input vertices, 2,147,483,647 stored adjacency entries including both directions and 50 million vertex IDs per batch. Leave space for the graph, the draws and temporary text files. Each call starts one process for the batch. Output, input and diagnostic files are temporary. Dense groups can cost quadratic memory and cubic time. Split a large run by columns without changing their order.

Counts use signed 64-bit arithmetic. Even the complete graph at the group limit has 8,434,125,412,485,000 centered three-stars, below 2⁵³. R doubles can store those integer counts exactly. Normalized fractions can round. Reject a failed batch. A missing value must not silently become zero. Decline weighted, directed or looped inputs, unknown alignments, parallel reproducibility and inference claims.

## Verify changes

- For a counting or conversion change run all three examples, [the independent enumeration](tests/check.R) and the external caller. Check sparse and dense inputs, malformed graphs, repeated vertices and an edgeless group.
- For a sampler change compare draw IDs, order, ties, state and subsequent draws. Follow the [reference replay](evidence/README.md) for a separate package comparison. The default checks download nothing.
- For the mathematics, use Lean 4.19.0 with its standard library. From the checkout root run `(cd formal && lean Motifs.lean)`. A toolchain manager may download that version if absent. Expect four axiom reports using `propext` and `Quot.sound`. [The file](formal/Motifs.lean) proves a forward list count, two neighborhood identities and the threshold over mathematical integers. Keep implementation, arithmetic representation, random sampling and inference outside the proof claim.

Cite the [revision](CITATION.cff) and the authors of the reference method. Read [NOTICE](NOTICE) and [LICENSE](LICENSE) before redistribution or commercial integration.
