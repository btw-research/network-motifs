# Check the missing three-star values

The [recorded comparison](compare.csv) covers 16 serial calls on synthetic graphs, 452 vertex draws in total. Of these, 82 had no edges. Both implementations returned three missing moments in those rows. An additional 22 draws had edges but lost only the three-star result in [netsubsamp 1.0.0](https://cran.r-project.org/package=netsubsamp). Every one had size 217 or 223.

| Input and draw size | Draws | Edgeless | Extra missing star results in the reference |
| --- | ---: | ---: | ---: |
| Six isolates, 4 | 10 | 10 | 0 |
| Complete graph, 216 | 10 | 0 | 0 |
| Complete graph, 217 | 6 | 0 | 6 |
| Random graph, 3 | 118 | 72 | 0 |
| Random graph, 9 | 102 | 0 | 0 |
| Random graph, 33, sparse storage | 190 | 0 | 0 |
| Random graph, 217 | 8 | 0 | 8 |
| Random graph, 223, sparse storage | 8 | 0 | 8 |

## What was compared

[compare.R](../experiments/compare.R) uses a complete graph with 218 vertices, a graph with no edges and a random graph with 238 vertices. For the last one it draws a 238×238 Bernoulli matrix with probability 0.15 using seed 762389. It mirrors the strict upper triangle. Dense and sparse refer to storage of that same graph.

Repeat each case with seeds 774898 and 893271, resetting before each implementation. The serial [reference loop](https://github.com/cran/netsubsamp/blob/020fd15eb731ad082ac78b3e1414d71f1ef8808c/R/subsample_moments.R#L98-L125) samples without replacement. It does not return IDs. The script compares our saved IDs with a separate loop using `sample`. It checks the final generator state and nine subsequent uniforms against the reference. The RNG settings are Mersenne-Twister, Inversion and Rejection.

The script also checks the full graph density, column names, sample size, every wedge and triangle moment and the row order. `reference_star_missing` counts rows where the reference star value is missing and our value is finite. All other rows must match exactly. See [the denominator expression](https://github.com/cran/netsubsamp/blob/020fd15eb731ad082ac78b3e1414d71f1ef8808c/R/utils.R#L144-L174) and the [boundary proof](../formal/Motifs.lean).

`repeated` counts later copies of an identical moment row within the same call, including missing rows. The total is 177. Equal rows can come from different groups. No pair of rows is assumed independent. These are checks on named fixtures, with no timing estimates, population estimates or claims about other versions.

## Reproduce

First [build the counter](../README.md#try-the-comparison) from the checkout root. For the optional comparison we used Linux, GCC 13.3.0, R 4.3.3, Matrix 1.6-5, foreach 1.5.2 and doParallel 1.0.17. Install those R dependencies separately. The reference is the [CRAN mirror revision](https://github.com/cran/netsubsamp/tree/020fd15eb731ad082ac78b3e1414d71f1ef8808c), distributed separately under GPL-3. With curl, tar and sha256sum, the following downloads and checks it, then installs it into an isolated library.

```sh
set -eu
mkdir -p build/reference build/library
curl -fsSL https://codeload.github.com/cran/netsubsamp/tar.gz/020fd15eb731ad082ac78b3e1414d71f1ef8808c -o build/reference.tgz
echo '3d8efa7b5dcd7f1821980cc6f36b149d0e4d4ca996a0dbcc684149037a67c9bc  build/reference.tgz' | sha256sum -c -
tar -xzf build/reference.tgz -C build/reference --strip-components=1
R CMD INSTALL -l "$PWD/build/library" build/reference
R_LIBS="$PWD/build/library" Rscript --vanilla experiments/compare.R > build/compare.csv
diff -u evidence/compare.csv build/compare.csv
```

Expect integer overflow warnings from the pinned package and a silent diff. For a different result, compare `graph`, `size` and `seed` first, then check R, package versions and the actual arithmetic before assigning a cause. For an offline check without the package, [the complete-graph example](../examples/complete.R) gives the counts and both integer products. It does not run the reference.
