# Network Motifs

Use R to compare two networks on exactly the same groups of vertices. A C++17 counter reports edges, wedges, triangles and three-stars for each group.

## Why save the groups?

Rewire a chain of four machines into a hub and the link count stays at three. Now one failure can disconnect all three neighbors. Draw a new sample after rewiring and you might leave out the very machine you wanted to check.

[Replay the same vertex IDs](APPLICATIONS.md#compare-two-networks) before comparing counts. Keep rows with no edges. In a [452-draw comparison](evidence/README.md), 82 draws had no edges, but another 22 lost a three-star result in the reference calculation **despite having edges**. An integer product overflowed at 217 vertices.

## What's inside

- [R interface](src/motifs.R) for drawing groups and replaying them. A [standalone C++17 program](src/motifs.cpp) counts each pattern.
- [Two layouts](examples/replay.R), a [serial random stream](examples/serial.R) and [complete graphs](examples/complete.R) to test the arithmetic.
- [Direct enumeration](tests/check.R) of all 1,024 labeled graphs on five vertices and their four-vertex subsets.
- [Comparison script](experiments/compare.R) and [results](evidence/compare.csv) for the separately installed R package netsubsamp 1.0.0.
- [Lean proofs](formal/Motifs.lean) for the counting identities and overflow threshold. [Integration and checks](AGENTS.md).

## Three links in two layouts

Take machines 1 through 4. Keep every link with both ends in that group. This gives the **induced subgraph**. Machine 5 is isolated in both layouts.

```text
Chain          Hub

1—2—3—4         2
                |
              3—1—4
```

A wedge is a center with a pair of neighbors. A three-star is a center with three neighbors. Extra links among neighbors are allowed. Each of the two middle machines in the chain gives one wedge. In the hub, machine 1 gives three ways to choose two neighbors and one way to choose three.

| Group | Chain | Hub |
| --- | --- | --- |
| 1, 2, 3, 4 | 3 edges, 2 wedges, 0 stars | 3 edges, 3 wedges, 1 star |
| 2, 3, 4, 5 | 2 edges, 1 wedge, 0 stars | No edges |
| 4, 3, 2, 1 | First result again | First result again |

To tell whether a hub **appeared**, look for zero stars before the change and a positive count after it. An increase from one to four can come from a single center gaining a fourth neighbor. List each vertex's neighbors inside the group at each date and count the triples separately.

If an export changes the vertex order, use known IDs to put **both axes** in the original order before reusing row numbers. The program reads positions.

## Try the comparison

Start at the checkout root on Linux with a C++17 compiler and R. We tested GCC 13 and R 4.3.3. This example uses only standard libraries.

```sh
mkdir -p build
c++ -std=c++17 -O2 -Wall -Wextra -pedantic src/motifs.cpp -o build/motifs
Rscript --vanilla examples/replay.R
```

```text
layout draw edges wedges triangles stars wedge_mean triangle_mean star_mean
chain 1 3 2 0 0 0.5 0 0
chain 2 2 1 0 0 0.25 0 0
chain 3 3 2 0 0 0.5 0 0
hub 1 3 3 0 1 0.75 0 1
hub 2 0 0 0 0 NA NA NA
hub 3 3 3 0 1 0.75 0 1
```

The four counts come from `counts`. The last three columns are **moments** from `fixed`. Divide wedges and triangles by the number of triples and stars by the number of four-vertex sets. Four vertices give four triples and one four-set. For the first hub draw the wedge mean is 3/4. For the second, all counts are zero and all moments are `NA` by convention. Keep the third row even though reversing the IDs leaves every count unchanged.

## Which input do you have?

Start with a symmetric square binary adjacency matrix, zero diagonal. A 1 marks an undirected link. Match row and column order across both graphs. Vertex IDs are **one-based positions**, even if you supply names. Load `source("src/motifs.R")` and set `m <- network_motifs("build")`.

| Your decision | Interface |
| --- | --- |
| [Compare the same groups](APPLICATIONS.md#compare-two-networks) | `m$counts(G, draws)` gives raw counts. `m$fixed(G, draws)` gives moments. Each column of the integer matrix `draws` is one group, each output row is one group. |
| [Keep the random stream](APPLICATIONS.md#replay-a-sample) | `x <- m$subsample(G, b = 4L, N_sub = 10L, keep_draws = TRUE)`. Reuse `x$draws` on a graph with the same IDs. |
| [Investigate missing values](APPLICATIONS.md#explain-a-missing-star) | Inspect `edges` first. If it is positive, check the group size and the denominator arithmetic. |

Each group must contain distinct IDs. Columns may repeat. On a draw with edges, any pattern needing more vertices than the group has a moment of zero. With a single edge all three moments are zero. With no edges all three are missing.

## Why a star goes missing at 217

The [serial reference](https://github.com/cran/netsubsamp/blob/020fd15eb731ad082ac78b3e1414d71f1ef8808c/R/utils.R#L144-L174) computes the number of four-sets by multiplying four descending integers before dividing by 24. The product jumps from 2,116,828,080 at 216 to 2,156,580,720 at 217. The signed 32-bit limit is 2,147,483,647.

On a complete graph every four-set has **four** possible centers. The three-star moment should stay at four. [Run the boundary check](examples/complete.R) with `Rscript --vanilla examples/complete.R`. It gives 359,430,120 stars at 217 vertices and a mean of four. A moment can exceed one because it counts centers per set.

Our R code converts the size to double before multiplication. In [16 matched calls](evidence/README.md) the first two moment columns, generator states and next nine random numbers agreed with the reference. All 22 draws of size 217 or 223 had a finite star result here and a missing one there. The other 430 rows agreed, including edgeless samples. These exact comparisons on synthetic inputs cannot estimate the frequency of errors on other networks.

## Counting and proof

For each selected vertex of degree `d` within the group, add `choose(d, 2)` wedges and `choose(d, 3)` stars. For a triangle, follow links in increasing draw order. Only the earliest vertex can start a path through the other two in order. Check that it also connects to the last vertex. A triangle counts once and contributes three wedges.

[Lean](formal/Motifs.lean) checks the forward triangle count, the two neighbor-count formulas and the first overflow threshold over mathematical integers. The graph interpretation needs distinct vertices and a simple undirected graph. The proofs do not verify the implementation, the random stream or any statistical inference.

## Limits

- Use a base numeric or logical matrix, or install Matrix for sparse inputs. No weights, loops, directed edges or matching vertices by name.
- Random sampling requires `3 ≤ b < n`. Fixed groups can have 1 to `n` vertices. Both paths cap each group at 15,000 vertices and a batch at 50 million IDs. Dense groups can exhaust memory or take cubic time. See the [resource limits](AGENTS.md#limits-and-failures).
- These are descriptive counts. They cannot test whether two networks come from the same distribution or model the effect of a machine failure.

## Change one link

Run `Rscript --vanilla examples/serial.R`. In the recorded environment only two of ten draws include both endpoints of the removed link. Eight rows stay identical. Replaying the stored IDs leaves the next random draw unchanged.

Run `Rscript --vanilla tests/check.R` for the independent counts. The [agent guide](AGENTS.md) gives a separate caller and proof commands. The [comparison guide](evidence/README.md) includes the package revision and seeds.

## Credit and terms

Nick Oak developed this project with OpenAI Codex assistance in software, experiments, proofs and writing. It has not been peer reviewed. Cite [Network Motifs](CITATION.cff) at the revision you use. The subsampling conventions follow [Qi, Hua, Li and Zhou](https://arxiv.org/abs/2409.01599) and [netsubsamp](https://cran.r-project.org/package=netsubsamp).

Original software, snippets and Lean proofs are source-available under [PolyForm Noncommercial 1.0.0](LICENSE). Educational institutions and public research organizations may use them regardless of funding. Original writing and measured results use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [NOTICE](NOTICE) for attribution and prior rights. For separate commercial software terms, open a [nonconfidential request](https://github.com/btw-research/network-motifs/issues).
