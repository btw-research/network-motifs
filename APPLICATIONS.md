# Decisions from small network patterns

## Compare two networks

**Did rewiring create a hub without adding any links?** Supply two simple undirected graphs in the same vertex order. Give [`counts`](src/motifs.R) the same matrix of IDs for each. A row with three edges on four machines can contain a chain, a hub or a triangle plus an isolate. A three-star distinguishes the hub here. Use `fixed` to express the counts per triple or four-set.

In the [two-layout comparison](examples/replay.R), the hub has one star and the chain has none. Removing machine 1 from the group makes the hub draw edgeless. Keep that row and its position. Dropping it on one side would pair unrelated groups.

This calculation describes the selected vertices. If the row orders differ, align both axes first using a trusted crosswalk. Without a crosswalk, decline a paired comparison. A pattern count alone cannot identify the most reliable design.

## Replay a sample

**Can a second analyst repeat the comparison without disturbing the next draw?** With an adjacency matrix `G` and a serial R session, set `keep_draws = TRUE` in [`subsample`](src/motifs.R). Save the returned `draws` and vertex order together. Read them back into `fixed` for the next run. A saved matrix preserves duplicate columns, ties and the original order. A seed alone also needs the same generator settings, state and sampling code.

The [single-link example](examples/serial.R) checks the IDs, generator state and next draw against a direct loop. Only two of ten draws see both ends of the removed edge. See [the matched calls](evidence/README.md) for the larger serial comparison. This does not promise agreement with a parallel random stream, a different R version or an inference procedure.

## Explain a missing star

**Is a missing three-star result evidence of an empty graph?** First read the raw edge count on the same draw. All three moments are missing when there are no edges. One or two edges can give a perfectly valid star moment of zero.

If edges exist, test the computation on complete graphs. At both 216 and 217 sampled vertices the three-star moment must be four. The [boundary example](examples/complete.R) prints both products and a separate raw count at 400 vertices. The [integer proof](formal/Motifs.lean) covers the denominator threshold. The [comparison](evidence/compare.csv) records missing reference values and edgeless draws separately.

Check the exact version and arithmetic in your own pipeline. These controls cover the specified formula. They cannot diagnose every missing value in an arbitrary program.
