# Subcubic graph search experiments

This repository searches for 2-connected graphs with maximum degree 3 that have only a few vertices of degree 2 and no cycle of length 4, 8, 16 or 32.
Search experiments for a graph-theory research project.

- `anneal32.c`: simulated annealing over a fixed degree sequence, using double-edge swaps.
- `verify64.c`: an independent checker that reports which of the lengths 4, 8, 16 and 32 occur as cycles.

The search runs on GitHub Actions, with one job per pair (order, number of degree-2 vertices).

## poles/ (internal)
Exhaustive dyadic-free 2-poles / 3-poles: nauty `geng -cf -d2 -D3 n e:e` with a PRUNE hook (`poles/dyprune.c`) rejecting C8/C16 during generation. Run the `dyadic-free poles (51K)` workflow with orders and shard count.
