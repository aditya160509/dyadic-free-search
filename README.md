# Dyadic-free subcubic graph search

This repository searches for 2-connected graphs with maximum degree 3 that have only a few vertices of degree 2 and no cycle of length 4, 8, 16 or 32.
It is related to the Erdős–Gyárfás conjecture (Erdős problem #64).

- `anneal32.c`: simulated annealing over a fixed degree sequence, using double-edge swaps.
- `verify64.c`: an independent checker that reports which of the lengths 4, 8, 16 and 32 occur as cycles.

The search runs on GitHub Actions, with one job per pair (order, number of degree-2 vertices).
