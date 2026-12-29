<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When a check surprises you

Distinguish a failed prediction from missing evidence, then choose a second observation that can expose the error.

## Why is the result unresolved?

Read `reason` before changing the tolerance. For an order check, inspect `data.used`. Two retained levels give only one slope. Add a third level in the [resolved range](refine.md). If rounding already dominates (see [Roy2005a](@cite), p. 136), try higher precision. In a [solver report](reports.md), check whether the observed field moved far enough and whether every required measurement was supplied.

## What if no formula is known?

Most seas have none. First test the solver on a wave with a formula, or introduce an analytic source term through the Method of Manufactured Solutions so every term in the discrete operator is exercised against a known smooth field (see [Roache2002](@cite), pp. 4–5, [Roy2005a](@cite), pp. 136–137, and [Oberkampf2010](@cite), pp. 170–171). Then follow the sea once more from the same start on the same grid, with a much smaller step or with another solver, and return the fields of that run from `exact`. The report says how far the two runs agree. Repeat the finer run with a step smaller still to see how far it can be trusted. An error that both runs share stays hidden, a wrong equation above all.

Under random forcing two runs can be compared field by field only if they receive the same noise. Otherwise compare averages over many runs.

## Why does a wrong wave pass?

Repeat the [sampling experiment](index.md) with a time between two observations. A wave can make a whole extra turn between samples. If only the elevation was measured, include velocity too. If energy alone was tested, compare the [motion](motion.md) against an independent prediction.

## Why does the error stop falling?

Repeat the finest calculation with [higher precision](practice.md). If the error barely changes, refine the spatial grid at fixed time step. A more accurate clock cannot remove a spatial bias. Check the reference independently before accepting the plateau as a property of the solver.

## Which mistakes do the checks catch?

The library tests challenge the checks with three kinds of mistakes.

* For motion they add a turn or a step, reverse the depth sign, drop the mean or a term, mistime the forcing, distort or clip the nonlinear phase and interpolate incorrectly between nodes.
* For resolution and scaling they keep a filter on, alias a product (see [Trefethen2000](@cite), pp. 17–19 and 29–32), misplace the Fourier normalisation in either direction, double the energy or round a constant.
* For state and symmetry they corrupt or share storage, ignore a seed, give noise the wrong variance, break a reflection, fail finite-order closure or continuous group composition, or introduce a gain on reversal. They also try empty and nonfinite fields, mid-run invariant excursions and a solver that stands still.
* For parity and operators they reorder floating-point sums across partitions ([Ahrens2020](@cite), pp. 1–3), swap signed zeros, trigger scalar indexing on device arrays, drop mass-matrix weights or complex conjugates in adjoints, forget to reverse Coriolis rotation in reciprocity, bias directional tangents or corrupt higher Taylor-jet terms.

Include a high mode to reveal a filter and a nonzero mean to reveal its loss. Check positions between nodes and more than one amplitude. Compare noise variance independently of replay. A pass leaves unobserved fields, other parameter ranges and mistakes shared with the reference untested.
