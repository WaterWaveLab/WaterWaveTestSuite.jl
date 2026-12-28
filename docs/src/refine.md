<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Change the step or the grid

Estimate the order of convergence and distinguish time error, spatial error and rounding. Vary one discretisation at a time and keep the final time fixed.

## With a known solution

Give [`check_order`](@ref) increasing step counts and absolute errors. A claim of order three requires every retained slope to be at least 2.7 and at least two slopes. Fix a floor from a separate rounding study. An error above the floor after crossing it fails the check.

First try prescribed errors. Halving the step quarters each error, so all three slopes should be two.

[powers](@example)

For measured errors keep the initial state, duration and grid fixed while varying the time step. Even the wrong equation can give the expected slopes. A finite range of steps gives evidence about that range alone.

[The same mode in two precisions has a common region of cubic decay and two different rounding limits.](@drawing:refine)

[order](@example)

See [order](@manual) for the leading term and [slope](@manual) for the exact decision.

## Without a known solution

Return the same field at a common time for each count. Use a constant ratio. Three solutions give one slope and four give two. A common bias disappears from all the differences.

[bias](@example)

The scalar formula is given on printed page 140 of [Roache1997](@cite), after de Vahl Davis in 1983. The manual derives the version for fields and the additional assumption needed to estimate an error in [differences](@manual).

## In space

Pass one error per point count to [`check_resolution`](@ref). Use `order` for powers of the mesh spacing or `rate` for the decrease of natural log error per added point. Use exactly one of them. Compare the same physical observable on every grid. Over a rectangle refine one direction at a time, so that an error in one of them cannot hide behind the other.

[spacepower](@example)

The second difference stencil is displaced by one cell. It retains the expected slope at this point but misses the budget. See [space](@manual) and [series](@manual).
