<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Test the motion

Detect a late crest even when the numerical wave conserves energy and returns exactly to its starting point.

## Observe every active field

Give [`check_solution`](@ref) two or more increasing times, a fresh numerical result at each time and an independent prediction. Return several fields as a tuple such as `(η, ψ)`. With names on both sides, as in `(; η, ψ)`, each field is compared with its namesake. Scale them separately using [consistent units](https://waterwavelab.org/docs/WaterWaveBase/units.html), since one tolerance serves both.

[hidden](@example)

For real fields, comparing a floating-point sample with an integer or a fraction can give a rational `value`, avoiding the pre-conversion rounding artefacts of binary floating-point arithmetic described in [Goldberg1991](@cite), pp. 16–18, and [Higham2002](@cite), pp. 37–41. The check retains the exact error if rounding would change it, even below the smallest positive number of the field type. For complex fields with integer or rational data on one side, the check compares squared lengths before rounding the displayed norm. Inspect `data.squared_error` when present. See [observe](@manual).

## Separate drift from normalisation

Use [`check_conservation`](@ref) for endpoint drift, or pass a sequence of saved invariant values to catch excursions that return to the start by the final time. Add `known` to test every observation against an independently calculated value.

[energy](@example)

[trajectory](@example)

[The relative energy drift of a single mode grows with time. Reducing the step helps until arithmetic dominates.](@drawing:drift)

See [drift](@manual) for a bound in exact arithmetic and [rounding](@manual) for the effect of roundoff, where deterministic rounding accumulation competes with truncation over many steps as discussed by [Higham2002](@cite), p. 25, and [Hairer2002](@cite), pp. 101 and 322–323.

## Reverse the velocity

Use [`check_reversal`](@ref) only for a reversible problem. Both operations change the state in place. The reversal also acts twice on a fresh copy.

[reverse](@example)

The return relation appears on printed page 409 of [Hairer2003](@cite) and in the general treatment of reversible maps in [Hairer2002](@cite), pp. 143–145. See [return](@manual) for a wrong frequency that satisfies it.

## Transform the initial field

Give [`check_symmetry`](@ref) two maps returning fields to compare both orders of applying them. Pass `order = m` for a discrete symmetry of finite order `m ⩾ 2` (such as `order = 2` for an involution), or pass a continuous group action `action(u, s)` with two nonzero parameters `(s₁, s₂)` to test identity, group composition and equivariance together, verifying the transformation-group axioms of [Olver1993](@cite), pp. 20–21, and the equivariance structure of spatially extended PDEs in [Budanur2015](@cite), p. 1, and [Beyn2014a](@cite), pp. 89 and 106–107. Even an advance that does nothing passes both reversal and symmetry, so pair them with a solution check against a moving wave.

[shift](@example)

[group](@example)
