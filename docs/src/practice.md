<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Check precision, replay and state

Find a rounded constant, a hidden random seed, a diagnostic that changes the state it measures or a model that answers outside of its range.

## Change precision

Give [`check_precision`](@ref) one reference of high precision. By default it evaluates `(Float32, Float64, BigFloat)`; pass any strictly increasing precision ladder via `types`, such as `(Float32, Float64, Double64, BigFloat)` when `DoubleFloats` is loaded. Return the requested element type each time. Every successive error ratio must be at most one sixteenth, and the error at the finest type must meet `atol`. For a zero denominator the check scores a zero numerator as zero and a positive numerator as infinity. A zero before the finest type prevents a pass.

[precision](@example)

The spacing `eps(T)` at one must decrease strictly. Set the BigFloat precision before computing the reference and keep it fixed throughout the comparison. With 53 bits, BigFloat has the same spacing at one as Float64 and cannot follow it on this ladder.

Test the short waves too. See [precision](@manual) for deciding when an improvement is physically possible.

## Change the seed

Give [`check_repeatability`](@ref) a function that starts its own generator. Return finite arrays of observations from one path. The same seed must reproduce them exactly and the next seed must change them.

[replay](@example)

## Inspect the instruments

Give [`check_state`](@ref) a factory, an advance in place and a diagnostic. Return finite numbers, arrays or tuples of them at each endpoint. Use `(;)` when there are no diagnostics. A diagnostic returning `NaN` fails even if it preserves every field. The check stops early if the first diagnostic changes the field or if the run blows up. The check finds two states that share an array, also as overlapping slices or at different places of a tuple. A buffer hidden in a type that is no array is found only when its contents change. The diagnostic below erases a field that the first observation omits.

[state](@example)

## Ask a model for its limits

Give [`check_range`](@ref) inputs on both sides of a limit. The solver must return for every wave inside, the limit included, and throw a `RegimeValidityError` with a message for every wave outside. Name another type with the keyword `error`. The first solver below refuses waves that are too short for its equation. The second gives them an answer.

[range](@example)

## Try the printed examples

Use [`check_help`](@ref) for exported names. The default looks for a `jldoctest` block with a Julia prompt or a script and a `# output` line. To test the answers, supply a trusted runner that returns literal `true` only on success. A return of `nothing` fails. See [help](@manual) for a printed answer that is wrong.
