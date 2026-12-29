# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    check_parity(reference, candidate; atol = 0, same_type = true, bitwise = false)
    check_parity(run, configurations; atol = 0, same_type = true, bitwise = false)

Compare wave fields produced by two backends (such as a processor and a
graphics card) or across a list of two or more execution configurations (such
as thread counts or domain partitions). Every non-`Array` array (including GPU
arrays) is copied to host memory in bulk via `collect` before elementwise
inspection, so scalar indexing is never triggered on an accelerator.

Every configuration must return finite fields of identical layout. By default
`same_type = true` requires identical element types across configurations; set
`same_type = false` for intentional mixed-precision comparisons (for example
`Float64` on a processor against `Float32` on a graphics card). With
`bitwise = false` the measured value is the largest maximum-norm discrepancy
from the first field, bounded by `atol`. With `bitwise = true` (which requires
`atol = 0`) the measured value counts configurations that fail exact
`isequal` agreement, exposing single-ULP drift or signed-zero mismatches caused
by floating-point non-associativity across parallel reductions
([Higham (2002)](@cite:Higham2002), pp. 40–41;
[Ahrens et al. (2020)](@cite:Ahrens2020), pp. 1–3).

```jldoctest
julia> using WaterWaveTestSuite; passed(check_parity([1.0, 2.0], [1.0, 2.0 + 1e-15]; atol=1e-14))
true

julia> passed(check_parity(nt -> fill(1.0, 4), (1, 2, 4); bitwise=true))
true
```
"""
function check_parity(first_arg, second_arg; atol=0, same_type::Bool=true, bitwise::Bool=false)
    attempt(:parity) do
        isfinite(atol) && atol >= 0 || throw(ArgumentError("Choose a finite nonnegative bound."))
        bitwise && !iszero(atol) && throw(ArgumentError("Use bitwise = true only with atol = 0."))
        if is_field(first_arg)
            configs = (:reference, :candidate)
            fields = Any[to_host(first_arg), to_host(second_arg)]
        else
            applicable(iterate, second_arg) ||
                error("Give a list of configurations as the second argument of check_parity.")
            configs = collect(second_arg)
            length(configs) >= 2 || return unresolved(:parity,
                "Give at least two configurations to compare.", (; configurations=configs))
            fields = Any[to_host(first_arg(deepcopy(c))) for c in configs]
        end
        base = first(fields)
        all(x -> same_shape(x, base), fields) ||
            throw(DimensionMismatch("Compare the same grid and fields across all configurations."))
        if same_type
            all(x -> same_kind(x, base), fields) ||
                error("Element types differed across configurations (got $(kind.(fields))). Pass same_type = false to compare mixed precisions.")
        end
        errors = [distance(fields[i], base) for i in 2:length(fields)]
        bit_equal = [field_isequal(fields[i], base) && (!same_type || same_kind(fields[i], base))
                     for i in 2:length(fields)]
        exact = all(bit_equal)
        data = (; configurations=configs, fields, errors, exact, same_type, bitwise)
        if bitwise
            mismatches = count(!, bit_equal)
            measure(:parity, mismatches, 0,
                "Check bit-for-bit equality across configurations, including signed zeros and reduction order.",
                data)
        else
            worst = maximum(errors)
            worst_cfg = configs[1 + argmax(errors)]
            measure(:parity, worst, atol,
                "Compare the largest discrepancy across configurations with the budget and inspect $worst_cfg.",
                data)
        end
    end
end
