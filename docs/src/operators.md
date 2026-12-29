<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Check parity, adjoints and derivatives

Verify that multi-thread or graphics-card runs agree, that a discrete adjoint matches its linearised operator, and that tangents and Taylor jets differentiate the nonlinear residual accurately.

## Compare threads, partitions and devices

Give [`check_parity`](@ref) either two field observations (such as host and device arrays) or a function `run(config)` and a list of two or more configurations (such as thread counts or domain partitions). Any non-`Array` buffer is copied to host memory in bulk via `collect` so scalar indexing never runs on a graphics card. Set `bitwise = true` with `atol = 0` to expose single-ULP drift or signed-zero changes, or set `same_type = false` for intentional mixed-precision comparisons.

[parity](@example)

See [parity](@manual) for the triangle bound across configurations and why chunking a cancellation sum shifts the last bit due to floating-point non-associativity ([Higham2002](@cite), pp. 40–41; [Ahrens2020](@cite), pp. 1–3).

## Pair an operator with its adjoint

Give [`check_adjoint`](@ref) the forward action `apply(v)`, the adjoint action `adjoint(w)`, and test vectors `v` and `w`. Pass a custom `inner(a, b)` for weighted mass matrices or real pairings on non-holomorphic complex wave equations, or `(inner_out, inner_in)` when domain and codomain carry different metrics. The same pairing verifies transient discrete adjoints built with optimal binomial checkpointing ([Griewank2000](@cite), pp. 19–22; [Griewank2003](@cite), pp. 350–359; [Farrell2013](@cite), pp. C369–C371), linear shallow-water tsunami reciprocity ([Korolev2011](@cite), p. 3083), and rotating reciprocity under reversed Coriolis parameter `−f`. If both pairings are at most `atol`, the verdict is `:unresolved` so a zero operator cannot pass.

[adjoint](@example)

The default pairing widens integer and complex-integer terms before conjugating and multiplying. Floating sums can still lose a small term. For Float64 vectors, try `inner = (a, b) -> sum(conj.(big.(a)) .* big.(b))`. The [operator tutorial](tutorial-operators.md) recovers a missing unit. See [trial-operators](@manual) for the rounding argument.

See [adjoint](@manual) for the weighted-adjoint identity `J* = M⁻¹ Jᴴ M` and the non-triviality bound.

## Differentiate a nonlinear map

Give [`check_derivative`](@ref) the residual `F`, base point `u`, nonzero direction `v`, and candidate tangent `dv`. With decreasing positive `steps`, it tests whether the first-order Taylor remainders `‖F(u + h v) − F(u) − h dv‖_∞` decay with order two (minimum slope `1.8`), as in [Farrell2013](@cite), p. C383. With a single positive `step` and `atol`, it compares `dv` against `:complex_step` (free of subtractive cancellation on real-analytic maps, [Squire1998](@cite), pp. 110–111, after [Lyness1967](@cite), pp. 202–203), `:central`, or `:forward`. The figure below differentiates the linear gravity-wave dispersion relation `ω(k) = √(k tanh k)` (see [Whitham1974](@cite), pp. 436–438, and [Dean1991](@cite), pp. 86–87).

[Differentiating the linear gravity-wave dispersion relation at k = 1. Left, complex step avoids the cancellation floor of forward and centred differences. Right, exact Taylor jets decay as h^(p+1) while a biased tangent drops to slope one.](@drawing:derivative)

[derivative](@example)

A direct check returns `:unresolved` if a requested perturbation vanishes in even one coordinate or becomes nonfinite. Change the step or use higher precision. Preserve the imaginary part inside the callback when using a complex step.

See [derivative](@manual) for the expansion proofs and how to choose between Taylor remainders and the complex step.

## Verify higher-order Taylor jets

Give [`check_taylor`](@ref) a jet `(F₀, F₁, …, F_p)` along a ray `(F, u, v, jet; steps)` or a truncated power series `(F, series, jet; steps)`, matching `WaterWaveBase.taylor_jet`, automatic differentiation of Taylor series ([Griewank2003](@cite), pp. 327–335), and asymptotic numerical path following ([Najah1998](@cite), pp. 31–32). By default it checks `F₀` against `F(U₀)` and requires the remainders to decay with order `p + 1`. For an exact polynomial of degree at most `p`, pass `atol` together with at least `p` positive steps so zero and the steps determine the polynomial uniquely.

[taylor](@example)

See [taylor](@manual) for the order-drop proof and the Lagrange uniqueness theorem.
