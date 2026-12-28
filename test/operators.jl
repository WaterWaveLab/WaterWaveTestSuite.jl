# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Focusing cubic NLS residual, Jacobian, adjoint and Taylor jet on a periodic grid.
struct PeriodicNLS
    N::Int
    k2::Vector{Float64}
end
function PeriodicNLS(N::Int)
    j = [m <= N ÷ 2 ? m : m - N for m in 0:(N - 1)]
    PeriodicNLS(N, Float64.(j .^ 2))
end
# Real second derivative via explicit DFT (zero FFTW dependency in test suite).
function d2_periodic(u::AbstractVector)
    n = length(u)
    T = real(eltype(u))
    j = [m <= n ÷ 2 ? m : m - n for m in 0:(n - 1)]
    uhat = [sum(u[l + 1] * cispi(-2 * T(mod(l * m, n)) / n) for l in 0:(n - 1)) / n for m in 0:(n - 1)]
    [sum((-T(j[m + 1])^2) * uhat[m + 1] * cispi(2 * T(mod(l * m, n)) / n) for m in 0:(n - 1)) for l in 0:(n - 1)]
end
WaterWaveBase.residual(::PeriodicNLS, u) = im .* (d2_periodic(u) .+ abs2.(u) .* u)
WaterWaveBase.jacobian_action(::PeriodicNLS, u, v) =
    im .* (d2_periodic(v) .+ 2 .* abs2.(u) .* v .+ (u .^ 2) .* conj.(v))
# Real-linear adjoint with respect to Re⟨a, b⟩ = Re(∑ conj(a_j) b_j).
WaterWaveBase.adjoint_action(::PeriodicNLS, u, w) =
    (-im) .* (d2_periodic(w) .+ 2 .* abs2.(u) .* w) .+ im .* (u .^ 2) .* conj.(w)
function WaterWaveBase.taylor_jet(p::PeriodicNLS, u, v, order)
    # F(u + h v) = i D²(u + h v) + i |u + h v|² (u + h v) is exact degree 3 in h.
    f0 = residual(p, u)
    f1 = jacobian_action(p, u, v)
    f2 = im .* (2 .* u .* abs2.(v) .+ conj.(u) .* (v .^ 2))
    f3 = im .* (abs2.(v) .* v)
    terms = (f0, f1, f2, f3)
    return ntuple(k -> k <= 4 ? terms[k] : zero(u), order + 1)
end

# Linear rotating shallow-water step matrix for discrete reciprocity with reversed Coriolis -f.
# State is (η, u, v) at two coupled cells: ∂_t η = -D u, ∂_t u = -g Dᵀ η + f v, ∂_t v = -f u.
function coriolis_propagator(f::Real, dt::Real)
    # 3×3 skew-symmetric generator A(f) with A(f)ᵀ = -A(-f) so exp(dt * A(f))ᵀ = exp(dt * A(-f)) after reversing velocities!
    # More directly: for symmetric coupling C(f) = [0 -1 0; 1 0 f; 0 -f 0], let R = diag(1, -1, -1).
    # Then R C(f) R = [-0 +1 0; -1 0 f; 0 -f 0] = -C(-f)ᵀ, hence (R exp(dt C(f)))ᵀ = R exp(dt C(-f))!
    A = [0.0 -1.0 0.0; 1.0 0.0 Float64(f); 0.0 -Float64(f) 0.0]
    # Exact 6-term Taylor series approximation (exact generator symmetry holds term by term).
    M = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    P = copy(M)
    for k in 1:16
        P = (P * (dt * A)) ./ k
        M .+= P
    end
    return M
end

struct DiffSolver end
WaterWaveBase.capabilities(::DiffSolver) = SolverCapabilities(
    horizontal_dimension=1, domain_type=PeriodicBoxDomain,
    differentiable=true, discrete_reciprocity=true)
WaterWaveBase.evolve!(u, ::DiffSolver, t) = (u .*= exp(-t); u)
WaterWaveBase.conserved_quantities(::DiffSolver, u) = (;)

@testset "Discrete adjoints and wave reciprocity" begin
    # Non-square real operator J: R^2 -> R^3, J*: R^3 -> R^2.
    A = [1.0 2.0; -3.0 0.5; 4.0 -1.0]
    v2, w3 = [1.5, -2.0], [0.5, 1.0, -0.75]
    @test passed(check_adjoint(x -> A * x, y -> transpose(A) * y, v2, w3; atol=1e-14))
    @test check_adjoint(x -> A * x, y -> 2 .* (transpose(A) * y), v2, w3; atol=1e-14).verdict == :fail
    # Complex-linear non-Hermitian matrix: A' passes, bare transpose fails.
    C = [1.0 + 2im -0.5 + 1im; 3im 2.0 - im]
    vc, wc = [1.0 - im, 2.0 + 0.5im], [-0.5 + 2im, 1.0 + im]
    @test passed(check_adjoint(x -> C * x, y -> C' * y, vc, wc; atol=1e-14))
    @test check_adjoint(x -> C * x, y -> transpose(C) * y, vc, wc; atol=1e-14).verdict == :fail
    # Real-linear non-holomorphic cubic NLS via WaterWaveBase verbs with Re⟨a, b⟩.
    nls = PeriodicNLS(8)
    xgrid = 2π .* (0:7) ./ 8
    u0 = @. 0.4 * exp(im * xgrid) + 0.2 * cos(2xgrid) - 0.1im * sin(xgrid)
    vn = @. 0.3 * sin(xgrid) + 0.2im * cos(2xgrid)
    wn = @. -0.25 * cos(xgrid) + 0.35im * sin(3xgrid)
    real_inner(a, b) = real(sum(conj.(a) .* b))
    @test passed(check_adjoint(v -> jacobian_action(nls, u0, v),
                               w -> adjoint_action(nls, u0, w),
                               vn, wn; inner=real_inner, atol=1e-12))
    # Dropping the conjugate coupling in NLS breaks the adjoint identity.
    bad_adj(w) = (-im) .* (d2_periodic(w) .+ 2 .* abs2.(u0) .* w)
    @test check_adjoint(v -> jacobian_action(nls, u0, v), bad_adj, vn, wn;
                        inner=real_inner, atol=1e-12).verdict == :fail
    # Weighted mass-matrix L^2 inner product on a non-uniform grid: J* = M^-1 J^T M.
    dx = [0.5, 1.5, 2.0]
    B = [0.0 1.0 -0.5; -1.0 0.2 0.8; 0.3 -0.4 0.1]
    weighted(a, b) = sum(dx .* a .* b)
    adj_B(w) = (transpose(B) * (dx .* w)) ./ dx
    @test passed(check_adjoint(v -> B * v, adj_B, [1.0, -2.0, 0.5], [0.4, 1.1, -0.8];
                               inner=weighted, atol=1e-14))
    # Unweighted transpose fails under the weighted L^2 inner product.
    @test check_adjoint(v -> B * v, w -> transpose(B) * w, [1.0, -2.0, 0.5], [0.4, 1.1, -0.8];
                        inner=weighted, atol=1e-14).verdict == :fail
    # Distinct inner products on domain and codomain for non-square operators.
    w_out = [2.0, 0.5, 3.0]
    w_in = [1.5, 4.0]
    in_out(a, b) = sum(w_out .* a .* b)
    in_in(a, b) = sum(w_in .* a .* b)
    adj_rect(y) = (transpose(A) * (w_out .* y)) ./ w_in
    @test passed(check_adjoint(x -> A * x, adj_rect, v2, w3; inner=(in_out, in_in), atol=1e-14))
    # Discrete Coriolis tsunami reciprocity: G_{+f} paired with G_{-f} passes, G_{+f} with G_{+f} fails.
    R = [1.0, -1.0, -1.0]
    Gf = coriolis_propagator(0.7, 0.5)
    Gmf = coriolis_propagator(-0.7, 0.5)
    src = [1.0, 0.3, -0.4]
    rec = [0.5, -0.6, 0.8]
    @test passed(check_adjoint(s -> R .* (Gf * s), r -> R .* (Gmf * r), src, rec; atol=1e-13))
    @test check_adjoint(s -> R .* (Gf * s), r -> R .* (Gf * r), src, rec; atol=1e-13).verdict == :fail
    # NamedTuple fields with reordered keys.
    nt_v = (η=[1.0, 2.0], ψ=[3.0, -1.0])
    nt_w = (ψ=[0.5, 1.5], η=[-2.0, 1.0])
    @test passed(check_adjoint(x -> (η=2 .* x.η .+ x.ψ, ψ=.-x.η),
                               y -> (η=2 .* y.η .- y.ψ, ψ=copy(y.η)),
                               nt_v, nt_w; atol=1e-14))
    # Non-triviality guard: zero operator or orthogonal vectors are unresolved, never pass.
    @test check_adjoint(zero, zero, [1.0, 2.0], [3.0, 4.0]; atol=1e-12).verdict == :unresolved
    @test check_adjoint(identity, identity, [1.0, 0.0], [0.0, 1.0]; atol=1e-12).verdict == :unresolved
    # Inputs are protected from mutation by deepcopy.
    v_keep = [1.0, 2.0]
    w_keep = [3.0, 4.0]
    @test passed(check_adjoint(x -> (x .*= 2; x), y -> (y .*= 2; y), v_keep, w_keep; atol=1e-14))
    @test v_keep == [1.0, 2.0] && w_keep == [3.0, 4.0]
    # Invalid inputs fail cleanly.
    @test check_adjoint(x -> [NaN], y -> [1.0], [1.0], [1.0]; atol=1e-6).verdict == :fail
    @test check_adjoint(x -> x, y -> y, [1.0, 2.0], [1.0]; atol=1e-6).verdict == :fail
    @test check_adjoint(x -> x, y -> y, [1.0], [1.0]; inner=(a, b) -> [1.0], atol=1e-6).verdict == :fail
end

@testset "Integer pairings widen before the first operation" begin
    c = Int64(2)^62
    v = ones(Int64, 3)
    for pack in (identity, Tuple, x -> (first=x[1:2], last=x[3]))
        pos(x) = pack([c, c, 1])
        neg(x) = pack([-c, -c, 1])
        r = check_adjoint(pos, neg, pack(v), pack(v); atol=0)
        @test r.verdict == :fail
        @test (r.data.lhs, r.data.rhs) == (big(2)^63 + 1, 1 - big(2)^63)
        @test r.value == big(2)^64
        @test passed(check_adjoint(pos, pos, pack(v), pack(v); atol=0))
    end
    r = check_adjoint(x -> (a=c, b=1), x -> (b=1, a=-c),
                      (b=1, a=2), (a=2, b=1); atol=0)
    @test r.verdict == :fail && r.value == big(2)^64
    r = check_adjoint(x -> complex(1, c), x -> complex(1, c), 2, 2; atol=0)
    @test r.verdict == :fail && r.value == big(2)^64
    z = complex(1, typemin(Int64))
    r = check_adjoint(identity, identity, z, 1; atol=0)
    @test passed(r) && imag(r.data.lhs) == big(2)^63
    mixed = check_adjoint(identity, identity, z, 1.0; atol=0)
    @test passed(mixed) && imag(mixed.data.lhs) == big(2)^63
end

@testset "Widen the floating pairing before cancellation" begin
    for T in (Float32, Float64, BigFloat)
        q = T(2)^precision(T)
        v = ones(T, 2)
        f(x) = [q*x[1], x[2]]
        g(x) = [q*x[1], zero(T)]
        @test passed(check_adjoint(f, g, v, v; atol=0))
        inner(a, b) = sum(conj.(big.(a)) .* big.(b))
        setprecision(BigFloat, 512) do
            r = check_adjoint(f, g, v, v; inner, atol=0)
            @test r.verdict == :fail && r.value == 1
        end
    end
end

@testset "Direct differences require a representable perturbation" begin
    @test passed(check_derivative((x::Float64) -> x, 0.0, 1.0, 1.0;
                                  method=:central, step=1, atol=0))
    @test passed(check_derivative(identity, 0, 1, 1;
                                  method=:central, step=typemax(Int), atol=0))
    for T in (Float32, Float64, BigFloat)
        z, o, quarter = zero(T), one(T), T(0.25)
        h, tiny = floatmax(T), nextfloat(z)
        trial(d) = check_derivative(x -> x/4, z, o, d; method=:central, step=h, atol=z)
        @test trial(z).verdict == :fail && trial(z).value == quarter
        @test passed(trial(quarter))
        @test passed(check_derivative(identity, z, o, o; method=:central, step=h, atol=z))
        @test check_derivative(identity, z, quarter, z; step=tiny, atol=z).verdict == :unresolved
        @test check_derivative(identity, o, o, quarter; method=:central,
                               step=eps(T)/2, atol=z).verdict == :unresolved
        @test check_derivative(real, complex(o, o), complex(eps(T), o), z;
                               method=:central, step=quarter, atol=z).verdict == :unresolved
        for method in (:central, :forward, :complex_step)
            u = (a=[z, z], b=z)
            v = (b=o, a=[z, quarter])
            @test check_derivative(x -> x.a[2], u, v, z; method,
                                   step=tiny, atol=z).verdict == :unresolved
            @test passed(check_derivative(identity, u, v, v; method, step=quarter, atol=z))
            @test check_derivative(identity, z, T(2), z; method,
                                   step=h, atol=z).verdict == :unresolved
        end
    end
end

@testset "Directional derivatives by Taylor remainders and complex step" begin
    # Nonlinear scalar, array and multi-field Taylor remainder test (order 2).
    steps = [1/4, 1/8, 1/16, 1/32]
    @test passed(check_derivative(x -> exp(x), 0.7, 1.0, exp(0.7); steps))
    @test check_derivative(x -> exp(x), 0.7, 1.0, 0.9 * exp(0.7); steps).verdict == :fail
    # Non-holomorphic complex NLS Jacobian via WaterWaveBase verbs.
    nls = PeriodicNLS(8)
    turns = (0:7) ./ 8
    xgrid = 2π .* turns
    u0 = @. 0.4 * exp(im * xgrid) + 0.2 * cos(2xgrid)
    # Preserve the exact zeros of the direction at the quarter turns.
    vn = @. 0.3 * sinpi(2turns) + 0.2im * cospi(4turns)
    @test passed(check_derivative(u -> residual(nls, u), u0, vn,
                                  jacobian_action(nls, u0, vn); steps))
    # Dropping the conjugate term in NLS Jacobian fails at slope ~ 1.
    bad_jac = im .* (d2_periodic(vn) .+ 2 .* abs2.(u0) .* vn)
    r_bad_nls = check_derivative(u -> residual(nls, u), u0, vn, bad_jac; steps)
    @test r_bad_nls.verdict == :fail && r_bad_nls.value < 1.2
    # Continuous Lie symmetry generator verified via check_derivative:
    # g(s) u(x) = u(x - s) has generator T(u) = -u'(x); wrong sign +u'(x) fails!
    shift_cos(s) = [cos(x - s) for x in xgrid]
    gen_ok = [sin(x) for x in xgrid]      # -d/dx cos(x) = +sin(x)
    gen_bad = [-sin(x) for x in xgrid]    # wrong sign!
    @test passed(check_derivative(shift_cos, 0.0, 1.0, gen_ok; steps))
    @test check_derivative(shift_cos, 0.0, 1.0, gen_bad; steps).verdict == :fail
    # NamedTuple with reordered keys.
    F_nt(s) = (η=s.η .^ 2 .+ s.ψ, ψ=sin.(s.η))
    u_nt = (η=[0.5, 1.0], ψ=[0.2, -0.3])
    v_nt = (ψ=[0.4, -0.1], η=[0.3, 0.5])
    dv_nt = (ψ=cos.(u_nt.η) .* v_nt.η, η=2 .* u_nt.η .* v_nt.η .+ v_nt.ψ)
    @test passed(check_derivative(F_nt, u_nt, v_nt, dv_nt; steps))
    # Linear map has zero Taylor remainder -> unresolved in Taylor mode, passes in direct modes!
    @test check_derivative(u -> 3 .* u, [1.0, 2.0], [0.5, -1.0], [1.5, -3.0]; steps).verdict == :unresolved
    @test passed(check_derivative(u -> 3 .* u, [1.0, 2.0], [0.5, -1.0], [1.5, -3.0];
                                  step=1.0, atol=1e-14, method=:forward))
    @test passed(check_derivative(u -> 3 .* u, [1.0, 2.0], [0.5, -1.0], [1.5, -3.0];
                                  step=1e-20, atol=1e-14, method=:complex_step))
    # Complex-step benchmark from Squire & Trapp (1998), Table 1: F(x) = x^(9/2) at x = 1.5.
    x_st = 1.5
    exact_st = (9 / 2) * x_st^(7 / 2)
    r_cs = check_derivative(x -> x^(9 / 2), x_st, 1.0, exact_st; step=1e-20, atol=1e-14)
    @test passed(r_cs) && r_cs.value < 1e-14
    @test check_derivative(x -> x^(9 / 2), x_st, 1.0, exact_st + 1e-6; step=1e-20, atol=1e-14).verdict == :fail
    # Complex-step rejects complex inputs cleanly; central difference accepts non-holomorphic complex maps.
    @test check_derivative(u -> residual(nls, u), u0, vn, jacobian_action(nls, u0, vn);
                           step=1e-20, atol=1e-12, method=:complex_step).verdict == :fail
    @test passed(check_derivative(u -> residual(nls, u), u0, vn, jacobian_action(nls, u0, vn);
                                  step=1e-6, atol=1e-9, method=:central))
    # High precision BigFloat Taylor test.
    b_steps = [BigFloat(2)^(-10), BigFloat(2)^(-11), BigFloat(2)^(-12), BigFloat(2)^(-13)]
    @test passed(check_derivative(x -> exp(x), BigFloat(1), BigFloat(1), exp(BigFloat(1)); steps=b_steps))
    # Guardrails: zero direction, underflowing step, invalid keyword combinations.
    @test check_derivative(x -> exp(x), 1.0, 0.0, 0.0; steps).verdict == :unresolved
    @test check_derivative(x -> exp(x), 1.0, 1.0, exp(1.0); steps=[1e-20, 5e-21, 2.5e-21]).verdict == :unresolved
    @test check_derivative(x -> exp(x), 1.0, 1.0, exp(1.0); steps, step=1e-6, atol=1e-6).verdict == :fail
    @test check_derivative(x -> exp(x), 1.0, 1.0, exp(1.0)).verdict == :fail
    @test check_derivative(x -> exp(x), 1.0, 1.0, exp(1.0); step=1e-6, atol=1e-6, method=:bogus).verdict == :fail
    @test check_derivative(x -> exp(x), 1.0, 1.0, exp(1.0); steps=[1/4, 1/4, 1/8]).verdict == :fail
end

@testset "Higher-order Taylor jets along rays and power series" begin
    steps = [1/2, 1/4, 1/8, 1/16]
    # Ray jets of orders p = 1, 2, 3, 4 on exp(u).
    e1 = exp(1.0)
    for p in 1:4
        jet_p = ntuple(k -> [e1 / factorial(k - 1)], p + 1)
        r = check_taylor(u -> exp.(u), [1.0], [1.0], jet_p; steps)
        @test passed(r) && r.data.expected_order == p + 1 && r.value >= max(9//10 * (p + 1), p + 1//2)
    end
    # Faulty zeroth coefficient fails immediately before slopes.
    r_f0 = check_taylor(u -> exp.(u), [1.0], [1.0], ([e1 + 1e-3], [e1], [e1 / 2]); steps)
    @test r_f0.verdict == :fail && ismissing(r_f0.value) && occursin("zeroth Taylor coefficient", r_f0.reason)
    # Faulty quadratic coefficient drops slope from 3 to 2 and fails.
    r_f2 = check_taylor(u -> exp.(u), [1.0], [1.0], ([e1], [e1], [e1 / 2 + 0.1]); steps)
    @test r_f2.verdict == :fail && r_f2.value < 2.2
    # Exact polynomial jet (WaterWaveBase.taylor_jet on PeriodicNLS, degree 3):
    # Needs at least p = 3 positive steps in exact-degree atol mode.
    nls = PeriodicNLS(8)
    xgrid = 2π .* (0:7) ./ 8
    u0 = @. 0.4 * exp(im * xgrid) + 0.2 * cos(2xgrid)
    vn = @. 0.3 * sin(xgrid) + 0.2im * cos(2xgrid)
    jet_nls = taylor_jet(nls, u0, vn, 3)
    @test passed(check_taylor(u -> residual(nls, u), u0, vn, jet_nls;
                              steps=[1.0, 0.5, 0.25], atol=1e-12))
    # Too few positive steps (< p) returns unresolved by the polynomial uniqueness rule.
    @test check_taylor(u -> residual(nls, u), u0, vn, jet_nls;
                       steps=[1.0, 0.5], atol=1e-12).verdict == :unresolved
    # A subtle bug in F3 is caught in exact-degree mode.
    bad_jet_nls = (jet_nls[1], jet_nls[2], jet_nls[3], 0.99 .* jet_nls[4])
    @test check_taylor(u -> residual(nls, u), u0, vn, bad_jet_nls;
                       steps=[1.0, 0.5, 0.25], atol=1e-12).verdict == :fail
    # Truncated power-series form (ANM curved arc): U(h) = 1 + h + 0.5 h^2, F(U) = exp(U).
    # exp(1 + h + h^2/2) = e * (1 + h + h^2 + 2/3 h^3 + O(h^4)).
    series_u = ([1.0], [1.0], [0.5])
    jet_series = ([e1], [e1], [e1], [2 * e1 / 3])
    r_ser = check_taylor(u -> exp.(u), series_u, jet_series; steps=[1/2, 1/4, 1/8, 1/16])
    @test passed(r_ser) && r_ser.data.expected_order == 4
    # Wrong cubic term along the curved series fails at slope ~ 3 < 3.6.
    bad_ser = ([e1], [e1], [e1], [e1 / 2])
    @test check_taylor(u -> exp.(u), series_u, bad_ser; steps=[1/2, 1/4, 1/8, 1/16]).verdict == :fail
    # Series with all-zero higher terms is unresolved.
    @test check_taylor(u -> exp.(u), ([1.0], [0.0], [0.0]), ([e1], [0.0]); steps).verdict == :unresolved
    # Invalid keyword combination fails cleanly.
    @test check_taylor(u -> exp.(u), [1.0], [1.0], ([e1], [e1]); steps, floor=1e-12, atol=1e-12).verdict == :fail
    @test check_taylor(u -> exp.(u), [1.0], [1.0], ([e1],); steps).verdict == :fail
end

@testset "Trajectory conservation and symmetry group axioms" begin
    # Mid-run excursion returns to initial value at endpoint: 2-arg passes, 1-arg trajectory catches it!
    series = [1.0, 1.0, 1.08, 1.02, 1.0]
    @test passed(check_conservation(first(series), last(series); atol=1e-12))
    r_traj = check_conservation(series; atol=1e-12)
    @test r_traj.verdict == :fail && r_traj.value ≈ 0.08 && r_traj.data.worst_index == 3
    @test passed(check_conservation([1.0, 1.0 + 1e-15, 1.0 - 1e-15]; known=1.0, atol=1e-14))
    @test check_conservation([2.0, 2.0, 2.0]; known=1.0, atol=1e-12).verdict == :fail
    @test check_conservation([(1.0, 2.0), (1.0, 2.0), (1.0, 2.5)]; atol=0.1).verdict == :fail
    @test check_conservation([1.0]; atol=0).verdict == :fail
    # Discrete symmetry with finite order m: scaling reflection commutes with linear advance yet fails order=2!
    @test passed(check_symmetry([1.0, 2.0, 3.0], u -> 3 .* u, u -> 2 .* reverse(u); atol=0))
    r_ord = check_symmetry([1.0, 2.0, 3.0], u -> 3 .* u, u -> 2 .* reverse(u); atol=0, order=2)
    @test r_ord.verdict == :fail && r_ord.data.closure > 0
    @test passed(check_symmetry([1.0, 2.0, 3.0], u -> 3 .* u, reverse; atol=0, order=2))
    # Order-3 cyclic permutation.
    @test passed(check_symmetry([1, 2, 3], u -> 2 .* u, u -> circshift(u, 1); atol=0, order=3))
    @test check_symmetry([1, 2, 3], u -> 2 .* u, u -> circshift(u, 1); atol=0, order=2).verdict == :fail
    @test check_symmetry([1, 2, 3], u -> 2 .* u, reverse; atol=0, order=1).verdict == :fail
    # Continuous 1D Lie group (U(1) phase rotation): identity, composition and equivariance.
    @test passed(check_symmetry(ComplexF64[1, 2im], u -> cis(0.4) .* u,
                                (u, θ) -> cis(θ) .* u, (0.3, 0.7); atol=1e-14))
    # Faulty identity: g(0) multiplies by -1.
    r_id = check_symmetry(ComplexF64[1], u -> cis(0.4) .* u,
                          (u, θ) -> -cis(θ) .* u, (0.3, 0.7); atol=1e-14)
    @test r_id.verdict == :fail && r_id.data.identity ≈ 2.0
    # Faulty composition: g(θ) = cis(θ^2) satisfies g(0) = id and commutes with cis(0.4), yet fails g(s1)g(s2)=g(s1+s2)!
    r_comp = check_symmetry(ComplexF64[1], u -> cis(0.4) .* u,
                            (u, θ) -> cis(θ^2) .* u, (0.3, 0.7); atol=1e-14)
    @test r_comp.verdict == :fail && r_comp.data.identity == 0 && r_comp.data.equivariance < 1e-14 &&
          r_comp.data.composition > 0.1
    # Continuous 2D Lie group (Translation2D on a periodic rectangle with tuple parameters).
    rect = [sin(2π * i / 8) * cos(2π * j / 6) for i in 0:7, j in 0:5]
    shift2d(u, s) = circshift(u, (s[1], s[2]))
    @test passed(check_symmetry(rect, u -> circshift(u, (1, -1)), shift2d, ((2, 1), (3, -2)); atol=0))
    # Zero parameter is unresolved.
    @test check_symmetry(ComplexF64[1], identity, (u, θ) -> cis(θ) .* u, (0.0, 0.5); atol=1e-14).verdict == :unresolved
    # Integration with check_solver declaring differentiable and discrete_reciprocity.
    make_diff(T) = (DiffSolver(), ones(T, 2))
    ex_diff(T, t) = fill(exp(-t), 2)
    adj_ok = check_adjoint(v -> 2 .* v, w -> 2 .* w, [1.0, -1.0], [0.5, 2.0]; atol=1e-14)
    der_ok = check_derivative(u -> exp.(-u), [1.0, 2.0], [1.0, -0.5], -exp.(-[1.0, 2.0]) .* [1.0, -0.5];
                              step=1e-20, atol=1e-14)
    rep_missing = check_solver(make_diff; times=(0.5, 1.0), exact=ex_diff, atol=1e-14)
    @test !passed(rep_missing) && row(rep_missing, :differentiable).verdict == :unresolved &&
          row(rep_missing, :discrete_reciprocity).verdict == :unresolved
    rep_full = check_solver(make_diff; times=(0.5, 1.0), exact=ex_diff, atol=1e-14,
                            extra=(differentiable=der_ok, discrete_reciprocity=adj_ok))
    @test passed(rep_full)
end
