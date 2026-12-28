# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
op_flux(x) = [x[1]*x[2], x[2]^2/2 + x[1]]
op_state, op_v, op_w = [2.0, 3.0], [1.0, 2.0], [2.0, -1.0]
op_J(v) = [3v[1] + 2v[2], v[1] + 3v[2]]
op_A(w) = [3w[1] + w[2], 2w[1] + 3w[2]]
op_pair(f, g) = check_adjoint(f, g, op_v, op_w; atol=1e-12)
op_ok = op_pair(op_J, op_A)
@assert passed(op_ok) && op_ok.data.lhs == op_ok.data.rhs == 7
println("Common pairing: ", op_ok.data.lhs)
##
op_wrong = op_pair(op_J, op_J)
@assert op_wrong.verdict == :fail && op_wrong.value == 5
println("Using the forward action twice gives gap ", op_wrong.value)
##
op_tangent(f) = check_derivative(op_flux, op_state, op_v, f(op_v);
                                 step=1e-20, atol=1e-12)
op_diag(v) = [3v[1], 2v[2]]
op_blind = op_pair(op_diag, op_diag)
op_bad = op_tangent(op_diag)
@assert passed(op_blind) && op_bad.verdict == :fail
@assert abs(op_bad.value - 4) < 1e-12
println("Diagonal model: ", op_blind.verdict, " then ", op_bad.verdict)
##
op_good = op_tangent(op_J)
@assert passed(op_ok) && passed(op_good)
@assert op_J(op_v) == [7, 7] && op_A(op_w) == [5, 1]
println("Full tangent and transpose: ", op_good.verdict)
##
op_q = 2.0^53
op_x = ones(2)
op_large(x) = [op_q*x[1], x[2]]
op_drop(x) = [op_q*x[1], 0.0]
op_inner(a, b) = sum(conj.(big.(a)) .* big.(b))
op_native = check_adjoint(op_large, op_drop, op_x, op_x; atol=0)
op_wide = check_adjoint(op_large, op_drop, op_x, op_x;
                        inner=op_inner, atol=0)
@assert passed(op_native) && op_wide.verdict == :fail && op_wide.value == 1
println("Gap after widening the products and sum: ", Int(op_wide.value))
