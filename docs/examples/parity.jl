# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# Reordering a cancellation sum across partitions shifts the last bit.
par_terms = [1.0; fill(1e-16, 100); -1.0]
function par_chunked(parts)
    c = cld(length(par_terms), parts)
    [sum(sum(par_terms[i:min(i + c - 1, end)]) for i in 1:c:length(par_terms))]
end
par_fixed(_) = [sum(par_terms)]
r_bit = check_parity(par_chunked, (1, 2, 4); bitwise=true)
r_tol = check_parity(par_chunked, (1, 2, 4); atol=1e-13)
r_det = check_parity(par_fixed, (1, 2, 4); bitwise=true)
println("Chunked bitwise ", r_bit.verdict, ", with tolerance ", r_tol.verdict)
println("Fixed order ", r_det.verdict, ", exact ", r_det.data.exact)
