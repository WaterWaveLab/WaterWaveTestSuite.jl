# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# On Julia 1.10 even BigFloat(q::Rational; precision=...) temporarily changes
# the process default. Give Julia's own MPFR a fresh, explicitly sized result
# for each operation instead. MPFR_RNDN (0) means round to nearest, ties to even.
function wide_div(x::BigFloat, y::BigFloat, bits)
    z = BigFloat(; precision=bits)
    ccall((:mpfr_div, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Cint), z, x, y, 0)
    z
end

function wide_log(x::BigFloat, bits)
    z = BigFloat(; precision=bits)
    ccall((:mpfr_log, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Cint), z, x, 0)
    z
end

wide(x, bits) = BigFloat(x; precision=bits)
wide(x::BigFloat, bits) = x
wide(x::Integer, bits) = BigFloat(x; precision=max(bits, ndigits(x; base=2)))
wide(q::Rational, bits) = wide_div(wide(numerator(q), bits), wide(denominator(q), bits), bits)
