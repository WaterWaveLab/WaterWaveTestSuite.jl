# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Transport of a cosine on the periodic interval of length 2π.
wave(t; k=1, mean=0, c=1, n=17) = [mean+cos(k*(2oftype(t, π)*j/n-c*t)) for j in 0:n-1]
# The bed elevation has replaced the positive depth in the speed.
depth(t) = wave(t; c=-1)
# The wave makes one extra circuit by time one.
wrong_wave(t) = wave(t; c=1+2oftype(t, π))
# Every grid sample is right, but the interpolant adds a mode invisible at the nodes.
between(x) = cos(x) + sin(17x)
# A zero Fourier coefficient is discarded with a nonzero imposed mean.
lost_mean(t) = wave(t; mean=0)
# The upper third is erased even with filtering disabled.
filtered(t, k) = 3k > 17 ? zeros(typeof(t), 17) : wave(t;k)

function coefficients(u)
    n = length(u)
    T = eltype(u)
    [sum(u[j+1]*cispi(-2T(mod(j*k, n))/n) for j in 0:n-1)/n for k in 0:n-1]
end
# The forward coefficients have already been divided by the grid size.
twice(u) = coefficients(u)/length(u)
# The unscaled transform is mistaken for series coefficients.
unscaled(u) = coefficients(u)*length(u)
spectral_energy(transform, u) = sum(abs2, transform(u))/2

# For ψ′ = P(η²) only sums of retained mode numbers in the band survive.
function projected(η)
    n = length(η)
    K = n÷2
    v = coefficients(η)
    T = eltype(η)
    [real(sum(v[mod(i, n)+1]*v[mod(l, n)+1]*cispi(2T(mod((i+l)*j, n))/n)
              for i in -K:K, l in -K:K if abs(i+l) <= K)) for j in 0:n-1]
end
# Sampling the square directly folds the second harmonic back into the band.
aliased(η) = η.^2

# Each point of the envelope rotates with angular frequency 1/1000 + |A|².
phase(a, t) = a*cis((oftype(t, 1//1000)+abs2(a))*t)
energy_value(a) = abs2(a)/1000 + abs2(a)^2/2
# The nonlinear term has twice its coefficient.
factor(a, t) = a*cis((oftype(t, 1//1000)+2abs2(a))*t)
# A limiter clips the nonlinear frequency above unit amplitude.
clipped(a, t) = a*cis((oftype(t, 1//1000)+min(abs2(a), 1))*t)
# The last step is taken twice.
extra_step(a, t) = phase(a, t+t/32)
# A decimal literal has already rounded to double precision.
literal(T) = T(1//2)*cis(T(0.001)+T(1//4))
# A prefactor doubles the energy without affecting drift.
doubled(a) = 2energy_value(a)
fourth(n, b=1//6) = cis(2n*atan(1/n, 2-b/n^2))
# The coefficient of the squared phase is rounded to three decimals.
coefficient(n) = fourth(n, 167//1000)

# The diagnostic conjugates its input in place.
mutation(u) = sum(abs2, u .= conj.(u))
# The factory returns the same writable array to both problems.
shared(u) = () -> u
# The advance creates no finite field.
nonfinite!(u) = fill!(u, NaN)
path(k) = randn(Xoshiro(k), 16)
# Every path starts with the same seed.
ignored(k) = path(7)

function forced(n, stage)
    h = 1/n
    u = 1.0
    f(t, u) = sin(t)-u^2
    for j in 0:n-1
        t = j*h
        u += h*f(t+stage*h, u+stage*h*f(t, u))
    end
    [u]
end
# Omitting the midpoint reduces time order to one.
euler(n) = forced(n, 0)
# The last binomial term of the integral of 10t⁹ is missing on every step.
ninth(n) = sum(binomial(10, j)*(i/n)^(10-j)*(1/n)^j for i in 0:n-1, j in 1:9)
# The forcing is evaluated at the old time even at the midpoint stage.
old_time(n, f) = sum(f(j/n) for j in 0:n-1)/n
midpoint(n, f) = sum(f((j+1//2)/n) for j in 0:n-1)/n
# The reversal multiplies by the inverse of a hidden attenuation factor.
boost!(u) = (u .= 2conj.(u))
# A random increment scales with the step instead of its square root.
wrong_noise(ξ, h) = h*ξ
kick(ξ, h) = sqrt(h)*ξ
# Enumerating independent symmetric signs removes sampling error.
function variance(increment, n)
    endpoints = [sum(increment(isodd(mask >> j) ? 1 : -1, 1/n) for j in 0:n-1)
                 for mask in 0:2^n-1]
    sum(abs2, endpoints)/length(endpoints)
end
# A preferred neighbour breaks reflection.
biased(u) = u .+ circshift(u, 1)

# A degree eight approximation to the decay over n equal steps.
function eighth(t, n)
    q = one(t)
    for j in 8:-1:1
        q = 1-t*q/(n*j)
    end
    q^n
end
