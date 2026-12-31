# The analytic worldtubes of the characteristic code: vacuum metrics, each an
# `AbstractMetric` of SpacetimeMetrics and so a provider through `analytic_provider`,
# with their Bondi–Sachs data in closed form where there is one. `CODE.md`, "The
# analytic worldtubes", has the formulas and where the papers misprint them.
#
#     LinearizedBondi    Bishop's linearised solution, ℓ = 2 and 3
#     bouncing(m)        a metric in periodically translated coordinates
#     rotating(m)        a metric in uniformly rotating coordinates
#     gauge_wave(m)      a static hole, or Minkowski, with an outgoing gauge wave
#
# A closed form is a function of the retarded time `u`, the Bondi radius `r` and the
# direction `n` on the sphere, and returns the quantities by the names of
# `BONDI_QUANTITIES`, with `Hr` the derivative at fixed `r`.

using AbstractSphericalHarmonics: sYlm
using LinearAlgebra: I, dot
using SpacetimeMetrics: SpacetimeMetrics, AbstractMetric, KerrSchild
using StaticArrays
using GravitationalWaveExtraction: dyad_vector

################################################################################
# The linearised Bondi–Sachs solution

"""
    LinearizedBondi(; amplitude, ν = 1, m2 = 2, m3 = 3, B2, C2a, C2b, B3, C3a, C3b,
                    truncated = false)

The outgoing linearised solution of Bishop (2005) on Minkowski, one mode with `ℓ = 2`
and `m = m2` and one with `ℓ = 3` and `m = m3`, about the origin, in coordinates with
`t = u + r`. The constants are those of Barkett et al. (2020), Eqs. (139) and (140),
each times `amplitude`; their defaults are that paper's, which has
`B = i/2, C_a = 3/2, C_2b = 1/2, C_3b = i/2`.

`J, β, U, W` are linear in the amplitude in either form. The metric is of the
Bondi–Sachs form exactly, or with `truncated = true` it is itself linear in the
amplitude, `η + h`. It solves the vacuum equations to first order.
"""
struct LinearizedBondi <: AbstractMetric
    ν::Float64
    A2::SMatrix{3,3,Float64,9}              # Z_2m = A2_ij n_i n_j
    A3::SArray{Tuple{3,3,3},Float64,3,27}   # Z_3m = A3_ijk n_i n_j n_k
    c2::NTuple{3,ComplexF64}                # B, C_a, C_b
    c3::NTuple{3,ComplexF64}
    truncated::Bool
end

function LinearizedBondi(; amplitude, ν=1.0, m2=2, m3=3, B2=0.5im, C2a=1.5, C2b=0.5,
                         B3=0.5im, C3a=1.5, C3b=0.5im, truncated=false)
    return LinearizedBondi(ν, SMatrix{3,3}(harmonic_tensor(2, m2)),
                           SArray{Tuple{3,3,3}}(harmonic_tensor(3, m3)),
                           amplitude .* ComplexF64.((B2, C2a, C2b)),
                           amplitude .* ComplexF64.((B3, C3a, C3b)), truncated)
end

# The symmetric trace-free tensor of the real harmonic `Z_lm`, which is `√2 Re Y_lm`
# for `m > 0` and `√2 Im Y_l|m|` for `m < 0`.
function harmonic_tensor(l, m)
    k = abs(m)
    k ≤ l || throw(ArgumentError("there is no harmonic with l = $l and m = $m"))
    vectors = [i ≤ k ? [1, im, 0] : [0, 0, 1] for i in 1:l]
    δ(i, j) = i == j
    if l == 2
        a, b = vectors
        A = [(a[i] * b[j] + a[j] * b[i]) / 2 for i in 1:3, j in 1:3]
        tr = sum(A[i, i] for i in 1:3)
        A = [A[i, j] - tr / 3 * δ(i, j) for i in 1:3, j in 1:3]
    else
        a, b, c = vectors
        A = [(a[i] * b[j] * c[k] + a[j] * b[k] * c[i] + a[k] * b[i] * c[j] +
              a[i] * b[k] * c[j] + a[j] * b[i] * c[k] + a[k] * b[j] * c[i]) / 6
             for i in 1:3, j in 1:3, k in 1:3]
        tr = [sum(A[i, i, k] for i in 1:3) for k in 1:3]
        A = [A[i, j, k] - (δ(i, j) * tr[k] + δ(i, k) * tr[j] + δ(j, k) * tr[i]) / 5
             for i in 1:3, j in 1:3, k in 1:3]
    end
    n = [sin(1.1), 0, cos(1.1)]
    value = sum(A[i] * prod(n[i[d]] for d in 1:l) for i in CartesianIndices(A))
    A *= sYlm(0, l, k, 1.1, 0.0) / value
    return m == 0 ? real(A) : m > 0 ? √2 * real(A) : √2 * imag(A)
end

# `Z`, its gradient `D_A Z` and `2 D_A D_B Z + l(l+1) Z q_AB` on the unit sphere at
# `n`, as Cartesian tensors tangent to it. With them `Z_lm`'s partners of spin 1 and 2
# are `ðZ = m^i v_i` and `ð²Z = ½ m^i m^j t_ij`.
function harmonic(A::SMatrix{3,3}, n)
    An = A * n
    return angular(dot(n, An), 2An, 2A, n, 2)
end
function harmonic(A::SArray{Tuple{3,3,3}}, n)
    An = SMatrix{3,3}(A[i, j, 1] * n[1] + A[i, j, 2] * n[2] + A[i, j, 3] * n[3]
                      for i in 1:3, j in 1:3)
    Ann = An * n
    return angular(dot(n, Ann), 3Ann, 6An, n, 3)
end
function angular(Z, gradient, hessian, n, l)
    P = I - n * n'
    v = gradient - l * Z * n
    t = 2 * (P * hessian * P) + l * (l - 1) * Z * P
    return Z, v, t
end

# The coefficients of `1/r⁰, 1/r¹, …` of `J_l, U_l, W_l`.
function radial_coefficients(l, (B, Ca, Cb), ν)
    iν = im * ν
    if l == 2
        J = ((24B + 3iν * Ca + iν^3 * Cb) / 36, Ca / 4, 0, -Cb / 12)
        U = ((-24iν * B - 3iν^2 * Ca - iν^4 * Cb) / 36, 2B, Ca / 2, iν * Cb / 3, Cb / 4)
        W = ((24iν * B + 3iν^2 * Ca + iν^4 * Cb) / 6, (3iν * Ca - 6B + iν^3 * Cb) / 3,
             iν^2 * Cb, iν * Cb, Cb / 2)
    else
        J = ((60B + 3iν * Ca + iν^4 * Cb) / 180, Ca / 10, 0, -iν * Cb / 6, -Cb / 4)
        U = ((-60iν * B - 3iν^2 * Ca - iν^5 * Cb) / 180, 2B, Ca / 2, 2iν^2 * Cb / 3,
             5iν * Cb / 4, Cb)
        W = ((60iν * B + 3iν^2 * Ca + iν^5 * Cb) / 15, (3iν * Ca - 6B + iν^4 * Cb) / 3,
             2iν^3 * Cb, 4iν^2 * Cb, 5iν * Cb, 3Cb)
    end
    return J, U, W
end

series(c, x) = evalpoly(x, c)
dseries(c, x) = -x^2 * evalpoly(x, ntuple(k -> k * c[k + 1], length(c) - 1))  # ∂_r

# `β, W, U, J` and derivatives of one `l` at `(u, r)`, without the angular factors.
function radial(m::LinearizedBondi, l, u, r)
    c = l == 2 ? m.c2 : m.c3
    J, U, W = radial_coefficients(l, c, m.ν)
    phase = complex(cos(m.ν * u), sin(m.ν * u))
    x = 1 / r
    return (β=real(c[1] * phase), W=real(series(W, x) * phase),
            U=real(series(U, x) * phase), J=real(series(J, x) * phase),
            ∂rU=real(dseries(U, x) * phase), ∂rJ=real(dseries(J, x) * phase),
            ∂uJ=real(im * m.ν * series(J, x) * phase))
end

function SpacetimeMetrics.metric(m::LinearizedBondi, p::AbstractVector)
    p = SVector{4}(p)
    x = p[SVector(2, 3, 4)]
    r = sqrt(dot(x, x))
    n = x / r
    u = p[1] - r
    Z2, v2, t2 = harmonic(m.A2, n)
    Z3, v3, t3 = harmonic(m.A3, n)
    f2, f3 = radial(m, 2, u, r), radial(m, 3, u, r)
    β = f2.β * Z2 + f3.β * Z3
    W = f2.W * Z2 + f3.W * Z3
    U = f2.U * v2 + f3.U * v3
    j = f2.J * t2 + f3.J * t3
    P = I - n * n'
    if m.truncated
        h = P + j
        gur, guu, guA = -(1 + 2β), -(1 + 2β + r * W), -r * U
    else
        h = sqrt(1 + dot(j, j) / 2) * P + j
        gur = -exp(2β)
        guu = gur * (1 + r * W) + r^2 * dot(U, h * U)
        guA = -r * (h * U)
    end
    # du = dt − n·dx and dr = n·dx.
    gti = (gur - guu) * n + guA
    gij = (guu - 2gur) * n * n' - (n * guA' + guA * n') + h
    return SMatrix{4,4}(guu, gti[1], gti[2], gti[3],
                        gti[1], gij[1, 1], gij[2, 1], gij[3, 1],
                        gti[2], gij[1, 2], gij[2, 2], gij[3, 2],
                        gti[3], gij[1, 3], gij[2, 3], gij[3, 3])
end

"""
    bondi_exact(m, u, r, n)

The Bondi–Sachs data of an analytic worldtube at retarded time `u`, Bondi radius `r`
and direction `n`, for the metrics that have a closed form. For the linearised
solution they are those of the metric in the Bondi–Sachs form, in which `Q` alone is
not linear in the amplitude.
"""
function bondi_exact(m::LinearizedBondi, u, r, n)
    d = dyad_vector(n)
    fields = map(((2, m.A2), (3, m.A3))) do (l, A)
        Z, v, t = harmonic(A, n)
        ðZ, ððZ = sum(d .* v), sum(d .* (t * d)) / 2
        f = radial(m, l, u, r)
        (β=f.β * Z, W=f.W * Z, U=f.U * ðZ, J=f.J * ððZ, ∂rU=f.∂rU * ðZ,
         ∂rJ=f.∂rJ * ððZ, Hr=f.∂uJ * ððZ)
    end
    (; β, W, U, J, ∂rU, ∂rJ, Hr) = map(+, fields...)
    Q = r^2 * exp(-2β) * (sqrt(1 + abs2(J)) * ∂rU + J * conj(∂rU))
    return (; β, Q, U, W, J, ∂rU, ∂rJ, Hr)
end

"""
    news_exact(m::LinearizedBondi, u, n)

The news `N = ∂_u (h₊ − i h×)`, of spin weight `−2`, of the linearised solution in the
inertial frame at scri⁺, to first order in the amplitude: twice Barkett et al. (2020),
Eq. (138), conjugated and with the sign of its first term corrected.
"""
function news_exact(m::LinearizedBondi, u, n)
    d = dyad_vector(n)
    phase = complex(cos(m.ν * u), sin(m.ν * u))
    return sum(((2, m.A2, m.c2), (3, m.A3, m.c3))) do (l, A, c)
        _, _, t = harmonic(A, n)
        J, _, _ = radial_coefficients(l, c, m.ν)
        N = im * m.ν * J[2] - l * (l + 1) / 2 * J[1] + 2 * c[1]
        real(N * phase) * conj(sum(d .* (t * d)) / 2)
    end
end

################################################################################
# Vacuum metrics in transformed coordinates

"""
    MappedMetric(metric, map)

`metric` in the coordinates `x` for which its own are `X = map(x)[1]`:
`g_ab(x) = L^μ_a L^ν_b g_μν(X)`, `L[μ, a] = ∂X^μ/∂x^a = map(x)[2]`.
"""
struct MappedMetric{M<:AbstractMetric,F} <: AbstractMetric
    metric::M
    map::F
end

function SpacetimeMetrics.metric(m::MappedMetric, p::AbstractVector)
    X, L = m.map(SVector{4}(p))
    g = L' * SpacetimeMetrics.metric(m.metric, X) * L
    return (g + g') / 2
end

struct Bounce
    amplitude::Float64
    period::Float64
end
function (f::Bounce)(x)
    φ = 2π * x[1] / f.period
    s, c = sin(φ), cos(φ)
    X = SVector(x[1], x[2] + f.amplitude * s^4, x[3], x[4])
    v = 4 * f.amplitude * s^3 * c * (2π / f.period)
    o, z = one(v), zero(v)
    return X, SMatrix{4,4}(o, v, z, z, z, o, z, z, z, z, o, z, z, z, z, o)
end

"""
    bouncing(metric; amplitude = 2, period = 40)

`metric` in coordinates that move along `x`, `x → x + a sin⁴(2πt/b)`, Barkett et al.
(2020), Eq. (148), whose constants are the defaults: a hole at rest at the origin is
at `x = −a sin⁴(2πt/b)`, and the coordinates agree at `t = 0, b/2, …`.
"""
bouncing(metric=KerrSchild(1.0); amplitude=2.0, period=40.0) =
    MappedMetric(metric, Bounce(amplitude, period))

struct Rotation
    ω::Float64
end
function (f::Rotation)(x)
    s, c = sin(f.ω * x[1]), cos(f.ω * x[1])
    X, Y = c * x[2] - s * x[3], s * x[2] + c * x[3]
    o, z = one(s), zero(s)
    return SVector(x[1], X, Y, x[4]),
           SMatrix{4,4}(o, -f.ω * Y, f.ω * X, z, z, c, s, z, z, -s, c, z, z, z, z, o)
end

"""
    rotating(metric; ω = 0.1)

`metric` in uniformly rotating coordinates, `φ → φ + ωt`. For a Kerr-Schild hole at
rest `bondi_exact` has the closed form, that of Barkett et al. (2020), Eq. (147).
"""
rotating(metric=KerrSchild(1.0); ω=0.1) = MappedMetric(metric, Rotation(ω))

function bondi_exact(m::MappedMetric{<:KerrSchild,Rotation}, u, r, n)
    U = im * m.map.ω * hypot(n[1], n[2])        # U^φ = −ω
    z = zero(U)
    return (; β=0.0, Q=z, U, W=-2 * m.metric.mass / r^2, J=z, ∂rU=z, ∂rJ=z, Hr=z)
end

struct OutgoingGaugeWave
    amplitude::Float64
    w::Float64
    phase::Float64
    u0::Float64
    k::Float64
end
# `F(u)` and `F′(u)`, Barkett et al. (2020), Eq. (150).
function gauge_profile(f::OutgoingGaugeWave, u)
    s, c = sin(f.w * u + f.phase), cos(f.w * u + f.phase)
    e = f.amplitude * exp(-((u - f.u0) / f.k)^2)
    return e * s, e * (f.w * c - 2 * (u - f.u0) / f.k^2 * s)
end
function (f::OutgoingGaugeWave)(x)
    y = x[SVector(2, 3, 4)]
    r = sqrt(dot(y, y))
    F, dF = gauge_profile(f, x[1] - r)
    o, z = one(r), zero(r)
    d = -(dF / r + F / r^2) * y / r
    return SVector(x[1] + F / r, y[1], y[2], y[3]),
           SMatrix{4,4}(1 + dF / r, z, z, z, d[1], o, z, z, d[2], z, o, z, d[3], z, z, o)
end

"""
    gauge_wave(; mass = 0, amplitude = 1, w = 0.5, phase = 0.01, u0 = 40, k = 10)

An outgoing gauge wave on Minkowski, or on a Kerr-Schild hole of the given `mass` at
the origin: `t → t + F(t − r)/r`, `F` a sine-Gaussian, Barkett et al. (2020), Eqs.
(149) and (150). The metric is singular at the origin. `bondi_exact` has a closed form
on the worldtube `r = R`, and only there: `u` is the worldtube's time.
"""
gauge_wave(; mass=0.0, amplitude=1.0, w=0.5, phase=0.01, u0=40.0, k=10.0) =
    MappedMetric(KerrSchild(mass), OutgoingGaugeWave(amplitude, w, phase, u0, k))

function bondi_exact(m::MappedMetric{<:KerrSchild,OutgoingGaugeWave}, u, r, n)
    E = 1 + gauge_profile(m.map, u - r)[2] / r
    z = 0.0im
    return (; β=log(E) / 2, Q=z, U=z, W=((1 - 2 * m.metric.mass / r) * E - 1) / r, J=z,
            ∂rU=z, ∂rJ=z, Hr=z)
end
