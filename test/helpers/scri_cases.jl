# Waveforms whose exact value is known, for `scri_tests` and `scripts/check_scri.jl`.

using AbstractSphericalHarmonics: EquiangularGrid
using LinearAlgebra: normalize
using SpacetimeMetrics: KerrSchild, Minkowski, translate
using StaticArrays
using GravitationalWaveExtraction
using GravitationalWaveExtraction: evaluate, transform

isdefined(@__MODULE__, :Moving) || include("evolution_cases.jl")
isdefined(@__MODULE__, :TeukolskyWave) || include("teukolsky.jl")

"""
    extract(metric, sphere, u0, u1, h; J, flatten = false, n = 12, step = h, lmax,
            reset = :linear)

The evolution of the worldtube `sphere` of `metric` in the partially flat gauge and its
waveform: `(; w, ev)`. `J` on the first cone is the cubic ansatz, or the one given, which with
`flatten` is in the worldtube's own coordinates.
"""
function extract(metric, sphere, u0, u1, h; J=nothing, flatten=false, n=12, step=h,
                 lmax=GravitationalWaveExtraction.lmax(sphere), reset=:linear)
    cone = NullCone(GravitationalWaveExtraction.lmax(sphere), n)
    gauge = PartiallyFlatGauge()
    if flatten
        flat = flatten_scri(cone, J)
        J, gauge = flat.J, PartiallyFlatGauge(flat.directions)
    end
    ev = CharacteristicEvolution(cone, worldtube_source(metric, sphere, u0, u1, h); J, gauge,
                                 reset)
    o = ScriObserver(ev; lmax, step)
    evolve!(ev; observer=o)
    return (; w=waveform(o), ev)
end

# From the exact `J` at `u0`, whose rays are in `volume`.
extract_exact(c::Moving, volume, u0, u1, (l, n, h); kw...) =
    extract(c.metric, tube(c, l), u0, u1, h; J=exact_J(volume, NullCone(l, n)), flatten=true,
            n, kw...)

# The wavy surface on the sphere of the angles `moving_angles(u, n̂)`.
moving_angles(u, n) = normalize(n + 0.1 * SVector(n[2] * n[3] + 0.3 * sin(0.5u),
                                                  n[1] * sin(0.7u),
                                                  0.5 * n[1] * n[2] * cos(0.4u)))

"""
    linearised_errors(m::LinearizedBondi, l, n, h; R = 5, u1 = 8)

The largest errors over the modes and times of the news, `Ψ₄` and the strain less its first
value, from the exact `J` on the first cone; and the largest mode of the news.
"""
function linearised_errors(m, l, n, h; R=5.0, u1=8.0)
    sphere = ExtractionSphere((0, 0, 0), R, l)
    y = NullCone(l, n).radial.y
    # The solution's retarded time is `t − R`.
    J = [bondi_exact(m, -R, y == 1 ? 1e100 : 2R / (1 - y), x).J for x in sphere.normals, y in y]
    (; w) = extract(m, sphere, 0.0, u1, h; J, flatten=true, n)
    # `N` is a sum of `Re(c e^{iνu})`, so that a quarter of a period earlier it is `ν` times
    # its integral, and later its derivative over `ν`.
    quarter = π / 2m.ν
    news(shift) = stack(t -> transform(sphere.grid, [news_exact(m, t - R + shift, x)
                                                     for x in sphere.normals], -2), w.t)
    N, S = news(0.0), news(-quarter) / m.ν
    size(f) = maximum(abs, f)
    return (; news=size(w[:news] - N), psi4=size(w[:psi4] + m.ν * news(quarter)),
            strain=size((w[:strain] .- w[:strain][:, 1]) - (S .- S[:, 1])), largest=size(N), w)
end

# The `(2, 0)` mode of the Teukolsky wave's strain at scri⁺, `∂_u^k` of it.
teukolsky_strain(m, u, k=0) =
    3 / 4 * sqrt(32π / 15) * teukolsky_derivatives(m, float(u), Val(8))[5 + k]

# The `(2, 0)` modes of its `Ψ₁` and `Ψ₀` at scri⁺, to first order: the identities
# `Ψ₃ = ½ ðN` and `∂Ψ_k = −½ ðΨ_{k+1}` from the strain down (`CODE.md`, "The identities among
# the outputs"), `ð` on `ℓ = 2` being the factors `2, √6, √6, 2` for `s = −2 … 1`.
teukolsky_psi1(m, u) = 3 / 2 * teukolsky_strain(m, u, -1)
teukolsky_psi0(m, u) = -3 / 2 * teukolsky_strain(m, u, -2)

"""
    teukolsky_errors(; a, R, h, n = 12, l = 8, from = -6, to = 8, reset = :linear)

The Teukolsky wave of width 1 from a worldtube of radius `R`, from `R + from` to `R + to`: the
largest errors of the strain (less its first value), the news and `Ψ₄` in the `(2, 0)` mode,
each over the largest value of the exact one, and the largest other mode of the strain over
that of `(2, 0)`.
"""
function teukolsky_errors(; a, R, h, n=12, l=8, from=-6.0, to=8.0, reset=:linear)
    m = TeukolskyWave(; amplitude=a, width=1.0)
    (; w) = extract(m, ExtractionSphere((0, 0, 0), R, l), R + from, R + to, h; n, reset)
    size(f) = maximum(abs, f)
    exact(k) = [teukolsky_strain(m, t - R, k) for t in w.t]
    s = w[:strain, 2, 0] - exact(0)
    others = copy(w[:strain])
    others[7, :] .= 0
    return (; strain=size(s .- s[1]) / size(exact(0)),
            news=size(w[:news, 2, 0] - exact(1)) / size(exact(1)),
            psi4=size(w[:psi4, 2, 0] + exact(2)) / size(exact(2)),
            others=size(others) / size(exact(0)), w)
end

"""
    pulse(cone, a; k = 8)

`J = a Y z (1 − z/2)^k (1 + k z/2)`, `z = 1 − y`, a wave in an otherwise flat space: with the
worldtube of flat space it is a solution until what comes in from it reaches the worldtube. It
has no `z²`, and is nearly zero, as `(1 + y)^k`, at the worldtube.
"""
function pulse(cone, a; k=8)
    f = zeros(ComplexF64, (GravitationalWaveExtraction.lmax(cone) + 1)^2)
    f[9], f[14], f[6] = 1, 0.7im, 0.4                   # (2, 2), (3, 1), (2, −1)
    Y = evaluate(cone.grid, f, 2)
    z = GravitationalWaveExtraction.one_minus_y(cone)
    return @. a * Y * z * (1 - z / 2)^k * (1 + k / 2 * z)
end

# The waveform of the pulse on a worldtube of radius 5.
pulse_waveform(l, n, h, a; k=8, u1=1.0, step=0.05) =
    extract(Minkowski(), ExtractionSphere((0, 0, 0), 5.0, l), 0.0, u1, h;
            J=pulse(NullCone(l, n), a; k), n, step).w

"""
    flat_weyl(riemann, metric, x, n) -> (ψ0, ψ1, ψ2, ψ3, ψ4)

The Weyl scalars, from the Riemann tensor `R^a_bcd` and the metric at the point `x`, in the
tetrad of flat space about the origin, `l, k = (∂_t ± ∂_r)/√2` and `m = (e_θ + i e_φ)/√2`.
"""
function flat_weyl(Rm, g, n)
    s = hypot(n[1], n[2])
    c, d = n[1] / s, n[2] / s
    m = SVector(0, n[3] * c - im * d, n[3] * d + im * c, -s) / √2
    l, k = SVector(1, n...) / √2, SVector(1, (-n)...) / √2
    m̄ = conj(m)
    low = [sum(g[a, e] * Rm[e, b, c, d] for e in 1:4) for a in 1:4, b in 1:4, c in 1:4, d in 1:4]
    C(w, x, y, z) = sum(low[a, b, c, d] * w[a] * x[b] * y[c] * z[d]
                        for a in 1:4, b in 1:4, c in 1:4, d in 1:4)
    return (C(l, m, l, m), C(l, k, l, m), C(l, m, m̄, k), C(l, k, m̄, k), C(k, m̄, k, m̄))
end
