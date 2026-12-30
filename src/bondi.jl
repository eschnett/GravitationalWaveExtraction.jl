# The Bondi–Sachs data on the worldtube. `CODE.md`, "The Bondi–Sachs data on the
# worldtube", has the formulas and their sources.

"""
    BONDI_QUANTITIES

The names and the spin weights of the fields of a [`BondiWorldtube`](@ref).
"""
const BONDI_QUANTITIES = (R=0, ∂uR=0, ðR=1, β=0, Q=1, U=1, W=0, J=2, H=2,
                          ∂rβ=0, ∂rU=1, ∂rJ=2, Hr=2)

"""
    BondiWorldtube

The Bondi–Sachs data on a worldtube at one time, from [`bondi_worldtube`](@ref):
values at the points of the `sphere`, each a matrix as the sphere's `points`. The
metric is

    ds² = −(e^{2β} (1 + r W) − r² h_AB U^A U^B) du² − 2 e^{2β} du dr
          − 2 r² h_AB U^B du dx^A + r² h_AB dx^A dx^B

and `u` and the angles are the worldtube's `t`, `θ` and `φ`, constant along the
outgoing null rays.

| field | meaning | spin weight |
|---|---|---|
| `R` | the worldtube's Bondi radius `r` | 0 |
| `∂uR` | `∂_u R(u, x^A)` along the worldtube | 0 |
| `ðR` | `ð R(u, x^A)` along the worldtube | 1 |
| `β`, `W` | from the metric | 0 |
| `U` | `U^A q_A` | 1 |
| `Q` | `r² e^{−2β} q^A h_AB ∂_r U^B` | 1 |
| `J` | `½ q^A q^B h_AB` | 2 |
| `H` | `∂_u J` at fixed `y = 1 − 2R/r`, so along the worldtube | 2 |
| `∂rβ`, `∂rU`, `∂rJ` | `∂_r` at fixed `u` and angles | 0, 1, 2 |
| `Hr` | `∂_u J` at fixed Bondi radius `r` | 2 |

`R`, `∂uR`, `β`, `W` and `∂rβ` are real. At the worldtube `∂_y = (R/2) ∂_r`. The
weights are [`BONDI_QUANTITIES`](@ref), and [`bondi_modes`](@ref) has the modes.
"""
struct BondiWorldtube
    t::Float64
    sphere::ExtractionSphere
    R::Matrix{Float64}
    ∂uR::Matrix{Float64}
    ðR::Matrix{ComplexF64}
    β::Matrix{Float64}
    Q::Matrix{ComplexF64}
    U::Matrix{ComplexF64}
    W::Matrix{Float64}
    J::Matrix{ComplexF64}
    H::Matrix{ComplexF64}
    ∂rβ::Matrix{Float64}
    ∂rU::Matrix{ComplexF64}
    ∂rJ::Matrix{ComplexF64}
    Hr::Matrix{ComplexF64}
end

"""
    bondi_modes(b::BondiWorldtube, name::Symbol)

The modes of one field of `b`, of its spin weight in [`BONDI_QUANTITIES`](@ref):
mode `(l, m)` at `l² + l + m + 1`.
"""
function bondi_modes(b::BondiWorldtube, name::Symbol)
    haskey(BONDI_QUANTITIES, name) || throw(ArgumentError(
        "there is no Bondi–Sachs quantity `$name`; the names are " *
        join(keys(BONDI_QUANTITIES), ", ")))
    return transform(b.sphere.grid, complex(getfield(b, name)), BONDI_QUANTITIES[name])
end

# `ð` of the values `f` of a field of spin `s`.
function eth(grid, f::AbstractMatrix, s::Integer)
    return evaluate(grid, ash_eth(grid, transform(grid, complex(f), s), s), s + 1)
end

# `q^A ∂_A n^i = −(e_θ + i e_φ)^i` at the point in the direction `n`: the dyad as a
# complex vector tangent to the unit sphere.
@inline function dyad_vector(n::SVector{3})
    s = hypot(n[1], n[2])
    c, d = n[1] / s, n[2] / s
    return SVector(complex(-n[3] * c, d), complex(-n[3] * d, -c), complex(s, zero(s)))
end

const SPATIAL = SVector(2, 3, 4)
@inline spacetime(v::SVector{3}) = SVector(zero(eltype(v)), v[1], v[2], v[3])
# The bilinear `a^μ g_μν b^ν`, without the conjugate that `dot` takes.
@inline contract(a, g, b) = sum(a .* (g * b))

# The derivative of the null generator `ℓ^μ` along whatever `dg` is the derivative of
# the metric along, `dn` that of the coordinate normal `n_i`. `dg` and `dn` may be
# complex.
@inline function generator_derivative(dg, dn, n, g, ℓ, s, σ, N, α, β, γu)
    dγs = dg[SPATIAL, SPATIAL] * s
    ds = -γu * dγs + s * (sum(s .* dγs) / 2) + (γu * dn - s * sum(s .* dn)) / σ
    dα, dβ = lapse_shift_derivative(dg, α, β, γu)
    dνt = -dα / α^2
    dν = β * (dα / α^2) - dβ / α
    βl = g[SPATIAL, 1]
    dN = dα - sum(dg[SPATIAL, 1] .* s) - sum(βl .* ds)
    dνs = SVector(dνt, dν[1] + ds[1], dν[2] + ds[2], dν[3] + ds[3])
    return (dνs - ℓ * dN) / N
end

# What the first pass over the sphere leaves for the second: the metric in the affine
# null coordinates `(u, λ, x^A)`, contracted with the dyad, and the Bondi radius.
#
#     a = ½ q^A q^B g_AB,  k = ½ q^A q̄^B g_AB,  c = q^A g_uA,
#
# with their `∂_u` at fixed `λ` and their `∂_λ`.
#
# `N = −g(ν + s, ∂_t)` is positive where the rays leave the worldtube outwards.
struct NullMetric
    N::Float64
    guu::Float64
    c::ComplexF64
    ∂λc::ComplexF64
    a::ComplexF64
    ∂ua::ComplexF64
    ∂λa::ComplexF64
    k::Float64
    ∂uk::Float64
    ∂λk::Float64
    R::Float64
    ∂uR::Float64
    ∂λR::Float64
end

# At the point `radius·n` from the centre. `m` is the dyad vector.
@inline function null_metric(jet::MetricJet, n::SVector{3}, m::SVector{3}, radius)
    g = jet.g
    α, β, _, γu = lapse_shift(g)
    γn = γu * n
    σ = sqrt(dot(n, γn))
    s = γn / σ
    N = α - dot(g[SPATIAL, 1], s)
    ℓ = SVector(1 / α, s[1] - β[1] / α, s[2] - β[2] / α, s[3] - β[3] / α) / N

    p = radius * m                              # q^A ∂_A x^i
    P = spacetime(p)
    ∂λg = ℓ[1] * jet.∂tg + along(jet.∂g, ℓ[SPATIAL])
    ∂uℓ = generator_derivative(jet.∂tg, zero(n), n, g, ℓ, s, σ, N, α, β, γu)
    ðℓ = generator_derivative(along(jet.∂g, p), m, n, g, ℓ, s, σ, N, α, β, γu)

    a = contract(P, g, P) / 2
    k = real(contract(P, g, conj(P))) / 2
    ∂ua = contract(P, jet.∂tg, P) / 2
    ∂uk = real(contract(P, jet.∂tg, conj(P))) / 2
    ∂λa = contract(P, ∂λg, P) / 2 + contract(ðℓ, g, P)
    ∂λk = real(contract(P, ∂λg, conj(P)) / 2 + contract(ðℓ, g, conj(P)))
    c = sum(P .* g[:, 1])
    ∂λc = sum(ðℓ .* g[:, 1]) + sum(P .* ∂λg[:, 1]) + contract(P, g, ∂uℓ)

    R = (k^2 - abs2(a))^(1 / 4)
    ∂uR = (k * ∂uk - real(conj(a) * ∂ua)) / (2R^3)
    ∂λR = (k * ∂λk - real(conj(a) * ∂λa)) / (2R^3)
    return NullMetric(N, g[1, 1], c, ∂λc, a, ∂ua, ∂λa, k, ∂uk, ∂λk, R, ∂uR, ∂λR)
end

# The Bondi–Sachs quantities at a point, in the order of `BONDI_QUANTITIES`, from the
# null metric and from `ðR` and `ð∂_λR` along the sphere.
@inline function bondi_point(z::NullMetric, ðR, ð∂λR)
    (; a, ∂ua, ∂λa, k, ∂λk, c, ∂λc, R, ∂uR, ∂λR) = z
    J = a / R^2
    K = k / R^2
    H = ∂ua / R^2 - 2 * ∂uR / R * J
    ∂λJ = ∂λa / R^2 - 2 * ∂λR / R * J
    ∂λK = real(conj(J) * ∂λJ) / K
    β = -log(∂λR) / 2
    ∂λβ = R / (8 * ∂λR) * (abs2(∂λJ) - ∂λK^2)

    # `q_A g^AB w_B` from `w = q^A w_A`, and the same with `∂_λ g^AB`.
    up(w) = (k * w - a * conj(w)) / R^4
    ∂λup(w) = (∂λk * w - ∂λa * conj(w)) / R^4 - 4 * ∂λR / R * up(w)
    G = up(c)                                   # q_A g^λA
    ∂λG = up(∂λc) + ∂λup(c)
    gλλ = -z.guu + real(G * conj(c))
    U = -(G + up(ðR) / ∂λR)
    ∂λU = -(∂λG + up(ð∂λR) / ∂λR + ∂λup(ðR) / ∂λR) + 2 * ∂λβ * (U + G)
    Q = R^2 * (J * conj(∂λU) + K * ∂λU)
    W = (∂λR * gλλ + 2 * (real(G * conj(ðR)) - ∂uR) + real(up(ðR) * conj(ðR)) / ∂λR - 1) / R

    ∂rJ = ∂λJ / ∂λR
    return (R, ∂uR, ðR, β, Q, U, W, J, H, ∂λβ / ∂λR, ∂λU / ∂λR, ∂rJ, H - ∂uR * ∂rJ)
end

"""
    bondi_worldtube(w::WorldtubeModes; lmax) -> BondiWorldtube
    bondi_worldtube(s::WorldtubeSample) -> BondiWorldtube

The Bondi–Sachs data on the worldtube. The first form takes the modes of the metric
and of its `∂_r` and `∂_t`, as a worldtube file has them (`read_worldtube(path)[n]`),
and forms the angular derivatives spectrally; the result is on the grid of `lmax`,
that of the modes unless a larger one is given. The second takes the derivatives
from the sample's provider, at the sphere's points; the two agree as the sphere's
`lmax` grows.

The worldtube has to be outside any horizon and the outgoing null cones from it have to
expand, `∂_λ R > 0`; anything else is an `ArgumentError`. The vacuum
equations are used for `Q`, `∂rU` and `∂rβ`, and only for them.
"""
function bondi_worldtube(w::WorldtubeModes; lmax::Integer=lmax(w.sphere))
    sphere, jets = metric_jets(w, lmax)
    return bondi_worldtube(jets, sphere, w.t)
end

bondi_worldtube(s::WorldtubeSample) = bondi_worldtube(s.jets, s.sphere, s.t)

function bondi_worldtube(jets::AbstractMatrix{<:MetricJet}, sphere::ExtractionSphere, t)
    ms = dyad_vector.(sphere.normals)
    zs = null_metric.(jets, sphere.normals, ms, sphere.radius)
    all(z -> z.N > 0, zs) || throw(ArgumentError(
        "$sphere at t = $t is not a timelike worldtube whose outgoing light rays leave " *
        "it: the lapse less the outward shift, α − β_i s^i, is down to " *
        "$(minimum(z -> z.N, zs)); it is inside a horizon, or the metric is wrong"))
    all(z -> z.∂λR > 0, zs) || throw(ArgumentError(
        "the outgoing null cone from $sphere at t = $t does not expand everywhere " *
        "(the smallest ∂_λ R is $(minimum(z -> z.∂λR, zs))), and there are no " *
        "Bondi–Sachs coordinates on it; the worldtube is too close to a horizon or " *
        "the metric is not resolved"))
    ðR = eth(sphere.grid, [z.R for z in zs], 0)
    ð∂λR = eth(sphere.grid, [z.∂λR for z in zs], 0)
    values = bondi_point.(zs, ðR, ð∂λR)
    return BondiWorldtube(t, sphere, ntuple(k -> getindex.(values, k), 13)...)
end

# The metric and its first derivatives at the points of `w`'s sphere, or of the same
# sphere with a finer grid, from the modes alone: `∂_i f = n_i ∂_r f + (the angular
# part)`, and `ðf = q^A ∂_A f` is minus the components of the angular part times the
# radius along `e_θ` and `e_φ`.
function metric_jets(w::WorldtubeModes, lnew::Integer)
    lold = lmax(w.sphere)
    lnew ≥ lold || throw(ArgumentError(
        "lmax = $lnew is below the modes' own, $lold, and would cut the metric"))
    sphere = lnew == lold ? w.sphere :
             ExtractionSphere(w.sphere.center, w.sphere.radius, lnew)
    grid = sphere.grid
    padded(name) = [w[name]; zeros(ComplexF64, (lnew + 1)^2 - (lold + 1)^2)]
    names = first.(METRIC_COMPONENTS)
    value(prefix) = stack(real.(evaluate(grid, padded(Symbol(prefix, "g_", ab)), 0))
                          for ab in names)
    ðg = stack(evaluate(grid, ash_eth(grid, padded(Symbol("g_", ab)), 0), 1)
               for ab in names)
    return sphere, assemble_jets(sphere, value(""), value("dr_"), value("dt_"), ðg)
end

function assemble_jets(sphere, g, ∂rg, ∂tg, ðg)
    # The place of `g_ab` in `METRIC_COMPONENTS`.
    place = SMatrix{4,4,Int}(1, 2, 3, 4, 2, 5, 6, 7, 3, 6, 8, 9, 4, 7, 9, 10)
    return map(CartesianIndices(sphere.normals)) do ij
        n = sphere.normals[ij]
        m = dyad_vector(n)
        at(f) = SMatrix{4,4}(ntuple(k -> f[ij, place[k]], Val(16)))
        r, d = at(∂rg), at(ðg)
        ∂g = SArray{Tuple{4,4,3}}(r[a, b] * n[i] +
                                  real(d[a, b] * conj(m[i])) / sphere.radius
                                  for a in 1:4, b in 1:4, i in 1:3)
        MetricJet1(at(g), ∂g, at(∂tg))
    end
end
