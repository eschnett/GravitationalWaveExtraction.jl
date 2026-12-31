# `Ψ₄` at finite radius, from the metric and its first and second derivatives.
# `CODE.md`, "`Ψ₄` at finite radius", has every formula and its source.

const I3 = SVector(2, 3, 4)     # the spatial indices of a 4-metric

# `v^i A_ijk…` and the like are written out as generators over 1:3; the arrays
# are static, so nothing allocates.

# `K_ij = −(∂_t γ_ij − D_i β_j − D_j β_i)/(2α)` and what goes into it. `S_ij` is
# the bracket, with `2 Γ^k_ij β_k = β^k (∂_i γ_jk + ∂_j γ_ik − ∂_k γ_ij)`.
@inline function extrinsic_curvature(jet::MetricJet)
    α, β, γ, γu = lapse_shift(jet.g)
    ∂γ = jet.∂g[I3, I3, :]
    ∂βl = jet.∂g[1, I3, :]                              # ∂βl[j, i] = ∂_i β_j
    S = SMatrix{3,3}(jet.∂tg[i+1, j+1] - ∂βl[j, i] - ∂βl[i, j] +
                     sum(β[k] * (∂γ[j, k, i] + ∂γ[i, k, j] - ∂γ[i, j, k]) for k in 1:3)
                     for i in 1:3, j in 1:3)
    return (; α, β, γ, γu, ∂γ, K=-S / (2α))
end

"""
    curvature(jet::MetricJet2) -> (; γ, γu, K, ∂K, Ric, E, B)

The geometry of the slice at one point, from the metric's derivatives: the
spatial metric `γ_ij` and its inverse, the extrinsic curvature `K_ij` with
`∂K[i, j, k] = ∂_k K_ij`, the spatial Ricci tensor, and the electric and the
magnetic part of the Weyl tensor,

    E_ij = R_ij + K K_ij − K_ik K^k_j,     B_ij = ε_(i^{kl} D_k K_{l)j}.

`E_ij` is that only **in vacuum**: the second kind of provider has no `∂_t² g`,
and the vacuum equations take its place. The sign of `K` is
`K_ij = −(∂_t γ_ij − D_i β_j − D_j β_i)/(2α)`.
"""
function curvature(jet::MetricJet2)
    (; α, β, γ, γu, ∂γ, K) = extrinsic_curvature(jet)
    ∂∂γ = jet.∂∂g[I3, I3, :, :]
    # Γl[m, i, j] = Γ_mij and Γ[m, i, j] = Γ^m_ij.
    Γl = SArray{Tuple{3,3,3}}((∂γ[m, i, j] + ∂γ[m, j, i] - ∂γ[i, j, m]) / 2
                              for m in 1:3, i in 1:3, j in 1:3)
    Γ = SArray{Tuple{3,3,3}}(sum(γu[m, n] * Γl[n, i, j] for n in 1:3)
                             for m in 1:3, i in 1:3, j in 1:3)
    # Baumgarte and Shapiro's form of the Ricci tensor.
    Ric = SMatrix{3,3}(
        sum(γu[k, l] * ((∂∂γ[k, j, i, l] + ∂∂γ[i, l, k, j] -
                         ∂∂γ[k, l, i, j] - ∂∂γ[i, j, k, l]) / 2 +
                        sum(Γ[m, i, l] * Γl[m, k, j] - Γ[m, i, j] * Γl[m, k, l]
                            for m in 1:3))
            for k in 1:3, l in 1:3) for i in 1:3, j in 1:3)

    # ∂_m of the lapse and the shift, and then of `K = −S/(2α)`.
    dlapse_shift = ntuple(m -> lapse_shift_derivative(jet.∂g[:, :, m], α, β, γu), Val(3))
    ∂S(i, j, m) = jet.∂∂tg[i+1, j+1, m] - jet.∂∂g[1, j+1, i, m] - jet.∂∂g[1, i+1, j, m] +
                  sum(dlapse_shift[m][2][k] * (∂γ[j, k, i] + ∂γ[i, k, j] - ∂γ[i, j, k]) +
                      β[k] * (∂∂γ[j, k, i, m] + ∂∂γ[i, k, j, m] - ∂∂γ[i, j, k, m])
                      for k in 1:3)
    ∂K = SArray{Tuple{3,3,3}}(-∂S(i, j, m) / (2α) - K[i, j] * dlapse_shift[m][1] / α
                              for i in 1:3, j in 1:3, m in 1:3)

    KK = K * γu * K
    E = Ric + dot(γu, K) * K - KK
    # DK[l, j, k] = D_k K_lj, and the curl on its first index.
    DK = SArray{Tuple{3,3,3}}(∂K[l, j, k] - sum(Γ[m, k, l] * K[m, j] + Γ[m, k, j] * K[l, m]
                                                for m in 1:3)
                              for l in 1:3, j in 1:3, k in 1:3)
    curl = SMatrix{3,3}(DK[mod1(p + 2, 3), j, mod1(p + 1, 3)] -
                        DK[mod1(p + 1, 3), j, mod1(p + 2, 3)] for p in 1:3, j in 1:3)
    B = γ * curl / sqrt(det(γ))
    return (; γ, γu, K, ∂K, Ric, E=(E + E') / 2, B=(B + B') / 2)
end

"""
    radial_triad(γ, n; tetrad = :coordinate) -> (er, eθ, eφ)

The radial triad at a point in the direction `n` from the sphere's centre,
orthonormal in the spatial metric `γ` and right-handed, as contravariant vectors.
`e_φ` is along `(−n_y, n_x, 0)` and `e_θ` is the cross product of `e_φ` and `e_r`
in both of them:

- `tetrad = :coordinate` has for `e_r` the coordinate radial direction `n`, made
  orthogonal to `e_φ`. Gram–Schmidt in this order is the Einstein Toolkit's
  WeylScal4's.
- `tetrad = :normal` has for `e_r` the unit normal of the coordinate sphere,
  `γ^ij n_j` normalised, so that `e_θ` and `e_φ` are tangent to the sphere.

They are the same where `γ_rθ = γ_rφ = 0`. Neither exists where `n` is along `z`;
an `EquiangularGrid` has no point there.
"""
@inline radial_triad(γ::SMatrix{3,3}, n::SVector{3}; tetrad::Symbol=:coordinate) =
    radial_triad(tetrad_choice(tetrad), γ, n)

# The choice is a type, so that the code for each tetrad is compiled without the
# other's: with a branch in it, the default's `Ψ₄` changes in its last bits.
tetrad_choice(tetrad::Symbol) =
    tetrad === :coordinate ? Val(:coordinate) :
    tetrad === :normal ? Val(:normal) :
    throw(ArgumentError("the tetrads of Ψ₄ are :coordinate, WeylScal4's, and :normal, " *
                        "from the sphere's unit normal, got :$tetrad"))

@inline function radial_triad(::Val{tetrad}, γ, n) where {tetrad}
    unit(v) = v / sqrt(dot(v, γ * v))
    eφ = unit(SVector(-n[2], n[1], zero(n[1])))
    er = tetrad === :normal ? unit(inv(γ) * n) : unit(n - dot(eφ, γ * n) * eφ)
    # √γ γ^{ad} [dbc] e_φ^b e_r^c: a unit vector, and orthogonal to both.
    eθ = unit(sqrt(det(γ)) * (inv(γ) * cross(eφ, er)))
    return er, eθ, eφ
end

"""
    psi4(jet::MetricJet2, n; tetrad = :coordinate) -> Complex

`Ψ₄ = C_abcd k^a m̄^b k^c m̄^d = (E_ij − i B_ij) m̄^i m̄^j` at one point in the
direction `n` from the sphere's centre, with `k = (ν − e_r)/√2`, `ν` the unit
normal of the slice, and `m = (e_θ + i e_φ)/√2` from [`radial_triad`](@ref). The
metric is taken to solve the vacuum equations. For an outgoing wave far out it
is `−∂_t² (h₊ − i h×)`.

`tetrad = :coordinate` starts from the coordinate radial direction, as WeylScal4;
with `tetrad = :normal`, `e_r` is the unit normal of the coordinate sphere, and so
`k` is one of the sphere's null normals and `m` is tangent to it.
"""
psi4(jet::MetricJet2, n::SVector{3}; tetrad::Symbol=:coordinate) =
    psi4(tetrad_choice(tetrad), jet, n)

@noinline function psi4(choice::Val, jet::MetricJet2, n)
    (; γ, E, B) = curvature(jet)
    _, eθ, eφ = radial_triad(choice, γ, n)
    Q = complex.(E, -B)
    # m̄^i m̄^j Q_ij without conjugating, which `dot` would do.
    return (sum(eθ .* (Q * eθ)) - sum(eφ .* (Q * eφ))) / 2 - im * sum(eθ .* (Q * eφ))
end

"""
    psi4(s::WorldtubeSample; tetrad = :coordinate) -> Matrix{ComplexF64}

`Ψ₄` at the points of the sample's sphere, with the tetrad `:coordinate` or
`:normal`. The sample has to be of a provider of the second kind,
[`MetricJet2`](@ref).
"""
psi4(s::WorldtubeSample{MetricJet2}; tetrad::Symbol=:coordinate) =
    psi4.(tetrad_choice(tetrad), s.jets, s.sphere.normals)
psi4(::WorldtubeSample{MetricJet1}; tetrad::Symbol=:coordinate) = throw(ArgumentError(
    "Ψ₄ needs second derivatives of the metric, and this sample is of a provider " *
    "that returns MetricJet1; it takes one that returns MetricJet2, such as " *
    "`analytic_provider(m, t; order = 2)`"))

"""
    Psi4Modes(t, radius, lmax, modes)

The modes of `R Ψ₄`, of spin weight −2, on a sphere of coordinate radius
`radius` at time `t`, up to `lmax`: mode `(l, m)` is `modes[l² + l + m + 1]`, and
the entries with `l < 2` are zero.
"""
struct Psi4Modes
    t::Float64
    radius::Float64
    lmax::Int
    modes::Vector{ComplexF64}
    function Psi4Modes(t, radius, lmax, modes)
        length(modes) == (lmax + 1)^2 || throw(ArgumentError(
            "the modes up to lmax = $lmax are $((lmax + 1)^2), got $(length(modes))"))
        return new(t, radius, lmax, modes)
    end
end

"""
    psi4_modes(s::WorldtubeSample; lmax = 8, tetrad = :coordinate) -> Psi4Modes

The spin −2 transform of `R Ψ₄`, taken at the sphere's own `lmax` and cut to the
one asked for. The sphere has to resolve the field and not only the reported
modes: what lies above the sphere's `lmax` is aliased into all of them.

`tetrad` is [`psi4`](@ref)'s, `:coordinate` or `:normal`. The result does not
record it.
"""
function psi4_modes(s::WorldtubeSample; lmax::Integer=8, tetrad::Symbol=:coordinate)
    L = GravitationalWaveExtraction.lmax(s.sphere)
    2 ≤ lmax ≤ L || throw(ArgumentError(
        "the modes of Ψ₄ start at l = 2 and a sphere of lmax = $L has none above " *
        "that, so lmax = $lmax cannot be reported from it"))
    modes = transform(s.sphere.grid, s.sphere.radius * psi4(s; tetrad), -2)
    return Psi4Modes(s.t, s.sphere.radius, lmax, modes[1:(lmax + 1)^2])
end
