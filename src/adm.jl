# The ADM surface integrals on a sphere. `CODE.md`, "The ADM integrals".

"""
    ADMIntegrals(t, radius, energy, momentum, angular_momentum)

What [`adm_integrals`](@ref) returns. `energy` is the ADM mass in the sense of
the time component of the 4-momentum, `γM` for a boosted hole, and
`sqrt(energy^2 - sum(abs2, momentum))` is the invariant one. `angular_momentum`
is about the sphere's centre.
"""
struct ADMIntegrals
    t::Float64
    radius::Float64
    energy::Float64
    momentum::SVector{3,Float64}
    angular_momentum::SVector{3,Float64}
end

"""
    adm_integrals(s::WorldtubeSample; form = :linear) -> ADMIntegrals

The ADM energy, momentum and angular momentum as integrals over the sample's
sphere, from first derivatives of the metric.

- `form = :linear` has the integrands of the theory linearised about
  Minkowski in the provider's coordinates. For a Kerr-Schild metric, of any
  boost and spin, it is exact at every radius that encloses the hole.
- `form = :physical` has the physical metric and extrinsic curvature in them.

Both have the same limit at infinity in asymptotically flat coordinates, and
their difference at a finite radius says how far that is.
"""
function adm_integrals(s::WorldtubeSample; form::Symbol=:linear)
    density = form === :linear ? linear_adm_density :
              form === :physical ? physical_adm_density :
              throw(ArgumentError("the ADM integrals have the forms :linear and " *
                                  ":physical, got :$form"))
    R = s.sphere.radius
    f = density.(s.jets, s.sphere.normals)
    # The integral of a scalar is √(4π) times its (0, 0) mode.
    integral(q) = sqrt(4π) * R^2 * real(first(transform(s.sphere.grid, complex.(q), 0)))
    E = integral(first.(f)) / 16π
    p = last.(f)
    L = cross.(R * s.sphere.normals, p)
    vector(q) = SVector(ntuple(i -> integral(getindex.(q, i)) / 8π, Val(3)))
    return ADMIntegrals(s.t, R, E, vector(p), vector(L))
end

# The integrands of `16π E` and of `8π P_i`.
function linear_adm_density(jet::MetricJet, n)
    ∂g, ∂tg = jet.∂g, jet.∂tg
    e = sum(n[i] * (∂g[i+1, j+1, j] - ∂g[j+1, j+1, i]) for i in 1:3, j in 1:3)
    K = SMatrix{3,3}(-(∂tg[i+1, j+1] - ∂g[1, j+1, i] - ∂g[1, i+1, j]) / 2
                     for i in 1:3, j in 1:3)
    return e, K * n - tr(K) * n
end

function physical_adm_density(jet::MetricJet, n)
    (; γ, γu, ∂γ, K) = extrinsic_curvature(jet)
    sqrtγ = sqrt(det(γ))
    nu = γu * n
    e = sqrtγ * sum(γu[i, j] * nu[k] * (∂γ[i, k, j] - ∂γ[i, j, k])
                    for i in 1:3, j in 1:3, k in 1:3)
    return e, sqrtγ * (K * nu - dot(γu, K) * n)
end
