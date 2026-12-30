# The partially flat gauge: angular coordinates in which `U` vanishes at scri⁺, the
# worldtube's data in them, and the inertial time. `CODE.md`, "The partially flat gauge",
# has the formulas and their derivation.

"""
    PartiallyFlatGauge(directions = nothing)

The Bondi-like coordinates `(u, r̂, x̂)` whose angles are constant along the generators of
scri⁺, so that `U` and `J` vanish there. `u` is the worldtube's time still. It evolves

- `directions[i, j, :]`, the unit vector to the point `x(u, x̂)` of the worldtube that the
  cone's grid point `x̂ = (θ_i, φ_j)` is on the ray of. It starts as the grid's own point,
  or as the array `directions` if one is given;
- `time`, the inertial retarded time at scri⁺, which starts as the worldtube's time.

`J` on the first cone has to be given in these coordinates, and vanish at scri⁺; the default
of [`CharacteristicEvolution`](@ref) does. [`flatten_scri`](@ref) takes a `J` in the
worldtube's own coordinates to them, and returns the `directions`.
"""
struct PartiallyFlatGauge <: ConeGauge
    directions::Union{Nothing,Array{Float64,3}}
    # What `inner_boundary` made for the same worldtube and state, for the two functions
    # that follow it. It is only a saving of time.
    last::Base.RefValue{Any}
end
PartiallyFlatGauge(directions=nothing) = PartiallyFlatGauge(directions, Ref{Any}(nothing))
Base.show(io::IO, g::PartiallyFlatGauge) =
    print(io, "PartiallyFlatGauge(", g.directions === nothing ? "" : "…", ")")

const HARMONICS = Dict{Tuple{Int,Int},SpinHarmonics}()
const HARMONICS_LOCK = ReentrantLock()
spin_harmonics(s, lmax) = @lock HARMONICS_LOCK get!(() -> SpinHarmonics(s, lmax), HARMONICS,
                                                    (Int(s), Int(lmax)))

grid_directions(grid) = [(θφ = ash_point_coord(grid, ij);
                          SVector(sin(θφ[1]) * cos(θφ[2]), sin(θφ[1]) * sin(θφ[2]),
                                  cos(θφ[1])))
                         for ij in CartesianIndices(Tuple(ash_grid_size(grid)))]
as_array(n::AbstractMatrix{<:SVector}) = stack(k -> getindex.(n, k), 1:3)
function as_directions(x::Array{Float64,3})
    return [normalize(SVector(x[i, j, 1], x[i, j, 2], x[i, j, 3]))
            for i in axes(x, 1), j in axes(x, 2)]
end

################################################################################
# The map of the sphere

# The map `x(x̂)` of the sphere, given by unit vectors `n` at the points of `grid`:
# `ðn`, the factors `a = q̂^Â ∂_Â x^A q_A` and `b`, with the conjugate of `q̂`, and
# `ω = √(|b|² − |a|²)/2` with its `ðω`.
struct SphereMap
    n::Matrix{SVector{3,Float64}}
    ðn::Matrix{SVector{3,ComplexF64}}
    a::Matrix{ComplexF64}
    b::Matrix{ComplexF64}
    ω::Matrix{Float64}
    ðω::Matrix{ComplexF64}
end

function SphereMap(grid, n::Matrix{SVector{3,Float64}})
    parts = map(k -> eth(grid, getindex.(n, k), 0), (1, 2, 3))
    ðn = SVector{3,ComplexF64}.(parts...)
    q = map(n) do n                         # `q_A` at `x`, as `dyad_vector`
        z, _, _, c, s = sphere_point(n)
        SVector(complex(-z * c, s), complex(-z * s, -c), complex(hypot(n[1], n[2])))
    end
    a = map((q, d) -> sum(q .* d), q, ðn)
    b = map((q, d) -> sum(q .* conj(d)), q, ðn)
    ω² = @. (abs2(b) - abs2(a)) / 4
    all(>(0), ω²) || error(
        "the angular coordinates of the partially flat gauge fold over: the Jacobian of " *
        "the worldtube's angles is down to $(minimum(ω²)); lmax is too small for them, or " *
        "the worldtube's coordinates turn too fast")
    ω = sqrt.(ω²)
    return SphereMap(n, ðn, a, b, ω, eth(grid, ω, 0))
end

# `J` in the new angles, from `J` in the old ones at the same point, and the same of a
# derivative `dJ` of it that the map does not depend on.
new_J(a, b, ω, J) = (conj(b)^2 * J + a^2 * conj(J) +
                     2a * conj(b) * sqrt(1 + abs2(J))) / 4ω^2
new_dJ(a, b, ω, J, dJ) =
    (conj(b)^2 * dJ + a^2 * conj(dJ) +
     2a * conj(b) * real(conj(J) * dJ) / sqrt(1 + abs2(J))) / 4ω^2

# Fields of spin `s` on the grid, at the points of the map.
function interpolate(grid, n, s::Integer, fields::AbstractMatrix...)
    modes = map(f -> transform(grid, complex(f), s), fields)
    return interpolate_modes(spin_harmonics(s, grid.lmax), modes, n)
end

################################################################################
# The worldtube's data in the new angles

# What the first half of the hierarchy takes, and what the second needs besides. `U` is
# `𝒰`, that is `Û` and a function of the angles, `V`, which is `𝒰` at scri⁺.
struct FlatBoundary
    b::BondiWorldtube
    x::Array{Float64,3}
    map::SphereMap
    Rold::Matrix{Float64}                   # the worldtube's own R at the new points
    ∂uRold::Matrix{Float64}
    Wold::Matrix{Float64}
    dJ::Matrix{ComplexF64}                  # `H` there, in the new dyad
    R::Matrix{Float64}
    β::Matrix{Float64}
    Q::Matrix{ComplexF64}
    U::Matrix{ComplexF64}
    J::Matrix{ComplexF64}
end

function FlatBoundary(grid, b::BondiWorldtube, x::Array{Float64,3})
    map = SphereMap(grid, as_directions(x))
    (; n, ω) = map
    w = map.ðω
    R0, ∂uR0, β0, ∂rβ0, W0 = real.(interpolate(grid, n, 0, b.R, b.∂uR, b.β, b.∂rβ, b.W))
    Q0, U0 = interpolate(grid, n, 1, b.Q, b.U)
    J0, H0, ∂rJ0 = interpolate(grid, n, 2, b.J, b.H, b.∂rJ)

    R = @. ω * R0
    β = @. β0 - log(ω) / 2
    J = new_J.(map.a, map.b, ω, J0)
    dJ = new_dJ.(map.a, map.b, ω, J0, H0)
    r∂J = @. R0 * new_dJ(map.a, map.b, ω, J0, ∂rJ0)     # `r̂ ∂_r̂ = r ∂_r`
    K = @. sqrt(1 + abs2(J))
    r∂K = @. real(conj(J) * r∂J) / K
    p = @. K * w - J * conj(w)              # `q̂_Â ĥ^ÂB̂ ∂_B̂ ω`
    U = @. (conj(map.b) * U0 - map.a * conj(U0)) / 2ω^2 - exp(2β) / (R * ω) * p
    Q = @. (conj(map.b) * Q0 + map.a * conj(Q0)) / 2 +
           ((1 - 2R0 * ∂rβ0) * w + r∂J * conj(p) + r∂K * p) / ω
    return FlatBoundary(b, x, map, R0, ∂uR0, W0, dJ, R, β, Q, U, J)
end

# The rest, once the generator `V` of the map is known, `∂_u x^A = V^Â ∂_Â x^A`.
function outer_data(grid, f::FlatBoundary, V::Matrix{ComplexF64})
    (; ω) = f.map
    w = f.map.ðω
    (; Rold, R, β, J) = f
    Vlm = transform(grid, V, 1)
    ðV = evaluate(grid, ash_eth(grid, Vlm, 1), 2)
    ð̄V = evaluate(grid, ash_ethbar(grid, Vlm, 1), 0)
    ð̄J = evaluate(grid, ash_ethbar(grid, transform(grid, J, 2), 2), 1)
    ðV̄J = eth(grid, conj(V) .* J, 1)
    ðR = eth(grid, Rold, 0)
    K = @. sqrt(1 + abs2(J))
    ∂ω = @. ω / 2 * real(ð̄V) + real(V * conj(w))
    ∂uR = @. R * ((f.∂uRold + real(V * conj(ðR))) / Rold + ∂ω / ω)
    W = @. f.Wold + (ω - 1) / R - 2 * (∂ω + real((f.U - V) * conj(w))) / ω +
           exp(2β) / (R * ω^2) * (real(J * conj(w)^2) - K * abs2(w))
    H = @. f.dJ + (V * ð̄J + ðV̄J - J * ð̄V) / 2 + K * ðV
    return (; ∂uR, W, H)
end

function flat_boundary(g::PartiallyFlatGauge, cone, b, extra)
    f = g.last[]
    f isa FlatBoundary && f.b === b && f.x === extra.directions && return f
    f = FlatBoundary(cone.grid, b, extra.directions)
    g.last[] = f
    return f
end

################################################################################
# The gauge's functions

function initial_extra(g::PartiallyFlatGauge, cone, b, J)
    x = g.directions === nothing ? as_array(grid_directions(cone.grid)) :
        copy(g.directions)
    size(x) == (size(b.R)..., 3) || throw(ArgumentError(
        "the directions on $cone are an array of size $((size(b.R)..., 3)), got $(size(x))"))
    at_scri = maximum(abs, view(J, :, :, size(J, 3)))
    at_scri < 1e-3 || throw(ArgumentError(
        "J in the partially flat gauge vanishes at scri⁺, and the one given is up to " *
        "$at_scri there; `flatten_scri` transforms one in the worldtube's coordinates"))
    return (; directions=x, time=fill(b.t, size(b.R)))
end

function inner_boundary(g::PartiallyFlatGauge, cone, b, extra)
    (; R, β, Q, U) = flat_boundary(g, cone, b, extra)
    return (; R, β, Q, U)
end

function outer_boundary!(g::PartiallyFlatGauge, cone, b, extra, s)
    f = flat_boundary(g, cone, b, extra)
    V = filter_angles(cone, s.U[:, :, end], 1)
    s.U .-= V
    # Times the length of the evolved vector, which is only near one, so that a rigid rotation
    # is a linear equation and Runge–Kutta's error in it the same rotation at every angle.
    ∂n = [real.(v .* conj.(ðn)) for (v, ðn) in zip(V, f.map.ðn)]
    ∂x = as_array(∂n) .* sqrt.(sum(abs2, extra.directions; dims=3))
    return outer_data(cone.grid, f, V), (; directions=∂x, time=exp.(2 .* s.β[:, :, end]))
end

boundary_J(g::PartiallyFlatGauge, cone, b, extra) = flat_boundary(g, cone, b, extra).J

# `H` vanishes at scri⁺, and at the worldtube goes with `V` and `boundary_J`. A filter that
# changes it there makes `J` drift at scri⁺ (`CODE.md`, "The filter and the map").
keeps_ends(::PartiallyFlatGauge) = true

################################################################################
# A first cone that is not flat at scri⁺

"""
    flatten_scri(cone, J; tol = 1e-13, iterations = 50) -> (; J, directions, residual)

`J` on a cone in the worldtube's own coordinates, transformed to angles in which it vanishes
at scri⁺, for the first cone of a [`PartiallyFlatGauge`](@ref)`(directions)`. `residual` is
what is left of it there, the truncation of the sphere's grid. The angles are found by
Newton's method; of the Möbius transformations, which they are free by, it is the one nearest
to no change, to first order in `J`.
"""
function flatten_scri(cone::NullCone, J::Array{<:Number,3}; tol::Real=1e-13,
                      iterations::Integer=50)
    size(J) == size(cone) || throw(ArgumentError(
        "J on $cone is an array of size $(size(cone)), got $(size(J))"))
    (; grid) = cone
    at(map, f) = new_J.(map.a, map.b, map.ω, only(interpolate(grid, map.n, 2, f)))
    scri = complex(J[:, :, end])
    best = SphereMap(grid, grid_directions(grid))
    flat = at(best, scri)
    for _ in 1:iterations
        maximum(abs, flat) < tol && break
        # `J` changes by `ðV` under the flow of `V`, but for a part of second order.
        Vlm = transform(grid, flat, 2)
        for l in 0:lmax(cone), m in (-l):l
            k = l^2 + l + m + 1
            Vlm[k] = l < 2 ? 0 : -Vlm[k] / sqrt((l - 1) * (l + 2))
        end
        V = evaluate(grid, Vlm, 1)
        n = [normalize(n + real.(v .* conj.(ðn)))
             for (n, v, ðn) in zip(best.n, V, best.ðn)]
        map = SphereMap(grid, n)
        new = at(map, scri)
        maximum(abs, new) < maximum(abs, flat) || break
        best, flat = map, new
    end
    return (; J=stack(k -> at(best, complex(J[:, :, k])), axes(J, 3)),
            directions=as_array(best.n), residual=maximum(abs, flat))
end
