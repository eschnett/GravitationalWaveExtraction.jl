# The grid on an outgoing null cone and its linear algebra: the radial points and
# operators, the angular derivatives of a stack of spheres, the filter. `CODE.md`, "The
# null cone's grid" and "The radial solvers".

# The Legendre polynomials `P_0 … P_n` at `y`.
function legendre_values(n::Integer, y::Float64)
    P = ones(n + 1)
    n ≥ 1 && (P[2] = y)
    for k in 1:(n - 1)
        P[k + 2] = ((2k + 1) * y * P[k + 1] - k * P[k]) / (k + 1)
    end
    return P
end

"""
    RadialGrid(n)

`n` Legendre–Gauss–Lobatto points `y`, from `−1`, the worldtube, to `1`, scri⁺, and the
matrices that act on the values at them:

- `D`, the derivative of the interpolating polynomial;
- `integral`, `f ↦ ∫ f dy` from `−1`;
- `pole1` and `pole2`, the solution of `(1 − y) f′ + p f = S`, `p = 1, 2`, from `S`
  with the boundary value `f(−1)` in the place of `S(−1)`;
- `modal` and `nodal`, from the values to the Legendre coefficients and back.
"""
struct RadialGrid
    y::Vector{Float64}
    D::Matrix{Float64}
    integral::Matrix{Float64}
    pole1::Matrix{Float64}
    pole2::Matrix{Float64}
    modal::Matrix{Float64}
    nodal::Matrix{Float64}
end

function RadialGrid(n::Integer)
    n ≥ 4 || throw(ArgumentError(
        "$n radial points cannot hold J = A (1 − y) + B (1 − y)³, the data on the " *
        "first cone; it takes at least 4"))
    # The inner points are the zeros of P′_{n−1}, a multiple of the Jacobi polynomial
    # P^{(1,1)}_{n−2}, and so the eigenvalues of its recurrence's matrix.
    inner = eigvals(SymTridiagonal(zeros(n - 2),
                                   [sqrt(k * (k + 2) / ((2k + 1) * (2k + 3)))
                                    for k in 1:(n - 3)]))
    y = [-1.0; (inner - reverse(inner)) / 2; 1.0]
    nodal = stack(yi -> legendre_values(n - 1, yi), y; dims=1)
    modal = inv(nodal)
    # The barycentric weights are 1/P_{n−1}(y_i) up to a factor.
    w = 1 ./ nodal[:, n]
    D = [i == j ? 0.0 : w[j] / (w[i] * (y[i] - y[j])) for i in 1:n, j in 1:n]
    for i in 1:n
        D[i, i] = -sum(D[i, :])
    end
    # ∫ P_k = (P_{k+1} − P_{k−1})/(2k + 1), which vanishes at y = −1 for k ≥ 1.
    antiderivative = stack(y; dims=1) do yi
        P = legendre_values(n, yi)
        [k == 0 ? yi + 1 : (P[k + 2] - P[k]) / (2k + 1) for k in 0:(n - 1)]
    end
    function pole(p)
        A = Diagonal(1 .- y) * D + p * I
        A[1, :] .= (1:n) .== 1
        return inv(A)
    end
    return RadialGrid(y, D, antiderivative * modal, pole(1), pole(2), modal, nodal)
end

Base.length(g::RadialGrid) = length(g.y)

"""
    ConeFilter(lmax; α = 35, halfpower = 64)

What [`solve_cone`](@ref) filters `H` with, and [`filter_cone`](@ref) any field: the
modes above `lmax` are dropped, and the `k`-th of the `n` Legendre coefficients along
each ray, `k = 0 … n − 1`, is multiplied by `exp(−α (k/(n − 1))^(2 halfpower))`. The
defaults are those of SpECTRE's example input, which remove the last coefficient alone;
`halfpower = 8, α = 108` is the stronger filter of Barkett et al. (2020).
"""
struct ConeFilter
    lmax::Int
    α::Float64
    halfpower::Int
    function ConeFilter(lmax::Integer; α::Real=35, halfpower::Integer=64)
        lmax ≥ 2 || throw(ArgumentError(
            "a filter that keeps the modes to lmax = $lmax removes all of J, of spin 2"))
        α ≥ 0 && halfpower ≥ 1 || throw(ArgumentError(
            "the radial filter exp(−α (k/(n−1))^2p) needs α ≥ 0 and p ≥ 1, got " *
            "α = $α and p = $halfpower"))
        return new(lmax, α, halfpower)
    end
end

"""
    NullCone(lmax, nradial; filter = ConeFilter(lmax - 2))

The grid on an outgoing null cone: an `EquiangularGrid(lmax)` at each of `nradial`
Legendre–Gauss–Lobatto points in `y = 1 − 2R/r`, from the worldtube, `y = −1`, to scri⁺,
`y = 1`. A field on it is an array of size `size(cone)`: `θ`, `φ`, then `y`. `filter`
is what `H` is filtered with; `nothing` turns that off.
"""
struct NullCone
    grid::EquiangularGrid
    radial::RadialGrid
    filter::Union{Nothing,ConeFilter}
    function NullCone(lmax::Integer, nradial::Integer;
                      filter::Union{Nothing,ConeFilter}=ConeFilter(lmax - 2))
        lmax ≥ 2 || throw(ArgumentError(
            "lmax = $lmax cannot hold J, a field of spin 2; it has to be at least 2"))
        return new(EquiangularGrid(Int(lmax)), RadialGrid(nradial), filter)
    end
end

lmax(cone::NullCone) = cone.grid.lmax
Base.size(cone::NullCone) = (Tuple(ash_grid_size(cone.grid))..., length(cone.radial))

Base.show(io::IO, c::NullCone) =
    print(io, "NullCone(", lmax(c), ", ", length(c.radial), "; filter = ", c.filter, ")")

# `1 − y` as an array that broadcasts along the rays.
one_minus_y(cone::NullCone) = reshape(1 .- cone.radial.y, 1, 1, :)

# A radial matrix applied along every ray.
function along_rays(A::Matrix{Float64}, f::Array{T,3}) where {T<:Union{Float64,ComplexF64}}
    out = similar(f)
    n = size(f, 3)
    # As real matrices, which BLAS multiplies.
    mul!(reshape(reinterpret(Float64, vec(out)), :, n),
         reshape(reinterpret(Float64, vec(f)), :, n), transpose(A))
    return out
end

∂y(cone::NullCone, f::Array{<:Number,3}) = along_rays(cone.radial.D, f)

# `f′ = S` and `(1 − y) f′ + 2f = S`, with `f = boundary` at `y = −1`.
integrate_ray(cone::NullCone, S, boundary) =
    along_rays(cone.radial.integral, S) .+ boundary
function integrate_pole(cone::NullCone, S, boundary)
    b = copy(S)
    b[:, :, 1] .= boundary
    return along_rays(cone.radial.pole2, b)
end

# `(1 − y) f′ + f + (1 − y) J (ℒ f + ℒ̄ f̄) = S` with `f = boundary` at `y = −1`.
#
# The term with `ℒ` is `(1 − y) J g`, `g = 2 Re(ℒ f)` a real number at each point, so
# that `f = P (S − (1 − y) J g)` with `P` the solution operator without it, and
#
#     g + 2 Re(ℒ P (1 − y) J g) = 2 Re(ℒ P S)
#
# is a real system of the size of the radial grid.
function integrate_conjugate(cone::NullCone, S, J, ℒ, boundary)
    (; pole1, y) = cone.radial
    n = length(y)
    b = copy(S)
    b[:, :, 1] .= boundary
    PS = along_rays(pole1, b)
    x = 1 .- y
    x[1] = 0                                # the first equation is the boundary value
    c = Array{ComplexF64}(undef, size(S))
    M = Matrix{Float64}(undef, n, n)
    g = Vector{Float64}(undef, n)
    for ij in CartesianIndices(axes(S)[1:2])
        for j in 1:n
            v = 2x[j] * J[ij, j]
            for i in 1:n
                M[i, j] = pole1[i, j] * real(ℒ[ij, i] * v) + (i == j)
            end
        end
        for i in 1:n
            g[i] = 2 * real(ℒ[ij, i] * PS[ij, i])
        end
        LAPACK.gesv!(M, g)
        for i in 1:n
            c[ij, i] = x[i] * J[ij, i] * g[i]
        end
    end
    return PS - along_rays(pole1, c)
end

# `ð` (`:ð`) or `ð̄` (`:ð̄`) at fixed `y` of a field of spin `s`, sphere by sphere: one
# transform a sphere for all the derivatives asked for.
function angular_derivatives(cone::NullCone, f::Array{<:Number,3}, s::Integer,
                             which::Symbol...)
    outs = map(_ -> Array{ComplexF64}(undef, size(f)), which)
    for k in axes(f, 3)
        flm = transform(cone.grid, complex(f[:, :, k]), s)
        for (out, w) in zip(outs, which)
            out[:, :, k] = w === :ð ? evaluate(cone.grid, ash_eth(cone.grid, flm, s), s + 1) :
                           evaluate(cone.grid, ash_ethbar(cone.grid, flm, s), s - 1)
        end
    end
    return outs
end

# `ð` or `ð̄` at fixed `r` from that at fixed `y`, Moxon et al. (2020), Eq. (46c).
at_fixed_r(cone, ð::Array, ∂f, ϵ) = @. ð - $(one_minus_y(cone)) * ϵ * ∂f

# The derivatives `which` at fixed `r` of a field of spin `s`, given its `∂_y` too.
function angular_at_r(cone, ϵ, f, ∂f::AbstractArray, s::Integer, which::Symbol...)
    return map(angular_derivatives(cone, f, s, which...), which) do d, w
        at_fixed_r(cone, d, ∂f, w === :ð ? ϵ : conj(ϵ))
    end
end
angular_at_r(cone, ϵ, f, s::Integer, which::Symbol...) =
    angular_at_r(cone, ϵ, f, ∂y(cone, f), s, which...)

"""
    filter_cone(cone, f, s; keep_ends = false)

The field `f` of spin `s` on the cone, filtered by the cone's [`ConeFilter`](@ref) in
the angles and along the rays; `f` itself if the cone has none. With `keep_ends` the radial
part leaves the values at the worldtube and at scri⁺ as they are: what it would change them by
is given back with a function linear in `y`.
"""
function filter_cone(cone::NullCone, f::Array{<:Number,3}, s::Integer; keep_ends::Bool=false)
    φ = cone.filter
    φ === nothing && return f
    (; modal, nodal, y) = cone.radial
    n = length(cone.radial)
    damping = [exp(-φ.α * (k / (n - 1))^(2φ.halfpower)) for k in 0:(n - 1)]
    A = nodal * Diagonal(damping) * modal
    if keep_ends
        lost = I - A
        A += (1 .- y) / 2 * lost[1:1, :] + (1 .+ y) / 2 * lost[n:n, :]
    end
    return filter_angles(cone, complex(along_rays(A, f)), s)
end

# The filter's part in the angles, on a sphere or a stack of them.
function filter_angles(cone::NullCone, f::Array{ComplexF64}, s::Integer)
    φ = cone.filter
    (φ === nothing || φ.lmax ≥ lmax(cone)) && return f
    out = similar(f)
    for k in axes(f, 3)
        flm = transform(cone.grid, f[:, :, k], s)
        flm[((φ.lmax + 1)^2 + 1):end] .= 0
        out[:, :, k] = evaluate(cone.grid, flm, s)
    end
    return out
end
