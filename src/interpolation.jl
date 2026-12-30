# Spin-weighted fields at arbitrary points of the sphere, from their modes. `CODE.md`,
# "The interpolation on the sphere".

# What the harmonics of spin `s` to `lmax` need at any point: with `l₀ = max(|m|, |s|)`,
#
#     ₛY_{l₀m}(θ, 0) = start[m] cos(θ/2)^|m−s| sin(θ/2)^|m+s|
#     cosθ ₛY_lm = up[l+1, m] ₛY_{l+1,m} − s m/(l(l+1)) ₛY_lm + up[l, m] ₛY_{l−1,m}.
#
# `start` is taken from `sYlm`, so that the convention for the phase is that package's.
struct SpinHarmonics
    s::Int
    lmax::Int
    start::Vector{Float64}                  # by m + lmax + 1
    up::Matrix{Float64}                     # by l + 1 and m + lmax + 1
end

function SpinHarmonics(s::Integer, lmax::Integer)
    abs(s) ≤ lmax || throw(ArgumentError("there is no mode of spin $s up to lmax = $lmax"))
    start = map((-lmax):lmax) do m
        l = max(abs(m), abs(s))
        θ = π / 2
        real(sYlm(s, l, m, θ, 0.0)) / (cos(θ / 2)^abs(m - s) * sin(θ / 2)^abs(m + s))
    end
    up = [l > max(abs(m), abs(s)) ?
          sqrt((l^2 - m^2) * (l^2 - s^2) / (4l^2 - 1)) / l : 0.0
          for l in 0:(lmax + 1), m in (-lmax):lmax]
    return SpinHarmonics(s, lmax, start, up)
end

# The direction `n`, not necessarily a unit vector, as `cosθ`, `cos(θ/2)`, `sin(θ/2)`,
# `cosφ` and `sinφ`. At a pole `φ = 0`.
@inline function sphere_point(n::SVector{3,Float64})
    ρ = hypot(n[1], n[2])
    θ = atan(ρ, n[3])
    s, c = sincos(θ / 2)
    return iszero(ρ) ? (cos(θ), c, s, 1.0, 0.0) : (cos(θ), c, s, n[1] / ρ, n[2] / ρ)
end

"""
    interpolate_modes(Y::SpinHarmonics, modes::NTuple{N}, directions) -> NTuple{N,Matrix}

The values of `N` fields of spin `Y.s`, given by their modes, at the points of the sphere in
the `directions`, a matrix of `SVector{3}`. The values are in the dyad of `(θ, φ)` at each of
these points. It does not depend on the number of threads.
"""
function interpolate_modes(Y::SpinHarmonics, modes::NTuple{N,Vector{ComplexF64}},
                           directions::AbstractMatrix{SVector{3,Float64}}) where {N}
    n = (Y.lmax + 1)^2
    all(f -> length(f) == n, modes) || throw(ArgumentError(
        "modes to lmax = $(Y.lmax) are vectors of length $n, got $(length.(modes))"))
    f = [SVector{N,ComplexF64}(ntuple(k -> modes[k][i], Val(N))) for i in 1:n]
    values = Matrix{SVector{N,ComplexF64}}(undef, size(directions))
    Threads.@threads for ij in eachindex(directions, values)
        values[ij] = modes_at(Y, f, directions[ij])
    end
    return ntuple(k -> getindex.(values, k), Val(N))
end

function modes_at(Y::SpinHarmonics, f::Vector{T}, direction) where {T}
    (; s, lmax, start, up) = Y
    z, c, d, cosφ, sinφ = sphere_point(direction)
    eiφ = complex(cosφ, sinφ)
    total = zero(T)
    for m in (-lmax):lmax
        j = m + lmax + 1
        l0 = max(abs(m), abs(s))
        y0, y = 0.0, start[j] * c^abs(m - s) * d^abs(m + s)
        ring = zero(T)
        for l in l0:lmax
            ring += y * f[l^2 + l + m + 1]
            β = l == 0 ? 0.0 : -s * m / (l * (l + 1))
            l < lmax && ((y0, y) = (y, ((z - β) * y - up[l + 1, j] * y0) / up[l + 2, j]))
        end
        phase = m ≥ 0 ? eiφ^m : conj(eiφ)^(-m)
        total += phase * ring
    end
    return total
end
