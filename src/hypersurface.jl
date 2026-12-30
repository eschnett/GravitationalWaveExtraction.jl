# The hypersurface equations on an outgoing null cone. `CODE.md`, "The hierarchy", has
# them with their sources, and where the papers misprint them.

"""
    ConeFields

The Bondi–Sachs variables on a [`NullCone`](@ref), from [`solve_cone`](@ref): arrays
over `θ`, `φ` and `y`, whose last sphere, `y = 1`, is scri⁺. `β` and `W` are real. `H` is
`∂_u J` at fixed `y`. All are finite at scri⁺.
"""
struct ConeFields
    β::Array{Float64,3}
    Q::Array{ComplexF64,3}
    U::Array{ComplexF64,3}
    W::Array{Float64,3}
    J::Array{ComplexF64,3}
    H::Array{ComplexF64,3}
end

# What the equations for `W` and `H` take over from those for `β`, `Q` and `U`. The
# angular derivatives are those at fixed Bondi radius `r`; `ϵ = ðR/R`.
struct ConeStage
    R::Matrix{Float64}
    ϵ::Matrix{ComplexF64}
    J::Array{ComplexF64,3}
    K::Array{Float64,3}
    ∂J::Array{ComplexF64,3}                 # ∂_y J
    JJ̄::Array{Float64,3}
    ∂JJ̄::Array{Float64,3}                   # ∂_y (J J̄)
    ð̄J::Array{ComplexF64,3}
    ð̄∂J::Array{ComplexF64,3}
    ðJJ̄::Array{ComplexF64,3}
    ð̄J̄∂J::Array{ComplexF64,3}               # ð̄(J̄ ∂_y J)
    β::Array{Float64,3}
    ∂β::Array{Float64,3}
    ðβ::Array{ComplexF64,3}
    Q::Array{ComplexF64,3}
    U::Array{ComplexF64,3}
end

# `β`, `Q` and `U`, from `J` and what the worldtube has of them and of `R`.
function solve_βQU(cone::NullCone, J::Array{ComplexF64,3}; R, β, Q, U)
    z = one_minus_y(cone)
    ϵ = eth(cone.grid, R, 0) ./ R

    ∂J = ∂y(cone, J)
    JJ̄ = abs2.(J)
    K = @. sqrt(1 + JJ̄)
    ∂JJ̄ = @. 2 * real(conj(J) * ∂J)

    ∂β = @. z / 8 * (abs2(∂J) - ∂JJ̄^2 / (4K^2))
    βc = integrate_ray(cone, ∂β, β)

    # `ð` at fixed `y` commutes with `∂_y`, which saves the transform of `∂_y J`.
    ð̄Jy, = angular_derivatives(cone, J, 2, :ð̄)
    ð̄J = at_fixed_r(cone, ð̄Jy, ∂J, conj(ϵ))
    ð̄∂J = at_fixed_r(cone, ∂y(cone, ð̄Jy), ∂y(cone, ∂J), conj(ϵ))
    ðβy, = angular_derivatives(cone, βc, 0, :ð)
    ðβ = at_fixed_r(cone, ðβy, ∂β, ϵ)
    ð∂β = at_fixed_r(cone, ∂y(cone, ðβy), ∂y(cone, ∂β), ϵ)
    ðJJ̄, = angular_at_r(cone, ϵ, JJ̄, ∂JJ̄, 0, :ð)
    J̄∂J = @. conj(J) * ∂J
    ðJ̄∂J, ð̄J̄∂J = angular_at_r(cone, ϵ, J̄∂J, 0, :ð, :ð̄)

    Λ = @. (-ðJ̄∂J + J * conj(ð̄∂J) - conj(ð̄J) * ∂J + ðJJ̄ * ∂JJ̄ / (2K^2) +
            ϵ * (conj(J̄∂J) - J̄∂J)) / 4
    S = @. -4ðβ - z * (2Λ + 2 * conj(Λ) * J / K - 2ð∂β - 2ϵ * ∂β +
                       (ð̄∂J + conj(ϵ) * ∂J) / K)
    Qc = integrate_pole(cone, S, Q)

    Uc = integrate_ray(cone, ∂yU(R, βc, K, J, Qc), U)
    return ConeStage(R, ϵ, J, K, ∂J, JJ̄, ∂JJ̄, ð̄J, ð̄∂J, ðJJ̄, ð̄J̄∂J, βc, ∂β, ðβ, Qc, Uc)
end

∂yU(R, β, K, J, Q) = @. exp(2β) / 2R * (K * Q - J * conj(Q))

# `W` and `H`, from the rest and what the worldtube has of them and of `∂_u R`. `U` may
# have been changed by a function of the angles since `solve_βQU`. `keep_ends` is that of
# `filter_cone`, for `H`.
function solve_WH(cone::NullCone, s::ConeStage; ∂uR, W, H, keep_ends::Bool=false)
    (; R, ϵ, J, K, ∂J, JJ̄, ∂JJ̄, ð̄J, ð̄∂J, ðJJ̄, ð̄J̄∂J, β, ∂β, ðβ, Q, U) = s
    z = one_minus_y(cone)
    ∂U = ∂yU(R, β, K, J, Q)

    ðUy, ð̄Uy = angular_derivatives(cone, U, 1, :ð, :ð̄)
    ðU = at_fixed_r(cone, ðUy, ∂U, ϵ)
    ð̄U = at_fixed_r(cone, ð̄Uy, ∂U, conj(ϵ))
    ð̄∂U = at_fixed_r(cone, ∂y(cone, ð̄Uy), ∂y(cone, ∂U), conj(ϵ))
    ððβ, ðð̄β = angular_at_r(cone, ϵ, ðβ, 1, :ð, :ð̄)
    ðð̄J, ð̄ð̄J = angular_at_r(cone, ϵ, ð̄J, 1, :ð, :ð̄)
    ðð̄JJ̄, = angular_at_r(cone, ϵ, ðJJ̄, 1, :ð̄)

    ΛW = @. real(ðβ * conj(ð̄J) + ð̄ð̄J / 2 + J * (conj(ðβ)^2 + conj(ððβ)) +
                 abs2(ðJJ̄) / (8K^3) + (1 + K^2) / (2K) - ðð̄JJ̄ / (8K) -
                 ðJJ̄ * conj(ðβ) / (2K) - abs2(ð̄J) / (4K) - conj(J) * ðð̄J / (4K) -
                 K * (ðð̄β + abs2(ðβ)) + (J * conj(Q)^2 - K * abs2(Q)) / 4)
    S = @. 2 * real(ð̄U) + z * (real(ð̄∂U + ∂U * conj(ϵ)) / 2 + (exp(2β) * ΛW - 1) / 2R)
    Wc = integrate_pole(cone, S, W)

    ∂W = ∂y(cone, Wc)
    ∂∂J = ∂y(cone, ∂J)
    C = @. ðβ - Q / 2
    ðQ, ð̄Q = angular_at_r(cone, ϵ, Q, 1, :ð, :ð̄)
    ðJŪ, = angular_at_r(cone, ϵ, (@. J * conj(U)), 1, :ð)
    ðŪ∂J, = angular_at_r(cone, ϵ, (@. conj(U) * ∂J), 1, :ð)
    ðJC̄, = angular_at_r(cone, ϵ, (@. J * conj(C)), 1, :ð)
    # `C̄ ðJ` and `Ū ð∂_yJ`, whose `ðJ` would have spin 3.
    C̄ðJ = @. ðJC̄ - J * conj(ðð̄β - ð̄Q / 2)
    Ūð∂J = @. ðŪ∂J - ∂J * conj(ð̄U)

    SP = @. -(ðJŪ + U * ð̄J + J * ð̄U + 2J * conj(ð̄U)) / 2 + 2Wc * J - K * ðU
    A = @. conj(ð̄ð̄J) / 4 - (ðð̄JJ̄ - 2 * conj(J) * ðð̄J) / (16K^3) -
           (conj(J) * ðð̄J - 3) / (4K) +
           conj(ð̄J) / 2 * (C + conj(ðJJ̄) * J / (4K^3) - ð̄J * (2JJ̄ + 1) / (4K^3))
    V = @. Wc + z / 2R + 2 * ∂uR / R
    B = @. (1 / 2R + ∂W - 4V * ∂β - ðU * conj(J) * ∂JJ̄ / (2K) +
            U / 2 * (ð̄J * conj(∂J) + ð̄J̄∂J - conj(J) * ð̄∂J -
                     conj(ðJJ̄) * ∂JJ̄ / (2K^2))) / 2
    𝒟 = @. conj(ð̄U) - ð̄U
    SR = @. 2J * real(B) + z / 2 * V * ∂∂J - (U * ð̄∂J + Ūð∂J) / 2 +
            J^2 * conj(∂J) * (𝒟 / 4 + ðU * conj(J) / (2K)) +
            ∂J / 2 * (-real(ð̄U) - 2 * real(U * conj(ϵ)) + Wc + z * ∂W -
                      ðU * conj(J) / K + K * J * conj(ðU) - (K^2 + 1) / 2 * 𝒟) +
            exp(2β) / 2R * (J / (2K^3) + K * ð̄J * C / 2 +
                            conj(C) * J^2 * conj(ð̄J) / (2K) - 2J * real(A) + ððβ -
                            ðQ / 2 - C̄ðJ / (2K) + C^2)
    ℒ = @. (conj(J) * ∂JJ̄ / (2K^2) - conj(∂J)) / 2
    Hc = integrate_conjugate(cone, (@. SP + z * SR), J, ℒ, H)
    return ConeFields(β, Q, U, Wc, J, filter_cone(cone, Hc, 2; keep_ends))
end

"""
    solve_cone(cone::NullCone, J; R, ∂uR, β, Q, U, W, H) -> ConeFields
    solve_cone(cone::NullCone, J, b::BondiWorldtube) -> ConeFields

The Bondi–Sachs variables on an outgoing null cone, given `J` on it: the vacuum
hypersurface equations solved outwards from the worldtube, in the order `β, Q, U, W, H`.

The keywords are matrices over the worldtube's points: its Bondi radius `R`, `∂uR` along
the worldtube, and the variables' values there, `H` being `∂_u J` at fixed `y`. They may
be in any Bondi-like coordinates, as long as `J` is in the same. The second form takes them
from `b`, whose sphere has to have the cone's `lmax`. `b.J` is not used: `J` at `y = −1` is
the caller's.
"""
function solve_cone(cone::NullCone, J::Array{<:Number,3};
                    R, ∂uR, β, Q, U, W, H)
    size(J) == size(cone) || throw(ArgumentError(
        "J on $cone is an array of size $(size(cone)), got $(size(J))"))
    for (name, f) in pairs((; R, ∂uR, β, Q, U, W, H))
        size(f) == size(cone)[1:2] || throw(ArgumentError(
            "`$name` on the worldtube of $cone is a matrix of size " *
            "$(size(cone)[1:2]), got $(size(f))"))
    end
    all(>(0), R) || throw(ArgumentError(
        "the worldtube's Bondi radius has to be positive, and is down to $(minimum(R))"))
    s = solve_βQU(cone, convert(Array{ComplexF64,3}, J); R, β, Q, U)
    return solve_WH(cone, s; ∂uR, W, H)
end

function solve_cone(cone::NullCone, J::Array{<:Number,3}, b::BondiWorldtube)
    lmax(b.sphere) == lmax(cone) || throw(ArgumentError(
        "the worldtube data are at lmax = $(lmax(b.sphere)) and the cone at " *
        "$(lmax(cone)); `bondi_worldtube(modes; lmax)` puts them on a finer grid"))
    (; R, ∂uR, β, Q, U, W, H) = b
    return solve_cone(cone, J; R, ∂uR, β, Q, U, W, H)
end
