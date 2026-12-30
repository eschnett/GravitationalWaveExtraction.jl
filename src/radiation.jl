# The energy and the momenta carried away by the waves, from the modes of `Ψ₄`.
# `CODE.md`, "The radiated energy and momenta"; Ruiz et al. (2008).

"""
    RadiatedIntegrals(first::Psi4Modes)
    RadiatedIntegrals(t, radius, lmax, psi4, I1, I2, energy, momentum, angular_momentum)

The running time integrals of the radiated energy, linear momentum and angular
momentum on one sphere. The first form starts them at zero at the time of the
first modes, and `push!(r, modes)` advances them to the time of the next ones, by
the trapezoidal rule. The angular momentum is about the sphere's centre.

It is plain data, and the second form builds it from its fields: the last time,
the sphere's radius, `lmax`, the last modes of `R Ψ₄`, their first and second time
integrals `I1` and `I2` (minus the news and minus the strain), and the three
results. A run restarted from them continues to the bit.

The waves have to be absent at the start: `I1` and `I2` begin at zero, and a
constant missed in `I1` makes `I2` drift.
"""
mutable struct RadiatedIntegrals
    t::Float64
    const radius::Float64
    const lmax::Int
    psi4::Vector{ComplexF64}
    I1::Vector{ComplexF64}
    I2::Vector{ComplexF64}
    energy::Float64
    momentum::SVector{3,Float64}
    angular_momentum::SVector{3,Float64}
end

RadiatedIntegrals(first::Psi4Modes) =
    RadiatedIntegrals(first.t, first.radius, first.lmax, copy(first.modes),
                      zero(first.modes), zero(first.modes), 0.0,
                      zero(SVector{3,Float64}), zero(SVector{3,Float64}))

function Base.push!(r::RadiatedIntegrals, next::Psi4Modes)
    (next.radius, next.lmax) == (r.radius, r.lmax) || throw(ArgumentError(
        "the integrals are of the sphere of radius $(r.radius) up to lmax = " *
        "$(r.lmax), and these modes are of radius $(next.radius) up to $(next.lmax)"))
    next.t > r.t || throw(ArgumentError(
        "the integrals are at t = $(r.t) and advance only forwards; these modes are " *
        "at t = $(next.t)"))
    half = (next.t - r.t) / 2
    I1 = r.I1 + half * (r.psi4 + next.modes)
    I2 = r.I2 + half * (r.I1 + I1)
    a, b = radiated_flux(r.lmax, r.I1, r.I2), radiated_flux(r.lmax, I1, I2)
    r.energy += half * (a.energy + b.energy)
    r.momentum += half * (a.momentum + b.momentum)
    r.angular_momentum += half * (a.angular_momentum + b.angular_momentum)
    r.t, r.psi4, r.I1, r.I2 = next.t, copy(next.modes), I1, I2
    return r
end

"""
    radiated_flux(lmax, I1, I2) -> (; energy, momentum, angular_momentum)

The rates `dE/dt`, `dP_i/dt` and `dJ_i/dt` at which the waves carry energy and
momenta away, from the first and second time integrals of the modes of `R Ψ₄`:
Ruiz et al. (2008), Eqs. (3.8), (3.14)–(3.19) and (3.22)–(3.25). `I1` and `I2` may
both have the opposite sign, and so be the news and the strain.
"""
function radiated_flux(lmax::Integer, I1::AbstractVector, I2::AbstractVector)
    at(f, l, m) = l < 2 || l > lmax || abs(m) > l ? zero(ComplexF64) : f[l^2 + l + m + 1]
    a(l, m) = sqrt((l - m) * (l + m + 1)) / (l * (l + 1))
    b(l, m) = sqrt((l - 2) * (l + 2) * (l + m) * (l + m - 1) / ((2l - 1) * (2l + 1))) / 2l
    c(l, m) = 2m / (l * (l + 1))
    d(l, m) = sqrt((l - 2) * (l + 2) * (l - m) * (l + m) / ((2l - 1) * (2l + 1))) / l
    f(l, m) = sqrt((l - m) * (l + m + 1))
    E = Pz = Jx = Jy = Jz = 0.0
    Pp = zero(ComplexF64)
    for l in 2:lmax, m in (-l):l
        A, H = at(I1, l, m), at(I2, l, m)
        E += abs2(A)
        Pp += A * conj(a(l, m) * at(I1, l, m + 1) + b(l, -m) * at(I1, l - 1, m + 1) -
                       b(l + 1, m + 1) * at(I1, l + 1, m + 1))
        Pz += real(A * conj(c(l, m) * A + d(l, m) * at(I1, l - 1, m) +
                            d(l + 1, m) * at(I1, l + 1, m)))
        up, down = f(l, m) * at(I1, l, m + 1), f(l, -m) * at(I1, l, m - 1)
        Jx += imag(H * conj(up + down))
        Jy -= real(H * conj(up - down))
        Jz += m * imag(H * conj(A))
    end
    return (; energy=E / 16π, momentum=SVector(real(Pp) / 8π, imag(Pp) / 8π, Pz / 16π),
            angular_momentum=SVector(Jx / 32π, Jy / 32π, Jz / 16π))
end
