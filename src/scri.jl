# The waveform at scri⁺: the strain, the news and the Weyl scalars on a cone of the partially
# flat gauge, and their interpolation to uniform inertial time. `CODE.md`, "The waveform at
# scri⁺".

"""
    SCRI_QUANTITIES

The names and the spin weights of what is extracted at scri⁺, each without its leading power
of `r`: the strain `h = r (h₊ − i h×)`, the news `N = ∂_u h`, `r Ψ₄`, `r² Ψ₃`, `r³ Ψ₂`,
`r⁴ Ψ₁` and `r⁵ Ψ₀`.
"""
const SCRI_QUANTITIES = (strain=-2, news=-2, psi4=-2, psi3=-1, psi2=0, psi1=1, psi0=2)

# What is known at scri⁺ on one cone, at the points of the grid: the inertial time, `ðů` at
# fixed `u`, the strain and the news of the inertial frame, and the Weyl scalars in the
# tetrad of the partially flat gauge, but for `Ψ₄ = −∂N/∂ů`.
struct ScriCut
    time::Matrix{Float64}
    ðtime::Matrix{ComplexF64}
    strain::Matrix{ComplexF64}
    news::Matrix{ComplexF64}
    psi3::Matrix{ComplexF64}
    psi2::Matrix{ComplexF64}
    psi1::Matrix{ComplexF64}
    psi0::Matrix{ComplexF64}
end

function ScriCut(cone::NullCone, c::SolvedCone)
    haskey(c.extra, :time) && haskey(c.extra, :directions) || throw(ArgumentError(
        "a waveform is read off a cone in the partially flat gauge, and this one has no " *
        "inertial time; evolve with `gauge = PartiallyFlatGauge()`"))
    (; grid) = cone
    (; β, Q, W, J, H) = c.fields
    (; R, ∂uR) = c
    n = length(cone.radial)
    D = cone.radial.D
    D2 = D * D
    row1, row2, row3 = D[n, :], D2[n, :], (D2 * D)[n, :]
    at_scri(row, f) = reshape(reshape(f, :, n) * row, size(R))
    ðbar(f, s) = evaluate(grid, ash_ethbar(grid, transform(grid, complex(f), s), s), s - 1)

    # The coefficients of `1/r`, `1/r²` and `1/r³`, `r = 2R/(1 − y)`.
    J1 = @. -2R * $(at_scri(row1, J))
    J3 = @. -4 / 3 * R^3 * $(at_scri(row3, J))
    ∂uJ1 = @. -2 * (∂uR * $(at_scri(row1, J)) + R * $(at_scri(row1, H)))
    Q2 = @. 2R^2 * $(at_scri(row2, Q))
    W2 = @. 2R^2 * $(at_scri(row2, W))

    β0 = β[:, :, n]
    e2β = @. exp(2β0)
    ðβ = eth(grid, β0, 0)
    ð̄J1 = ðbar(J1, 2)
    N = @. exp(-2β0) * $(conj(∂uJ1) + ðbar(ðbar(e2β, 0), -1))
    U2 = @. -e2β / 2 * (ð̄J1 + 2 * conj(ðβ) * J1)
    β2 = @. -abs2(J1) / 16

    time = c.extra.time
    h = conj(J1) + ðbar(ðbar(time, 0), -1)
    ψ3 = eth(grid, N, -2) / 2
    ψ2 = @. (W2 - real($(ðbar(U2, 1)))) * exp(-2β0) / 2 -
            ($(eth(grid, conj(ð̄J1), -1)) + J1 * N) / 4
    ψ1 = @. (-12 * $(eth(grid, β2, 0)) + J1 * conj(ð̄J1) + 2Q2) / 8
    ψ0 = @. 3 / 2 * (conj(J1) * J1^2 / 8 - J3)
    return ScriCut(copy(time), eth(grid, time, 0), h, N, ψ3, ψ2, ψ1, ψ0)
end

################################################################################
# Uniform inertial time

# The number of cones a value is interpolated from, by a polynomial in the inertial time at
# each angle.
const SCRI_WINDOW = 6

# The cuts from which rows at `t0 + k step`, `k = 0, 1, …`, are interpolated: `cuts` are those
# of the cones `first, first + 1, …` of the evolution, and `next` is the `k` of the next row.
mutable struct ScriSeries
    const t0::Float64
    const step::Float64
    next::Int
    first::Int
    cuts::Vector{ScriCut}
end
ScriSeries(t0, step) = ScriSeries(t0, step, 0, 1, ScriCut[])

row_time(s::ScriSeries, k=s.next) = s.t0 + k * s.step

function Base.push!(s::ScriSeries, cut::ScriCut)
    isempty(s.cuts) || all(cut.time .> last(s.cuts).time) || error(
        "the inertial time does not increase along scri⁺ everywhere")
    push!(s.cuts, cut)
    return s
end

# The first of the `SCRI_WINDOW` cuts around the time `t` at the point `ij`, as many before
# it as after, but for the first times of the evolution; `nothing` if not all are there yet.
function window(s::ScriSeries, ij, t)
    n = length(s.cuts)
    k = searchsortedlast(1:n, t; lt=(t, k) -> t < s.cuts[k].time[ij])
    from = k - SCRI_WINDOW ÷ 2 + 1
    s.first == 1 && (from = max(from, 1))
    from ≥ 1 || error("internal error: a cut at scri⁺ was dropped too early")
    return from + SCRI_WINDOW - 1 ≤ n ? from : nothing
end

# The weights of the values at the times `ts` in the interpolating polynomial at `t`, and in
# its derivative there.
function lagrange(ts::NTuple{P,Float64}, t) where {P}
    value = ntuple(i -> prod(j == i ? 1.0 : (t - ts[j]) / (ts[i] - ts[j])
                             for j in 1:P), Val(P))
    slope = ntuple(Val(P)) do i
        sum(k == i ? 0.0 :
            prod(j == i || j == k ? 1.0 : (t - ts[j]) / (ts[i] - ts[j])
                 for j in 1:P) / (ts[i] - ts[k]) for k in 1:P)
    end
    return value, slope
end

# The next row, if the cuts reach far enough: its time and the values of `SCRI_QUANTITIES`
# on the grid at that inertial time. Cuts that no later row needs are dropped.
function next_row!(s::ScriSeries)
    isempty(s.cuts) && return nothing
    t = row_time(s)
    points = CartesianIndices(s.cuts[1].time)
    from = Matrix{Int}(undef, size(points))
    for ij in points
        k = window(s, ij, t)
        k === nothing && return nothing
        from[ij] = k
    end
    rows = map(_ -> Matrix{ComplexF64}(undef, size(points)), SCRI_QUANTITIES)
    for ij in points
        cuts = ntuple(i -> s.cuts[from[ij] + i - 1], Val(SCRI_WINDOW))
        value, slope = lagrange(map(c -> c.time[ij], cuts), t)
        at(name, w=value) = sum(w .* map(c -> getfield(c, name)[ij], cuts))
        # The tetrad of the cut `ů = const` is that of the cut `u = const` turned about its
        # `n`, by `X/2` (`CODE.md`, "The Weyl scalars").
        X = at(:ðtime)
        ψ4 = -at(:news, slope)
        ψ3, ψ2, ψ1, ψ0 = at(:psi3), at(:psi2), at(:psi1), at(:psi0)
        rows.strain[ij] = at(:strain)
        rows.news[ij] = at(:news)
        rows.psi4[ij] = ψ4
        rows.psi3[ij] = ψ3 + X / 2 * ψ4
        rows.psi2[ij] = ψ2 + X * ψ3 + X^2 / 4 * ψ4
        rows.psi1[ij] = ψ1 + 3X / 2 * ψ2 + 3X^2 / 4 * ψ3 + X^3 / 8 * ψ4
        rows.psi0[ij] = ψ0 + 2X * ψ1 + 3X^2 / 2 * ψ2 + X^3 / 2 * ψ3 + X^4 / 16 * ψ4
    end
    s.next += 1
    # A later time has a later window.
    drop = minimum(from) - 1
    deleteat!(s.cuts, 1:drop)
    s.first += drop
    return t, rows
end

"""
    ScriWaveform

The modes of the waveform at scri⁺ at the inertial times `t`: `w[:strain]` and the other names
of [`SCRI_QUANTITIES`](@ref) are matrices of modes, `(l, m)` at `l² + l + m + 1` up to
`lmax`, by times, and `w[:strain, l, m]` is one mode's series.
"""
struct ScriWaveform
    t::Vector{Float64}
    lmax::Int
    modes::NamedTuple{keys(SCRI_QUANTITIES),NTuple{7,Matrix{ComplexF64}}}
end
Base.getindex(w::ScriWaveform, name::Symbol) = w.modes[name]
Base.getindex(w::ScriWaveform, name::Symbol, l::Integer, m::Integer) =
    w.modes[name][l^2 + l + m + 1, :]
Base.length(w::ScriWaveform) = length(w.t)

"""
    ScriObserver(ev::CharacteristicEvolution; lmax = 8, step, sink = nothing)

An observer of [`evolve!`](@ref) that makes the waveform of an evolution in the
[`PartiallyFlatGauge`](@ref): it takes the values at scri⁺ of every cone and interpolates them
to the inertial times `u₀ + k step`, `k = 0, 1, …`, `u₀` the time of the first cone. Each row
goes to `sink(t, modes)`, with `modes` a `NamedTuple` by the names of
[`SCRI_QUANTITIES`](@ref), or without a `sink` is kept, and [`waveform`](@ref) returns them.

A row is made once there are three cones after its time at every angle, so that the rows end
some steps before the cones do.
"""
struct ScriObserver{F}
    cone::NullCone
    lmax::Int
    series::ScriSeries
    sink::F
    rows::Vector{Tuple{Float64,NamedTuple}}
end

function ScriObserver(ev::CharacteristicEvolution; lmax::Integer=8, step::Real,
                      sink=nothing, series::ScriSeries=ScriSeries(ev.u, step))
    0 < step < Inf || throw(ArgumentError(
        "the rows of a waveform are a positive time apart, got $step"))
    2 ≤ lmax ≤ GravitationalWaveExtraction.lmax(ev.cone) || throw(ArgumentError(
        "the waveform's modes go up to an lmax from 2 to the cone's, " *
        "$(GravitationalWaveExtraction.lmax(ev.cone)); got $lmax"))
    return ScriObserver(ev.cone, Int(lmax), series, sink, Tuple{Float64,NamedTuple}[])
end

function (o::ScriObserver)(c::SolvedCone)
    push!(o.series, ScriCut(o.cone, c))
    while (row = next_row!(o.series)) !== nothing
        t, values = row
        modes = map(values, SCRI_QUANTITIES) do f, s
            transform(o.cone.grid, f, s)[1:((o.lmax + 1)^2)]
        end
        o.sink === nothing ? push!(o.rows, (t, modes)) : o.sink(t, modes)
    end
    return nothing
end

"""
    waveform(o::ScriObserver) -> ScriWaveform

The rows that a [`ScriObserver`](@ref) without a `sink` has made so far.
"""
function waveform(o::ScriObserver)
    modes = map(NamedTuple{keys(SCRI_QUANTITIES)}(keys(SCRI_QUANTITIES))) do name
        out = Matrix{ComplexF64}(undef, (o.lmax + 1)^2, length(o.rows))
        for (n, (_, row)) in enumerate(o.rows)
            out[:, n] = row[name]
        end
        out
    end
    return ScriWaveform(first.(o.rows), o.lmax, modes)
end

################################################################################
# The identities among the outputs

const SLOPE = (3 / 4, -3 / 20, 1 / 60)      # of sixth order

"""
    bianchi_residuals(w::ScriWaveform; lmax = w.lmax) -> NamedTuple

How far the outputs at scri⁺ are from the identities that hold among them in vacuum in any
Bondi frame, with `h̄` the conjugate of the strain:

    strain    ∂h  − N                                = 0
    news      ∂N  + Ψ₄                               = 0
    psi3      Ψ₃  − ½ ðN                             = 0
    psi2      ∂Ψ₂ + ½ ðΨ₃ − ¼ h̄ Ψ₄                   = 0
    psi1      ∂Ψ₁ + ½ ðΨ₂ − ½ h̄ Ψ₃                   = 0
    psi0      ∂Ψ₀ + ½ ðΨ₁ − ¾ h̄ Ψ₂                   = 0
    imaginary 2i Im Ψ₂ + ¼ (ð²h − ð̄²h̄ + h̄ N − h N̄)   = 0

For each a pair of vectors over `w.t`, but for its first and last three times: the `residual`,
the root of the sum of `|·|²` over the modes to `lmax`, and the `size`, the same of the largest
term. `∂` is a difference of sixth order between the rows, which have to be at equal distances.
The products are of the modes in `w`, so that what these leave out is in the residuals.
"""
function bianchi_residuals(w::ScriWaveform; lmax::Integer=w.lmax)
    n = length(w)
    n ≥ 7 || throw(ArgumentError("the differences take at least 7 rows, and there are $n"))
    δ = (w.t[end] - w.t[1]) / (n - 1)
    all(k -> abs(w.t[k + 1] - w.t[k] - δ) < 1e-6δ, 1:(n - 1)) || throw(ArgumentError(
        "the rows of the waveform are not at equal distances"))
    fine = EquiangularGrid(2 * w.lmax)
    nmodes = (w.lmax + 1)^2
    pad(f) = [f; zeros(ComplexF64, (2 * w.lmax + 1)^2 - nmodes)]
    cut(f) = f[1:((lmax + 1)^2)]
    # Fields are pairs of modes on the fine grid and a spin.
    val((f, s)) = evaluate(fine, f, s)
    ð((f, s)) = (ash_eth(fine, f, s), s + 1)
    ð̄((f, s)) = (ash_ethbar(fine, f, s), s - 1)
    bar(x) = (transform(fine, conj(val(x)), -x[2]), -x[2])
    times(x, y) = (transform(fine, val(x) .* val(y), x[2] + y[2]), x[2] + y[2])
    times(c::Number, (f, s)::Tuple) = (c * f, s)
    names = (:strain, :news, :psi3, :psi2, :psi1, :psi0, :imaginary)
    out = NamedTuple{names}(map(_ -> (; residual=zeros(n - 6), size=zeros(n - 6)), names))
    for k in 4:(n - 3)
        h, N, ψ4, ψ3, ψ2, ψ1, ψ0 = map(keys(SCRI_QUANTITIES), values(SCRI_QUANTITIES)) do q, s
            (pad(w[q][:, k]), s)
        end
        ∂(q) = (pad(sum(c * (w[q][:, k + j] - w[q][:, k - j])
                        for (j, c) in enumerate(SLOPE)) / δ), SCRI_QUANTITIES[q])
        h̄ = bar(h)
        terms = (; strain=(∂(:strain), times(-1, N)), news=(∂(:news), ψ4),
                 psi3=(ψ3, times(-1 / 2, ð(N))),
                 psi2=(∂(:psi2), times(1 / 2, ð(ψ3)), times(-1 / 4, times(h̄, ψ4))),
                 psi1=(∂(:psi1), times(1 / 2, ð(ψ2)), times(-1 / 2, times(h̄, ψ3))),
                 psi0=(∂(:psi0), times(1 / 2, ð(ψ1)), times(-3 / 4, times(h̄, ψ2))),
                 imaginary=(ψ2, times(-1, bar(ψ2)), times(1 / 4, ð(ð(h))),
                            times(-1 / 4, ð̄(ð̄(h̄))), times(1 / 4, times(h̄, N)),
                            times(-1 / 4, times(h, bar(N)))))
        for name in names
            fs = map(x -> cut(first(x)), terms[name])
            out[name].residual[k - 3] = norm(sum(fs))
            out[name].size[k - 3] = maximum(norm, fs)
        end
    end
    return out
end
