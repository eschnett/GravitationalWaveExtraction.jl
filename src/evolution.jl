# The evolution in retarded time: where the worldtube's data come from, the gauge's
# hooks, the Runge–Kutta step, and the checkpoint. `CODE.md`, "The evolution in retarded
# time".

################################################################################
# The worldtube's data, one time after another

"""
    WorldtubeSource

Where [`evolve!`](@ref) takes the Bondi–Sachs data on the worldtube from: a sequence of
samples, `n = 1, 2, …`, at times that increase in equal steps. A source `s` has two methods,

- `length(s)`, how many samples there are now, which may grow from one call to the next;
- `s[n]`, the [`BondiWorldtube`](@ref) of sample `n`.

The samples are asked for in order, each once, but for the first after a restart.
[`FileSource`](@ref) and [`ProviderSource`](@ref) are the package's own.
"""
abstract type WorldtubeSource end

Base.lastindex(s::WorldtubeSource) = length(s)

"""
    FileSource(path; lmax, block = 16)

The worldtube file at `path`, from [`open_worldtube`](@ref), read `block` rows at a time.
`lmax` is that of the Bondi–Sachs data, and by default the file's; see
[`bondi_worldtube`](@ref). The file is open only while it is read, and `length` looks at it
again each time, so that a file that grows is followed.
"""
mutable struct FileSource <: WorldtubeSource
    const path::String
    const lmax::Int
    const block::Int
    series::WorldtubeSeries
    first::Int                              # the row of `series[1]`
end

function FileSource(path::AbstractString; lmax::Union{Nothing,Integer}=nothing,
                    block::Integer=16)
    block ≥ 1 || throw(ArgumentError("a block has at least one row, got $block"))
    empty = read_worldtube(path; rows=1:0)
    l = something(lmax, GravitationalWaveExtraction.lmax(empty.sphere))
    return FileSource(path, l, block, empty, 1)
end

Base.length(s::FileSource) = open_series((sphere, n, read_rows) -> n, s.path)

function Base.getindex(s::FileSource, n::Integer)
    if !(s.first ≤ n < s.first + length(s.series))
        s.series = open_series(s.path) do sphere, nrows, read_rows
            1 ≤ n ≤ nrows || throw(BoundsError(s, n))
            read_rows(n:min(n + s.block - 1, nrows))
        end
        s.first = n
    end
    return bondi_worldtube(s.series[n - s.first + 1]; lmax=s.lmax)
end

"""
    ProviderSource(provider_at, sphere, times)

The worldtube data of a provider, sampled when they are asked for: `provider_at(t)` is the
provider bound to the time `t`, as `t -> analytic_provider(metric, t)`, and `times` a vector
or a range. The derivatives are the provider's, not the modes'.
"""
struct ProviderSource{F,T<:AbstractVector{<:Real}} <: WorldtubeSource
    provider_at::F
    sphere::ExtractionSphere
    times::T
end

Base.length(s::ProviderSource) = length(s.times)
Base.getindex(s::ProviderSource, n::Integer) =
    bondi_worldtube(sample(s.provider_at(s.times[n]), s.sphere, s.times[n]))

################################################################################
# The gauge

"""
    ConeGauge

The coordinates in which the cone is solved, given as what [`evolve!`](@ref) calls at every
Runge–Kutta stage. A gauge `g` may have quantities of its own that are stepped with `J`, the
`NamedTuple` of arrays `extra`. With `b` the worldtube's data, a [`BondiWorldtube`](@ref),
its methods are

- `initial_extra(g, cone, b, J) -> extra`, on the first cone;
- `inner_boundary(g, cone, b, extra) -> (; R, β, Q, U)`, the values at the worldtube for the
  first half of the hierarchy;
- `outer_boundary!(g, cone, b, extra, s) -> (; ∂uR, W, H), ∂extra`, those for the second
  half, and `∂_u` of `extra` by the same names. `s` has the first half's solution on the
  cone: `s.J`, `s.∂J` (`∂_y J`), `s.K`, `s.β`, `s.Q`, `s.U`, and the matrix `s.R`. `s.U` may
  be changed in place by a function of the angles, and nothing else of `s` may be changed;
- `boundary_J(g, cone, b, extra) -> J`, the worldtube's own `J`, to which `J` at `y = −1`
  is set after each step, in the way the evolution's `reset` says, or `nothing` to leave
  what `H` has made of it;
- `keeps_ends(g) -> Bool`, whether the filter leaves `H` at both ends of the cone.

Each has a method for any `ConeGauge` that passes the worldtube's own values on and has
nothing extra, so that a gauge defines what it changes.
"""
abstract type ConeGauge end

initial_extra(::ConeGauge, cone, b, J) = (;)
inner_boundary(::ConeGauge, cone, b, extra) = (; b.R, b.β, b.Q, b.U)
outer_boundary!(::ConeGauge, cone, b, extra, s) = (; b.∂uR, b.W, b.H), (;)
boundary_J(::ConeGauge, cone, b, extra) = b.J
keeps_ends(::ConeGauge) = false

"""
    WorldtubeGauge()

The worldtube's own coordinates: `u`, `θ` and `φ` are its `t`, `θ` and `φ` everywhere on
the cone, scri⁺ included. There is nothing extra to evolve.
"""
struct WorldtubeGauge <: ConeGauge end

"""
    SolvedCone

A null cone with everything on it: the retarded time `u`, the variables `fields`, a
[`ConeFields`](@ref); the worldtube's Bondi radius `R` and its `∂uR` in the coordinates of
the cone; the gauge's own quantities `extra` and their `∂_u`, `∂extra`; and `worldtube`, the
[`BondiWorldtube`](@ref) it was solved from. An observer of [`evolve!`](@ref) gets one for
every completed step.
"""
struct SolvedCone{E<:NamedTuple,D<:NamedTuple}
    u::Float64
    fields::ConeFields
    R::Matrix{Float64}
    ∂uR::Matrix{Float64}
    extra::E
    ∂extra::D
    worldtube::BondiWorldtube
end

# The cone of the state `(J, extra...)` at the worldtube data `b`.
function solve_state(cone, gauge, b, state)
    lmax(b.sphere) == lmax(cone) || throw(ArgumentError(
        "the worldtube data are at lmax = $(lmax(b.sphere)) and the cone at " *
        "$(lmax(cone)); `FileSource(path; lmax)` puts them on a finer grid"))
    extra = Base.tail(state)
    inner = inner_boundary(gauge, cone, b, extra)
    s = solve_βQU(cone, state.J; inner...)
    outer, ∂extra = outer_boundary!(gauge, cone, b, extra, s)
    keys(∂extra) == keys(extra) || throw(ArgumentError(
        "the gauge $gauge evolves $(keys(extra)) and gave derivatives of $(keys(∂extra))"))
    fields = solve_WH(cone, s; outer..., keep_ends=keeps_ends(gauge))
    return SolvedCone(b.t, fields, inner.R, outer.∂uR, extra, ∂extra, b)
end

################################################################################
# The evolution

"""
    inverse_cubic(cone, b::BondiWorldtube)

`J = A (1 − y) + B (1 − y)³` on the cone, with the worldtube's `J` and `∂_y J`: the data on
the first cone when nothing better is known.
"""
function inverse_cubic(cone::NullCone, b::BondiWorldtube)
    z = one_minus_y(cone)
    return @. (3 * b.J + b.R * b.∂rJ) / 4 * z - (b.J + b.R * b.∂rJ) / 16 * z^3
end

"""
    CharacteristicEvolution(cone, source; J, first = 1, gauge = WorldtubeGauge(),
                            reset = :linear)

The state of an evolution along the null cones from a worldtube: `J` on the cone at the
retarded time `u`, that of the sample `n` of the [`WorldtubeSource`](@ref) `source`, and
what the [`ConeGauge`](@ref) evolves besides, together the `NamedTuple` `state`. It starts
at the sample `first`, from `J`, an array over the cone, or by default from
[`inverse_cubic`](@ref), in either case without the angular modes that the cone's filter
drops. [`evolve!`](@ref) advances it, and [`save_checkpoint`](@ref) writes it to a file.

`reset` is how `J` at `y = −1` is set to the worldtube's after each step. What it is off by is
the step's error there, and

- `:linear` adds the difference times `(1 − y)/2` along the whole ray, which has no higher
  derivative, and leaves `J` at scri⁺ as it is;
- `:point` changes the value at that point alone, as this package did at first. The polynomial
  along the ray then has a kink of that size at its end, whose third derivative at scri⁺ is in
  `Ψ₀` and spoils it from a distant worldtube.
"""
mutable struct CharacteristicEvolution{G<:ConeGauge,S<:WorldtubeSource,N<:NamedTuple}
    const cone::NullCone
    const source::S
    const gauge::G
    const reset::Symbol
    n::Int
    u::Float64
    state::N                                # J and the gauge's own
    observed::Bool                          # whether an observer has had this cone
    solved::Union{Nothing,SolvedCone}       # this cone, once it has been solved
end

function CharacteristicEvolution(cone::NullCone, source::WorldtubeSource; J=nothing,
                                 first::Integer=1, gauge::ConeGauge=WorldtubeGauge(),
                                 reset::Symbol=:linear)
    check_reset(reset)
    1 ≤ first ≤ length(source) || throw(ArgumentError(
        "the first cone is at sample $first of the worldtube, which has $(length(source))"))
    b = source[first]
    lmax(b.sphere) == lmax(cone) || throw(ArgumentError(
        "the worldtube data are at lmax = $(lmax(b.sphere)) and the cone at $(lmax(cone))"))
    J0 = J === nothing ? inverse_cubic(cone, b) : Array{ComplexF64,3}(J)
    size(J0) == size(cone) || throw(ArgumentError(
        "J on $cone is an array of size $(size(cone)), got $(size(J0))"))
    J0 = filter_angles(cone, J0, 2)
    extra = initial_extra(gauge, cone, b, J0)
    haskey(extra, :J) && throw(ArgumentError(
        "the gauge $gauge cannot call a quantity of its own `J`"))
    all(x -> x isa Array{<:Union{Float64,ComplexF64}}, values(extra)) ||
        throw(ArgumentError(
            "what the gauge $gauge evolves has to be arrays of Float64 or ComplexF64"))
    return CharacteristicEvolution(cone, source, gauge, reset, Int(first), b.t,
                                   (; J=J0, extra...), false, nothing)
end

check_reset(reset) = reset in (:point, :linear) || throw(ArgumentError(
    "J at the worldtube is reset at the `:point` or along the ray, `:linear`; got `:$reset`"))

Base.show(io::IO, ev::CharacteristicEvolution) =
    print(io, "CharacteristicEvolution(", ev.cone, ", ", ev.gauge, "; n = ", ev.n,
          ", u = ", ev.u, ")")

"""
    evolve!(ev::CharacteristicEvolution; until = Inf, steps = typemax(Int),
            observer = nothing) -> Int

Step `∂_u J = H` at fixed `y` by the classical fourth-order Runge–Kutta rule, two samples of
the worldtube a step, until the source has no further two, the next step would pass `until`
by more than rounding, or `steps` steps are done. It returns the number of steps taken; called again, it goes on,
with what the source has got since.

`observer(cone::SolvedCone)` is called with every cone once, in order: the first one, and
then that after each completed step. It must not change what it gets.
"""
function evolve!(ev::CharacteristicEvolution; until::Real=Inf, steps::Integer=typemax(Int),
                 observer=nothing)
    if observer !== nothing && !ev.observed
        observer(solved!(ev))
        ev.observed = true
    end
    # Asked again only when the known samples are used up: a file is opened for it.
    available = length(ev.source)
    taken = 0
    while taken < steps
        ev.n + 2 ≤ available || (available = length(ev.source))
        ev.n + 2 ≤ available || break
        step!(ev, until) || break
        taken += 1
        if observer !== nothing
            observer(solved!(ev))
            ev.observed = true
        end
    end
    return taken
end

function solved!(ev)
    if ev.solved === nothing
        ev.solved = solve_state(ev.cone, ev.gauge, ev.source[ev.n], ev.state)
    end
    return ev.solved
end

# `state + h rate`, component by component.
advance(state, h, rate) = map((x, k) -> x .+ h .* k, state, rate)
rate(c::SolvedCone) = (; J=c.fields.H, c.∂extra...)

function step!(ev, until)
    k1 = solved!(ev)
    b1, b2 = ev.source[ev.n + 1], ev.source[ev.n + 2]
    h = b2.t - ev.u
    b2.t ≤ until + 1e-6h || return false    # times that are equal but for rounding are
    h > 0 && abs(b1.t - ev.u - h / 2) ≤ 1e-6h || throw(ArgumentError(
        "a step takes two worldtube samples at equal distances, and those from " *
        "$(ev.n) to $(ev.n + 2) are at t = $(ev.u), $(b1.t) and $(b2.t): a sample is " *
        "missing, or the cadence changes in the middle of a step"))
    (; cone, gauge, state) = ev
    r1 = rate(k1)
    r2 = rate(solve_state(cone, gauge, b1, advance(state, h / 2, r1)))
    r3 = rate(solve_state(cone, gauge, b1, advance(state, h / 2, r2)))
    r4 = rate(solve_state(cone, gauge, b2, advance(state, h, r3)))
    new = map((x, k1, k2, k3, k4) -> x .+ (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4),
              state, r1, r2, r3, r4)
    all(isfinite, new.J) || error(
        "J is not finite after the step from u = $(ev.u) to $(b2.t); the evolution is " *
        "unstable, and a step of $h is probably too long for lmax = $(lmax(cone)) and " *
        "$(length(cone.radial)) radial points")
    J = boundary_J(gauge, cone, b2, Base.tail(new))
    J === nothing || reset_boundary!(new.J, cone, filter_angles(cone, J, 2), ev.reset)
    ev.state = new
    ev.n += 2
    ev.u = b2.t
    ev.observed = false
    ev.solved = solve_state(cone, gauge, b2, new)
    return true
end

# Set `J` at `y = −1` to `J1`; see `CharacteristicEvolution`.
function reset_boundary!(J, cone, J1, reset)
    if reset === :linear
        J .+= (J1 .- J[:, :, 1]) .* one_minus_y(cone) ./ 2
    end
    J[:, :, 1] = J1                         # with `:linear` it is that but for rounding
    return J
end

################################################################################
# The checkpoint

const CHECKPOINT_FORMAT = "GravitationalWaveExtraction characteristic state"
const CHECKPOINT_VERSION = 1

"""
    save_checkpoint(path, ev::CharacteristicEvolution; also = nothing)

Write the state of the evolution to the HDF5 file `path`, in the place of what is there; a
run that dies meanwhile leaves the old file. [`load_checkpoint`](@ref) reads it.
`also(h5)` may write more to the same file, in groups of its own, so that what an observer
keeps is of the same moment.
"""
function save_checkpoint(path::AbstractString, ev::CharacteristicEvolution; also=nothing)
    b = solved!(ev).worldtube
    φ = ev.cone.filter
    new = path * ".new"
    h5open(new, "w") do h5
        a = attributes(h5)
        a["format"] = CHECKPOINT_FORMAT
        a["version"] = CHECKPOINT_VERSION
        a["u"] = ev.u
        a["sample"] = ev.n
        a["observed"] = Int(ev.observed)
        a["center"] = collect(b.sphere.center)
        a["radius"] = b.sphere.radius
        a["lmax"] = lmax(ev.cone)
        a["nradial"] = length(ev.cone.radial)
        a["filter"] = φ === nothing ? Float64[] : [φ.lmax, φ.α, φ.halfpower]
        a["gauge"] = string(nameof(typeof(ev.gauge)))
        a["reset"] = String(ev.reset)
        a["state"] = collect(String.(keys(ev.state)))
        for (name, x) in pairs(ev.state)
            h5[String(name)] = x
        end
        also === nothing || also(h5)
    end
    mv(new, path; force=true)
    return nothing
end

# From the attributes of a checkpoint. Before there was a choice it was `:point`.
checkpoint_reset(a) = haskey(a, "reset") ? Symbol(read(a["reset"])) : :point

"""
    load_checkpoint(path, source; gauge = WorldtubeGauge()) -> CharacteristicEvolution

The evolution that [`save_checkpoint`](@ref) wrote to `path`, to be continued by
[`evolve!`](@ref) with a `source` that has the same samples up to there and may have more.
It continues to the bit as the one that was saved would have. The `gauge` has to be given
again, since the file has its name and what it evolves, not the gauge itself. The `reset` is the
file's. One without it was written when there was only `:point`, and goes on with that: resuming an
old run keeps its old behaviour, `Ψ₀` included, and does not take the new default.
"""
function load_checkpoint(path::AbstractString, source::WorldtubeSource;
                         gauge::ConeGauge=WorldtubeGauge())
    isfile(path) || throw(ArgumentError("there is no checkpoint $path"))
    return h5open(path, "r") do h5
        a = attributes(h5)
        haskey(a, "format") && read(a["format"]) == CHECKPOINT_FORMAT ||
            throw(ArgumentError("$path is not a checkpoint of a characteristic evolution"))
        version = read(a["version"])
        version == CHECKPOINT_VERSION || throw(ArgumentError(
            "$path has version $version of the format, and this package reads " *
            "version $CHECKPOINT_VERSION"))
        name = read(a["gauge"])
        name == string(nameof(typeof(gauge))) || throw(ArgumentError(
            "$path was written in the gauge $name, and the one given is $gauge"))
        n, u = read(a["sample"]), read(a["u"])
        n ≤ length(source) || throw(ArgumentError(
            "$path is at sample $n of the worldtube, and the source has $(length(source))"))
        b = source[n]
        b.t == u && b.sphere.center == read(a["center"]) &&
            b.sphere.radius == read(a["radius"]) || throw(ArgumentError(
            "$path is of another worldtube: at sample $n it has u = $u on a sphere of " *
            "radius $(read(a["radius"])) about $(read(a["center"])), and the source " *
            "t = $(b.t) on $(b.sphere)"))
        f = read(a["filter"])
        filter = isempty(f) ? nothing : ConeFilter(Int(f[1]); α=f[2], halfpower=Int(f[3]))
        cone = NullCone(read(a["lmax"]), read(a["nradial"]); filter)
        names = Tuple(Symbol.(read(a["state"])))
        state = NamedTuple{names}(map(q -> read(h5[String(q)]), names))
        reset = checkpoint_reset(a)
        check_reset(reset)
        return CharacteristicEvolution(cone, source, gauge, reset, n, u, state,
                                       read(a["observed"]) == 1, nothing)
    end
end
