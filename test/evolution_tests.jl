# The evolution in retarded time against solutions known on every cone, its stability, the
# sources it reads, the gauge's hooks, the observer and the checkpoint.

using HDF5
using SpacetimeMetrics
using StaticArrays
using Test
using GravitationalWaveExtraction
using GravitationalWaveExtraction: ConeGauge, filter_angles, one_minus_y

coneJ(ev) = ev.state.J

# From the exact J at `u0` to `u1`: the largest error of J in the volume.
function evolution_error(case, first, last, u0, u1, (lmax, n, h))
    cone = NullCone(lmax, n)
    ev = CharacteristicEvolution(cone, worldtube_source(case, cone, u0, u1, h);
                                 J=exact_J(first, cone))
    evolve!(ev)
    @test ev.u == u1
    return largest(coneJ(ev) - exact_J(last, cone))
end

# The quick tier has the one with the larger J.
const NONLINEAR_EVOLUTIONS = [
    (; name="flat space on the cones of a wavy surface", case=WAVY, u0=0.7, u1=4.7,
     J=0.25, h=0.25, floor=1e-6, tier=:quick),
    (; name="the bouncing hole", case=BOUNCING, u0=5.0, u1=15.0, J=7e-4, h=0.25,
     floor=2e-9, tier=:gate)]

@tier_each c.tier @testset "An exact nonlinear evolution is followed: $(c.name)" for
        c in NONLINEAR_EVOLUTIONS
    # Guards what no linear test sees: that H is ∂_uJ at fixed y on a worldtube that moves,
    # that every stage has the worldtube of its own time, and that the hierarchy and the
    # step fit together. The reference is the null rays at each time and no field equation.
    first, last = exact_volume(c.case, c.u0; lmax=20), exact_volume(c.case, c.u1; lmax=20)
    err(resolution) = evolution_error(c.case, first, last, c.u0, c.u1, resolution)
    @test largest(exact_J(last, NullCone(16, 8))) > c.J
    angular_errs = [err((l, 8, c.h)) for l in (8, 12, 16)]
    radial_errs = [err((16, n, c.h)) for n in (4, 6, 8)]
    step_errs = [err((16, 8, h)) for h in (2.0, 1.0, 0.5)]
    @info c.name Tuple(angular_errs) Tuple(radial_errs) Tuple(step_errs)
    for errs in (angular_errs, radial_errs), i in 1:2
        @test errs[i + 1] < max(errs[i] / 10, c.floor)
    end
    @test angular_errs[3] < c.floor
    @test step_errs[1] / step_errs[2] > 14 && step_errs[2] / step_errs[3] > 14
end

# Regular at scri⁺: no part of J that does not fall off (`CODE.md`, "The analytic
# worldtubes").
regular(amplitude; ν=1.0, C=1.5) =
    LinearizedBondi(; amplitude, ν, B2=0, C2a=C, C2b=3C / ν^2, B3=0, C3a=C,
                    C3b=-3im * C / ν^3)
const LINEAR_SPHERE = ExtractionSphere((0, 0, 0), 5.0, 6)
# At the worldtube's time `t`, where the solution's own retarded time is `t − 5`.
function linear_J(m, t, cone)
    return [bondi_exact(m, t - 5, y == 1 ? 1e100 : 10 / (1 - y), n).J
            for n in LINEAR_SPHERE.normals, y in cone.radial.y]
end
# The largest error of J over all the steps to `u1`, over the amplitude.
function linear_error(amplitude, n, h, u1)
    m = regular(amplitude)
    cone = NullCone(6, n)
    ev = CharacteristicEvolution(cone, worldtube_source(m, LINEAR_SPHERE, 0.0, u1, h);
                                 J=linear_J(m, 0.0, cone))
    most = Ref(0.0)
    evolve!(ev; observer=c -> (most[] = max(most[], largest(c.fields.J -
                                                            linear_J(m, c.u, cone)))))
    return most[] / amplitude
end

@testset "The linearised solution stays the analytic one for ten periods" begin
    # Guards the evolution over many periods. The solution is exact to first order in its
    # amplitude, so that what is left has to go as the square, and must not accumulate.
    u1 = 20π
    errs = [linear_error(a, 8, u1 / 400, u1) for a in (1e-2, 1e-3)]
    short = linear_error(1e-2, 8, u1 / 400, u1 / 10)
    @info "the linearised solution over its amplitude, 1e-2 and 1e-3" Tuple(errs) short
    @test errs[1] / errs[2] ≈ 10 rtol = 0.1
    @test errs[1] < 2short
    @test errs[1] < 0.05
end

@testset "The step is of fourth order, and the radial points converge" begin
    # Guards the weights and the times of the Runge–Kutta stages, at an amplitude whose
    # square is out of sight. J of this solution is a polynomial of degree 4 in 1 − y, so
    # that 5 points could hold it but for the filter, which takes the last coefficient.
    u1 = 2π
    steps = [linear_error(1e-7, 8, u1 / k, u1) for k in (8, 16, 32)]
    radial = [linear_error(1e-7, n, u1 / 64, u1) for n in (4, 5, 6, 8)]
    @info "the error over the amplitude" Tuple(steps) Tuple(radial)
    for i in 1:2
        @test 3.8 < log2(steps[i] / steps[i + 1]) < 4.6
    end
    @test radial[1] > 10radial[2] && radial[2] > 100radial[3]
    @test radial[3] < 1e-6 && radial[4] < 1e-6
end

@testset "Schwarzschild at rest stays at rest" begin
    # Guards against rounding that adds up, from exact data and from the cubic ansatz,
    # which is exact here.
    cone = NullCone(8, 8)
    source = worldtube_source(KerrSchild(1.0), ExtractionSphere((0, 0, 0), 15.0, 8), 0.0,
                              100.0, 1.0)
    for J in (zeros(ComplexF64, size(cone)), nothing)
        ev = CharacteristicEvolution(cone, source; J)
        @test evolve!(ev) == 100
        @test largest(coneJ(ev)) < 1e-14
    end
end

@testset "The cubic ansatz has the worldtube's J and ∂_yJ and vanishes at scri⁺" begin
    # Guards the two coefficients. J on the first cone is its filtered form.
    cone = NullCone(8, 8)
    source = worldtube_source(BOUNCING, cone, 7.0, 8.0, 1.0)
    b = source[1]
    J = inverse_cubic(cone, b)
    ∂J = GravitationalWaveExtraction.∂y(cone, J)
    @test largest(b.J) > 1e-4
    @test largest(J[:, :, 1] - b.J) < 1e-17
    @test largest(∂J[:, :, 1] - b.R .* b.∂rJ / 2) < 1e-15
    @test largest(J[:, :, end]) == 0
    @test coneJ(CharacteristicEvolution(cone, source)) == filter_angles(cone, J, 2)
end

@tier_each tier @testset "The $name hole stays stable, and J stays on the worldtube" for
        (name, case, period, k, tier) in (("bouncing", BOUNCING, 20.0, 20, :quick),
                                          ("orbiting", ORBITING, 20π, 40, :gate))
    # Guards against the onset of an instability: without the filter the bouncing hole's
    # error grows from one period to the next. `scripts/check_evolution.jl long` goes on to
    # 1000 M. J at y = −1 is the worldtube's, less what the filter drops.
    cone = NullCone(8, 8)
    source = worldtube_source(case, cone, 0.0, 5period, period / k)
    ev = CharacteristicEvolution(cone, source; J=exact_J(case, 0.0, cone; lmax=12))
    exact = exact_J(case, 0.0, cone; lmax=12)
    errs = map(1:5) do k
        evolve!(ev; until=k * period)
        largest(coneJ(ev) - exact)              # periodic
    end
    @info "the error after each period" period Tuple(errs)
    @test errs[1] < 2e-5
    @test errs[5] < 1.5errs[1]
    J = filter_angles(cone, source[ev.n].J, 2)
    @test coneJ(ev)[:, :, 1] == J
end

@testset "Noise on the worldtube does not grow" begin
    # Guards the modes that nothing excites but rounding. What a run accumulates may be
    # some multiple of the noise, and not more after 200 M than after 50 M.
    ε = 1e-13
    cone = NullCone(8, 8)
    source = NoisySource(worldtube_source(ROTATING, cone, 0.0, 200.0, 1.0), ε)
    ev = CharacteristicEvolution(cone, source; J=zeros(ComplexF64, size(cone)))
    most = Dict(50 => 0.0, 200 => 0.0)
    evolve!(ev; observer=c -> begin
        k = c.u ≤ 50 ? 50 : 200
        most[k] = max(most[k], largest(c.fields.J))
    end)
    @info "J over the noise, to 50 M and to 200 M" most[50] / ε most[200] / ε
    @test most[50] < 100ε && most[200] < 100ε
    @test most[200] < 3most[50]
end

@testset "The linear reset keeps J on the worldtube, the order and the stability" begin
    # Guards `reset = :linear` in the worldtube's gauge: `J` at `y = −1` is still the
    # worldtube's to the bit, nothing accumulates, and noise does not grow.
    m = regular(1e-7)
    cone = NullCone(6, 8)
    errs = map((8, 16, 32)) do k
        source = worldtube_source(m, LINEAR_SPHERE, 0.0, 2π, 2π / k)
        ev = CharacteristicEvolution(cone, source; J=linear_J(m, 0.0, cone), reset=:linear)
        evolve!(ev)
        @test coneJ(ev)[:, :, 1] == filter_angles(cone, source[ev.n].J, 2)
        largest(coneJ(ev) - linear_J(m, ev.u, cone)) / 1e-7
    end
    @info "the error over the amplitude" errs
    @test all(errs[i] > 12errs[i + 1] for i in 1:2)
    ε = 1e-13
    cone = NullCone(8, 8)
    source = NoisySource(worldtube_source(ROTATING, cone, 0.0, 200.0, 1.0), ε)
    ev = CharacteristicEvolution(cone, source; J=zeros(ComplexF64, size(cone)), reset=:linear)
    evolve!(ev)
    @test largest(coneJ(ev)) < 100ε
    @test_throws "linear" CharacteristicEvolution(cone, source; reset=:none)
end

@testset "A checkpoint has its reset, and an old one is of the point" begin
    # Guards a resumed run against going on with the other one, the new default above all.
    mktempdir() do dir
        path = joinpath(dir, "check.h5")
        cone = NullCone(6, 6)
        source = worldtube_source(BOUNCING, cone, 0.0, 8.0, 0.5)
        whole = CharacteristicEvolution(cone, source)
        @test whole.reset === :linear
        evolve!(whole)
        ev = CharacteristicEvolution(cone, source; reset=:linear)
        evolve!(ev; steps=7)
        save_checkpoint(path, ev)
        again = load_checkpoint(path, source)
        @test again.reset === :linear
        evolve!(again)
        @test same_bits(coneJ(again), coneJ(whole))
        h5open(h5 -> delete_attribute(h5, "reset"), path, "r+")
        @test load_checkpoint(path, source).reset === :point
    end
end

@testset "A step that is too long is an error and not a waveform" begin
    cone = NullCone(8, 8)
    source = NoisySource(worldtube_source(ROTATING, cone, 0.0, 6000.0, 30.0), 1e-13)
    ev = CharacteristicEvolution(cone, source; J=zeros(ComplexF64, size(cone)))
    @test_throws "unstable" evolve!(ev)
end

# A gauge with quantities of its own: it takes the rigid rotation out of U, which makes the
# rotating hole one at rest, and evolves the angle that goes with it, a clock whose rate
# depends on u, and one whose rate is that of the proper time at scri⁺.
struct Corotating <: ConeGauge
    ω::Float64
end
GravitationalWaveExtraction.initial_extra(::Corotating, cone, b, J) =
    (; angle=zeros(size(b.R)), clock=zeros(ComplexF64, 1), time=fill(b.t, size(b.R)))
function GravitationalWaveExtraction.outer_boundary!(g::Corotating, cone, b, extra, s)
    s.U .-= [im * g.ω * hypot(n[1], n[2]) for n in b.sphere.normals]
    ∂extra = (; angle=fill(g.ω, size(b.R)), clock=[cis(b.t)],
              time=exp.(2 .* s.β[:, :, end]))
    return (; b.∂uR, b.W, b.H), ∂extra
end

# It names what it evolves and gives no derivative of it.
struct BadGauge <: ConeGauge
    extra::NamedTuple
end
GravitationalWaveExtraction.initial_extra(g::BadGauge, cone, b, J) = g.extra

@testset "A gauge changes U between the stages and evolves quantities of its own" begin
    # Guards the hooks step 7 is built on: the change of U has to reach W and H and the
    # observer, and what is evolved has to have the stages' times and weights.
    cone = NullCone(8, 6)
    seen = SolvedCone[]
    source = worldtube_source(ROTATING, cone, 0.0, 8.0, 0.5)
    ev = CharacteristicEvolution(cone, source; gauge=Corotating(0.1))
    evolve!(ev; observer=c -> push!(seen, c))
    @test [c.u for c in seen] == 0.0:0.5:8.0
    c = seen[end]
    @test largest(c.fields.U) < 1e-14 && largest(source[1].U) > 0.09
    @test largest(c.fields.J) < 1e-13
    @test c.fields.J == ev.state.J && c.R == c.worldtube.R && c.worldtube.t == 8.0
    @test c.extra == Base.tail(ev.state) && keys(c.∂extra) == (:angle, :clock, :time)
    @test all(≈(0.8), c.extra.angle) && all(≈(8.0), c.extra.time)
    # A rate that depends on u alone is integrated by Simpson's rule: its error is
    # h⁴/2880 of the integral.
    exact = (cis(8.0) - 1) / im
    simpson = abs(c.extra.clock[1] / exact - 1)
    @test simpson ≈ 0.5^4 / 2880 rtol = 0.05

    for extra in ((; J=zeros(1)), (; x=1.0))
        @test_throws ArgumentError CharacteristicEvolution(cone, source;
                                                           gauge=BadGauge(extra))
    end
    @test_throws ArgumentError evolve!(CharacteristicEvolution(
        cone, source; gauge=BadGauge((; x=zeros(1)))))
end

# The worldtube file of the bouncing hole, its rows `ns` of the samples 1, 2, …, δ apart.
file_modes(t, sphere) = worldtube_modes(sample(analytic_provider(BOUNCING.metric, t), sphere, t))
function append_rows(path, sphere, ns; δ=0.25)
    restart = isfile(path) ? δ * (first(ns) - 1) : nothing
    open_worldtube(path, sphere; restart) do f
        foreach(n -> push!(f, file_modes(δ * (n - 1), sphere)), ns)
    end
end

@testset "A run that follows a growing file is the uninterrupted one, to the bit" begin
    # Guards the checkpoint and the reading in pieces: a sample skipped or taken twice at a
    # stop, a first stage that is not solved again as it was, a filter or a gauge's
    # quantity that is lost on the way. The file ends once in the middle of a step.
    mktempdir() do dir
        whole, growing, check = joinpath.(dir, ("whole.h5", "growing.h5", "check.h5"))
        sphere = tube(BOUNCING, 6)
        gauge = Corotating(0.0)
        append_rows(whole, sphere, 1:33)
        seen, seen_again = Float64[], Float64[]
        ev = CharacteristicEvolution(NullCone(6, 6), FileSource(whole; block=5); gauge)
        @test evolve!(ev; observer=c -> push!(seen, c.u)) == 16

        append_rows(growing, sphere, 1:12)
        first = CharacteristicEvolution(NullCone(6, 6), FileSource(growing); gauge)
        observer = c -> push!(seen_again, c.u)
        @test evolve!(first; observer) == 5 && first.n == 11
        @test evolve!(first; observer) == 0
        save_checkpoint(check, first)
        append_rows(growing, sphere, 13:20)
        second = load_checkpoint(check, FileSource(growing; block=3); gauge)
        @test evolve!(second; observer) == 4 && second.n == 19
        save_checkpoint(check, second)              # in the place of the first
        append_rows(growing, sphere, 21:33)
        @test evolve!(second; observer, steps=2) == 2       # goes on without a checkpoint
        third = load_checkpoint(check, FileSource(growing); gauge)
        @test evolve!(third) == 7 && evolve!(second; observer) == 5
        for other in (second, third)
            @test other.u == ev.u == 8.0
            @test all(map(same_bits, other.state, ev.state))
        end
        @test seen == seen_again == 0.0:0.5:8.0
        @test readdir(dir) == ["check.h5", "growing.h5", "whole.h5"]
        @test third.cone.filter == ev.cone.filter

        # The file has the metric's modes; a provider has its derivatives too.
        provider = CharacteristicEvolution(NullCone(6, 6),
                                           worldtube_source(BOUNCING, NullCone(6, 6), 0.0, 8.0,
                                                            0.5))
        evolve!(provider)
        @info "file against provider" largest(coneJ(provider) - coneJ(ev))
        @test 0 < largest(coneJ(provider) - coneJ(ev)) < 2e-5

        # What a checkpoint cannot be continued with.
        source = FileSource(growing)
        @test_throws "gauge" load_checkpoint(check, source)
        @test_throws "not a checkpoint" load_checkpoint(growing, source; gauge)
        @test_throws ArgumentError load_checkpoint(joinpath(dir, "none.h5"), source; gauge)
        @test_throws "another worldtube" load_checkpoint(
            check, worldtube_source(BOUNCING, NullCone(6, 6), 0.0, 10.0, 0.4); gauge)
        @test_throws "has 3" load_checkpoint(
            check, worldtube_source(BOUNCING, NullCone(6, 6), 0.0, 0.5, 0.5); gauge)
    end
end

@testset "The file and a provider give the same evolution as ℓ_max grows" begin
    # Guards the production source: the modes' angular derivatives against the provider's.
    errs = map((6, 10, 14)) do lmax
        mktempdir() do dir
            path = joinpath(dir, "a.h5")
            sphere = tube(BOUNCING, lmax)
            open_worldtube(path, sphere) do f
                foreach(t -> push!(f, file_modes(t, sphere)), 5.0:0.25:7.0)
            end
            cone = NullCone(lmax, 6)
            a, b = map((FileSource(path),
                        worldtube_source(BOUNCING, cone, 5.0, 7.0, 0.5))) do source
                ev = CharacteristicEvolution(cone, source)
                evolve!(ev)
                coneJ(ev)
            end
            largest(a - b)
        end
    end
    @info "file against provider" errs
    @test errs[2] < errs[1] / 20 && errs[3] < errs[2] / 20
end

@testset "The evolution refuses a gap and data of another grid" begin
    # Guards against a worldtube with a sample missing, which `read_worldtube` does not
    # notice, and against a stage that would not be at its time.
    cone = NullCone(6, 6)
    sphere = tube(BOUNCING, 6)
    provider_at = t -> analytic_provider(BOUNCING.metric, t)
    for times in ([0, 0.25, 0.5, 0.75, 1.25], [0, 0.25, 0.5, 1.0, 1.25])
        ev = CharacteristicEvolution(cone, ProviderSource(provider_at, sphere, times))
        @test_throws "missing" evolve!(ev)
        @test ev.u == 0.5 && ev.n == 3
        @test evolve!(ev; until=0.75) == 0
    end
    source = ProviderSource(provider_at, sphere, 0:0.25:1)
    @test_throws ArgumentError CharacteristicEvolution(NullCone(8, 6), source)
    @test_throws ArgumentError CharacteristicEvolution(cone, source; first=6)
    @test_throws ArgumentError CharacteristicEvolution(cone, source; J=zeros(3, 3, 3))
    @test CharacteristicEvolution(cone, source; first=3).u == 0.5
    mktempdir() do dir
        path = joinpath(dir, "a.h5")
        append_rows(path, sphere, 1:3)
        s = FileSource(path; lmax=8)
        @test length(s) == lastindex(s) == 3 && s[2].t == 0.25
        @test evolve!(CharacteristicEvolution(NullCone(8, 6), s)) == 1
        @test_throws BoundsError s[4]
        @test_throws ArgumentError FileSource(path; block=0)
    end
end
