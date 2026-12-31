# The spin-0 modes of the worldtube data: their decay, their convergence, their
# phase, and the transforms' safety under threads.

using AbstractSphericalHarmonics
using SpacetimeMetrics
using StaticArrays
using Test
using GravitationalWaveExtraction
using GravitationalWaveExtraction: evaluate, transform

const R = 20.0
const CENTER = (0.5, -0.25, 1.0)
const OFFSET = 2.5              # of the hole from the sphere's centre
const V = 0.4
const DIRECTION = SVector(2.0, -1.0, 2.0) / 3
# A hole displaced by `OFFSET`, and one boosted by `V` and passing the centre at
# t = 0, both along `DIRECTION`.
const DISPLACED = translate(KerrSchild(1.0), SVector(0.0, (CENTER .+ OFFSET .* DIRECTION)...))
const BOOSTED = translate(boost(KerrSchild(1.0), V * DIRECTION), SVector(0.0, CENTER...))
const SPINNING = translate(rotate(KerrSchild(1.0, 0.8), 0.3, 0.7, 0.2),
                           SVector(0.0, CENTER...))

modes_of(m, lmax, t=0.0) =
    worldtube_modes(sample(analytic_provider(m, t), ExtractionSphere(CENTER, R, lmax), t))

# The size of degree `l`, whatever the direction of the axis: with P_l about any
# axis as the field it is √(4π), for every l.
degree(flm, l) = sqrt((2l + 1) * sum(abs2, flm[(l^2 + 1):((l + 1)^2)]))

@testset "The names and the columns agree" begin
    # Guards against a permutation between the names and the values: every
    # quantity's modes, evaluated, are compared with the entry read by hand.
    s = sample(analytic_provider(BOOSTED, 1.0), ExtractionSphere(CENTER, R, 24), 1.0)
    w = worldtube_modes(s)
    @test length(WORLDTUBE_QUANTITIES) == 42 && allunique(WORLDTUBE_QUANTITIES)
    err(name, read) = maximum(abs, evaluate(s.sphere.grid, w[name], 0) - read.(s.values))
    errs = Float64[]
    x = Dict('t' => 1, 'x' => 2, 'y' => 3, 'z' => 4)
    for name in WORLDTUBE_QUANTITIES
        parts = split(String(name), '_')
        along = parts[1] in ("dr", "dt") ? popfirst!(parts) : ""
        kind = popfirst!(parts)
        pick(a, r, t) = along == "" ? a : along == "dr" ? r : t
        push!(errs, err(name, v ->
            if kind == "g"
                pick(v.g, v.∂rg, v.∂tg)[x[parts[1][1]], x[parts[1][2]]]
            elseif kind == "lapse"
                pick(v.α, v.∂rα, v.∂tα)
            else
                pick(v.β, v.∂rβ, v.∂tβ)[x[parts[1][1]] - 1]
            end))
    end
    @info "modes against the sampled values" maximum(errs)
    @test maximum(errs) < 1e-13
    @test_throws ArgumentError w[:g_yx]
end

@testset "A static hole's modes are the closed form's" begin
    # Guards the normalisation and the phase of the modes: about the hole,
    # g_tt = −1 + 2M/r is l = 0 alone and g_tx = 2M/r n_x is l = 1, m = ±1.
    w = worldtube_modes(sample(analytic_provider(KerrSchild(1.0), 0.0),
                               ExtractionSphere((0, 0, 0), R, 8), 0.0))
    gtt, gtx = zeros(ComplexF64, 81), zeros(ComplexF64, 81)
    gtt[1] = (-1 + 2 / R) * sqrt(4π)
    gtx[2] = 2 / R * sqrt(2π / 3)
    gtx[4] = -2 / R * sqrt(2π / 3)
    @test maximum(abs, w[:g_tt] - gtt) < 2e-15
    @test maximum(abs, w[:g_tx] - gtx) < 1e-15
end

@testset "The spectrum decays at the rate of the nearest singularity: $name" for
        (name, m, rate) in (("displaced", DISPLACED, R / OFFSET),
                            ("boosted", BOOSTED, 1 / (V / sqrt(1 - V^2)) + 1 / V))
    # Guards against a sampled field that is not smooth on the sphere (a wrong
    # point, a wrong branch), whose modes decay algebraically or not at all. A
    # hole displaced by d has 1/|x − d| = Σ d^l/R^(l+1) P_l: a factor R/d a
    # degree. A hole boosted by v has (1 + γ²v² cos²)^(-1/2), singular at
    # cos = ±i/(γv): a factor 1/(γv) + √(1 + 1/(γv)²) = 1/(γv) + 1/v a degree.
    w = modes_of(m, 32)
    for name in (:g_tt, :dr_g_xy, :lapse, :dr_shift_x, :dt_g_tx)
        if name == :dt_g_tx && m === DISPLACED
            @test maximum(abs, w[name]) < 1e-15     # it does not move
            continue
        end
        s = [degree(w[name], l) for l in 0:32]
        # Over even degrees, since a centred boosted hole has one parity.
        env(l) = max(s[l + 1], s[l + 2])
        measured = (env(4) / env(10))^(1 / 6)
        @info "decay per degree" name measured rate floor = maximum(abs, w[name][677:end])
        # Powers of l multiply the geometric decay, and move the measured rate
        # away from the asymptotic one. The displaced hole's g_tt has none.
        @test 0.7rate < measured < 1.1rate
        name == :g_tt && m === DISPLACED && @test measured ≈ rate rtol = 1e-3
        @test maximum(abs, w[name][677:end]) < 1e-15    # l = 26 … 32
    end
end

@testset "The modes converge to the field between the points: $name" for
        (name, m, floor_at) in (("spinning", SPINNING, 12), ("displaced", DISPLACED, 20),
                                ("boosted", BOOSTED, 24))
    # Guards the claim that the modes represent the field, not only its values
    # at the points they came from: the modes are evaluated on a grid of twice
    # the largest lmax and compared with the field sampled there.
    fine = sample(analytic_provider(m, 0.0), ExtractionSphere(CENTER, R, 48), 0.0)
    exact = worldtube_modes(fine)
    errs = map(4:4:24) do lmax
        w = modes_of(m, lmax)
        maximum((:g_tt, :dr_g_xy, :dt_g_tx, :dr_lapse, :shift_x)) do q
            padded = zeros(ComplexF64, 49^2)
            padded[1:length(w[q])] = w[q]
            values = evaluate(fine.sphere.grid, exact[q], 0)
            maximum(abs, evaluate(fine.sphere.grid, padded, 0) - values)
        end
    end
    @info "error between the points at lmax = 4, 8, …, 24" name repr(errs)
    # A factor of 50 for every four degrees, down to the floor.
    floor = 5e-15
    @test all(errs[k + 1] < max(errs[k] / 50, floor) for k in 1:5)
    @test all(<(floor), errs[(floor_at ÷ 4):end])
end

@testset "Transforms from several tasks at once are those of one" begin
    # Guards the lock around the transforms and their single OpenMP thread. On
    # four threads, without either, most results are wrong by their own size,
    # and nothing throws. At one thread this cannot fail.
    s = [sample(analytic_provider(BOOSTED, t), ExtractionSphere(CENTER, R, 16), t)
         for t in 0.0:7.0]
    serial = [worldtube_modes(x).modes for x in s]
    grid = first(s).sphere.grid
    values = [evaluate(grid, w[:, 1], 0) for w in serial]
    for _ in 1:20
        @test fetch.([Threads.@spawn(worldtube_modes(x).modes) for x in s]) == serial
        @test fetch.([Threads.@spawn(evaluate(grid, w[:, 1], 0)) for w in serial]) == values
    end
end
