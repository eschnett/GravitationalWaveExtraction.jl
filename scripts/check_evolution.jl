# The evolution in retarded time at more resolutions and for longer than the test suite
# has. `CODE.md`, "What was measured of the evolution", has the output.
#
#     julia --project=test --threads=6 scripts/check_evolution.jl [PART …]
#
# The parts are `accuracy`, `linearised`, `boundary`, `long`, `noise`, `steplimit`,
# `transient` and `cost`; without one, all of them. The threads are for the reference's rays
# only. `long`, `noise` and `steplimit` take up to 20 minutes each.

using LinearAlgebra
using Printf
using SpacetimeMetrics
using StaticArrays
using GravitationalWaveExtraction
using GravitationalWaveExtraction: evaluate, transform

include("../test/helpers/evolution_cases.jl")

largest(f) = maximum(abs, f)
scri(f) = f[:, :, end]

# One evolution to `u1`, and its J.
function evolved(case, cone, J, u0, u1, h; kw...)
    ev = CharacteristicEvolution(cone, worldtube_source(case, cone, u0, u1, h); J, kw...)
    evolve!(ev)
    return ev.state.J
end

const RESOLUTIONS = [[(l, 12, 0.25) for l in (8, 12, 16, 20, 24)];
                     [(20, n, 0.25) for n in (5, 6, 8, 16)];
                     [(20, 12, h) for h in (2.0, 1.0, 0.5, 0.125)]]

function accuracy()
    for (name, case, u0, u1) in (("flat space, wavy surface", WAVY, 0.7, 4.7),
                                 ("bouncing hole", BOUNCING, 5.0, 15.0),
                                 ("orbiting hole", ORBITING, 0.0, 10.0))
        println("\n$name, u = $u0 … $u1\n  lmax   n   step   |J|       error of J")
        first, last = exact_volume(case, u0; lmax=28), exact_volume(case, u1; lmax=28)
        for (l, n, h) in RESOLUTIONS
            cone = NullCone(l, n)
            exact = exact_J(last, cone)
            J = evolved(case, cone, exact_J(first, cone), u0, u1, h)
            @printf("  %4d %3d  %5.3f   %.1e   %.1e\n", l, n, h, largest(exact),
                    largest(J - exact))
        end
    end
end

# The linearised solution with J = 0 at scri⁺, on a sphere of radius 5, for 100 periods.
function linearised(; h=2π / 40)
    println("\nthe linearised solution, step 2π/40: the largest error of J to then over the",
            " amplitude\n  amplitude    1 period   10         100")
    cone, sphere = NullCone(6, 8), ExtractionSphere((0, 0, 0), 5.0, 6)
    for amplitude in (1e-2, 1e-3, 1e-4)
        m = LinearizedBondi(; amplitude, B2=0, C2a=1.5, C2b=4.5, B3=0, C3a=1.5, C3b=-4.5im)
        # The solution's retarded time is t − 5.
        exact(t) = [bondi_exact(m, t - 5, y == 1 ? 1e100 : 10 / (1 - y), n).J
                    for n in sphere.normals, y in cone.radial.y]
        ev = CharacteristicEvolution(cone, worldtube_source(m, sphere, 0.0, 200π, h);
                                     J=exact(0.0))
        most = Ref(0.0)
        @printf("  %.0e    ", amplitude)
        for periods in (1, 10, 100)
            evolve!(ev; until=2π * periods,
                    observer=c -> (most[] = max(most[], largest(c.fields.J - exact(c.u)))))
            @printf("  %.2e", most[] / amplitude)
        end
        println()
    end
end

# What the filter and the step do to J at the worldtube.
function boundary()
    println("\nthe bouncing hole, step 0.5: J at y = −1 less the worldtube's, and the error",
            "\n  lmax   n  filter  pinned      u     drift     error")
    for (l, n) in ((12, 10), (16, 12)),
        (filter, gauge) in ((ConeFilter(l - 2), Unpinned()), (nothing, Unpinned()),
                            (ConeFilter(l - 2), WorldtubeGauge()))
        cone = NullCone(l, n; filter)
        source = worldtube_source(BOUNCING, cone, 0.0, 400.0, 0.5)
        ev = CharacteristicEvolution(cone, source; J=exact_J(BOUNCING, 0.0, cone), gauge)
        for u in (20.0, 200.0, 400.0)
            evolve!(ev; until=u)
            b = source[ev.n]
            @printf("  %4d %3d  %-6s  %-6s  %5.0f   %.1e   %.1e\n", l, n,
                    filter !== nothing, gauge isa WorldtubeGauge, u,
                    largest(ev.state.J[:, :, 1] - b.J),
                    largest(ev.state.J - exact_J(BOUNCING, u, cone)))
        end
    end
end

function long(; l=16, n=12, h=0.5, u1=1000.0)
    for (name, case) in (("bouncing", BOUNCING), ("rotating", ROTATING),
                         ("orbiting", ORBITING))
        cone = NullCone(l, n)
        source = worldtube_source(case, cone, 0.0, u1, h)
        J = case === ROTATING ? zeros(ComplexF64, size(cone)) : exact_J(case, 0.0, cone)
        ev = CharacteristicEvolution(cone, source; J)
        println("\nthe $name hole, lmax = $l, n = $n, step $h",
                "\n       u   largest |J| since   error of J   at scri⁺")
        most = Ref(0.0)
        time = @elapsed for u in (10.0, 50.0, 100.0, 250.0, 500.0, 750.0, 990.0, 1000.0)
            most[] = 0.0
            evolve!(ev; until=u, observer=c -> (most[] = max(most[], largest(c.fields.J))))
            exact = case === ROTATING ? 0 * J : exact_J(case, ev.u, cone)
            err = ev.state.J - exact
            @printf("  %6.1f   %.2e            %.1e      %.1e\n", ev.u, most[],
                    largest(err), largest(scri(err)))
        end
        @printf("  %d steps, %.0f s with the reference\n", (ev.n - 1) ÷ 2, time)
    end
end

function noise(; l=16, n=12, h=0.5, u1=1000.0)
    println("\nnoise of 1e-13 in every worldtube field, lmax = $l, n = $n, step $h: ",
            "the largest change of J over 1e-13")
    for (name, case) in (("bouncing", BOUNCING), ("rotating", ROTATING)),
        gauge in (WorldtubeGauge(), Unpinned())
        cone = NullCone(l, n)
        clean = worldtube_source(case, cone, 0.0, u1, h)
        J = zeros(ComplexF64, size(cone))
        a = CharacteristicEvolution(cone, clean; J, gauge)
        b = CharacteristicEvolution(cone, NoisySource(clean, 1e-13); J, gauge)
        print("  ", name, gauge isa Unpinned ? ", unpinned: " : ": ")
        for u in (1.0, 10.0, 100.0, 300.0, 1000.0)
            evolve!(a; until=u)
            evolve!(b; until=u)
            @printf("  u = %.0f: %.1f", u, largest(a.state.J - b.state.J) / 1e-13)
        end
        println()
    end
end

# The matrix of J ↦ H for each l about a hole at rest, from J of one radial point at a
# time in the modes (l, 0). The equations are linear at this amplitude, and real.
function linear_operators(cone; R, M=1.0, amplitude=1e-7)
    l, n = GravitationalWaveExtraction.lmax(cone), size(cone)[3]
    points = size(cone)[1:2]
    none = zeros(ComplexF64, points)
    kw = (; R=fill(R, points), ∂uR=zeros(points), β=zeros(points), Q=none, U=none,
          W=fill(-2M / R^2, points), H=none)
    modes = [k^2 + k + 1 for k in 2:l]
    return map((1.0 + 0im, 1.0im)) do phase
        A = zeros(n, n, l - 1)
        for j in 1:n
            flm = zeros(ComplexF64, (l + 1)^2)
            flm[modes] .= amplitude * phase
            J = zeros(ComplexF64, size(cone))
            J[:, :, j] = evaluate(cone.grid, flm, 2)
            H = solve_cone(cone, J; kw...).H
            for i in 1:n
                A[i, j, :] = real.(transform(cone.grid, H[:, :, i], 2)[modes] ./
                                   (amplitude * phase))
            end
        end
        A
    end
end

# The largest eigenvalue of a step of `h`, J at the worldtube being set after it, `:linear`:
# what it is off by times `(1 − y)/2` is taken off along the ray.
function growth(operators, h)
    n = size(operators[1], 1)
    profile = (1 .- GravitationalWaveExtraction.RadialGrid(n).y) / 2
    return maximum(operators) do A
        maximum(axes(A, 3)) do k
            z = h * A[:, :, k]
            G = I + z * (I + z / 2 * (I + z / 3 * (I + z / 4)))
            G -= profile * G[1:1, :]
            maximum(abs, eigvals(G))
        end
    end
end

function largest_step(operators, R)
    stable, h = 0.0, 0.01R
    while growth(operators, h) ≤ 1 + 1e-6
        stable, h = h, 1.02h
    end
    return stable
end

# Whether noise of 1e-13 stays below 1e-8 for `steps` steps of `h` at the hole at rest.
function survives(l, n, R, h; steps=400)
    cone = NullCone(l, n)
    source = NoisySource(worldtube_source(KerrSchild(1.0), ExtractionSphere((0, 0, 0), R, l),
                                          0.0, steps * h, h), 1e-13)
    ev = CharacteristicEvolution(cone, source; J=zeros(ComplexF64, size(cone)))
    try
        evolve!(ev)
    catch e
        e isa ErrorException || rethrow()
        return false
    end
    return largest(ev.state.J) < 1e-8
end

function steplimit()
    println("\nthe largest stable step over R, from the eigenvalues, and whether a run ",
            "with 0.95 and 1.1 of it survives 400 steps\n  R/M   lmax   n   step/R")
    for (R, l, n) in [[(15.0, l, n) for l in (8, 12, 16, 20, 24) for n in (8, 12, 16, 20)];
                      [(100.0, l, n) for l in (16, 20, 24) for n in (12, 20)]]
        h = largest_step(linear_operators(NullCone(l, n); R), R)
        @printf("  %4.0f   %3d  %3d   %.3f   %s %s\n", R, l, n, h / R,
                survives(l, n, R, 0.95h), survives(l, n, R, 1.1h))
    end
end

# What the cubic ansatz for the first cone does where the exact J is another one.
function transient()
    println("\nthe cubic ansatz on the first cone: J less the exact one",
            "\n  case        u    on the cone   at scri⁺   a high Legendre coefficient of H")
    hole = Moving(translate(KerrSchild(1.0), SVector(0.0, 1.0, 0.0, 0.5)), 15.0)
    for (name, case, u0) in (("displaced", hole, 0.0), ("bouncing", BOUNCING, 7.0),
                             ("orbiting", ORBITING, 0.0)),
        n in (12, 20)
        cone = NullCone(16, n)
        ev = CharacteristicEvolution(cone,
                                     worldtube_source(case, cone, u0, u0 + 400, 0.5))
        for t in (0, 1, 10, 50, 100, 200, 400)
            evolve!(ev; until=u0 + t)
            J = ev.state.J - exact_J(case, ev.u, cone)
            H = GravitationalWaveExtraction.solved!(ev).fields.H
            # The filter removes the last one, so this is the one before it.
            coefficient = GravitationalWaveExtraction.along_rays(cone.radial.modal, H)[:, :, n - 1]
            @printf("  %-9s n = %d  %4d   %.1e   %.1e   %.1e\n", name, n, t, largest(J),
                    largest(scri(J)), largest(coefficient))
        end
    end
end

function cost()
    println("\nthe wall time of a step\n  lmax   n   a step")
    for l in (16, 20, 24), n in (12, 16, 20)
        cone = NullCone(l, n)
        ev = CharacteristicEvolution(cone, worldtube_source(BOUNCING, cone, 0.0, 20.0, 0.5))
        evolve!(ev; steps=4)
        best = minimum(@elapsed(evolve!(ev; steps=1)) for _ in 1:30)
        @printf("  %4d %3d   %.0f ms\n", l, n, 1e3best)
    end
end

const PARTS = (; accuracy, linearised, boundary, long, noise, steplimit, transient, cost)
for name in (isempty(ARGS) ? keys(PARTS) : Symbol.(ARGS))
    PARTS[name]()
    flush(stdout)
end
