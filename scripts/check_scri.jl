# The partially flat gauge and the waveform at more resolutions and for longer than the test
# suite has. `CODE.md`, "What was measured of the waveform", has the output.
#
#     julia --project=test --threads=6 scripts/check_scri.jl [PART …]
#
# The parts are `boundary`, `news`, `transient`, `linearised`, `teukolsky`, `identities`,
# `steplimit`, `long` and `cost`; without one, all of them.

using LinearAlgebra
using Printf
using SpacetimeMetrics
using StaticArrays
using GravitationalWaveExtraction
using GravitationalWaveExtraction: FlatBoundary, as_array, boundary_J, dyad_vector, grid_directions,
                       outer_data, solve_state

include("../test/helpers/scri_cases.jl")

largest(f) = maximum(abs, f)

# The transformed worldtube data against the rays, in angles that move.
function boundary()
    println("\nthe worldtube's data in moving angles against the null rays",
            "\n  case      lmax   R        ∂uR      β        Q        U        J        W        H")
    for (name, case, u) in (("flat", WAVY, 0.7), ("orbiting", ORBITING, 3.0)), l in (12, 16, 20, 24)
        sphere = tube(case, l)
        surface = coordinate_sphere(sphere)
        volume = cone_volume(case.metric, (u, n) -> surface(u, moving_angles(u, n)), u, l)
        data = at_y(volume, [-1.0, 1.0])
        b = bondi_worldtube(sample(analytic_provider(case.metric, u), sphere, u))
        ns = grid_directions(sphere.grid)
        f = FlatBoundary(sphere.grid, b, as_array(moving_angles.(u, ns)))
        (; a, b, ω, n) = f.map
        ∂n = sum(c * (moving_angles.(u + 0.01j, ns) - moving_angles.(u - 0.01j, ns))
                 for (j, c) in enumerate(STENCIL)) / 0.01
        p = [sum(dyad_vector(n) .* d) for (n, d) in zip(n, ∂n)]
        V = @. (conj(b) * p - a * conj(p)) / 2ω^2
        o = outer_data(sphere.grid, f, V)
        i = boundary(data)
        errs = largest.((f.R - data.R, o.∂uR - data.∂uR, f.β - i.β, f.Q - i.Q, f.U - V - i.U,
                         f.J - data.J[:, :, 1], o.W - i.W, o.H - i.H))
        @printf("  %-9s %3d  ", name, l)
        println(join([@sprintf("%.1e", e) for e in errs], "  "))
    end
end

const HOLES = (("flat space, wavy surface", WAVY, 0.7, 6.7),
               ("bouncing hole", BOUNCING, 5.0, 25.0), ("orbiting hole", ORBITING, 0.0, 20.0))

function news()
    for (name, case, u0, u1) in HOLES
        println("\n$name, u = $u0 … $u1, from the exact J: the largest mode to ℓ = 8",
                "\n  lmax   n   step   news     Ψ₄       Ψ₃       strain   J at scri⁺")
        volume = exact_volume(case, u0; lmax=28)
        h = case === WAVY ? 0.125 : 0.25
        for (l, n, h) in [[(l, 12, h) for l in (8, 12, 16, 20, 24)];
                          [(16, n, h) for n in (6, 8, 16)];
                          [(16, 12, k * h) for k in (1 // 2, 2, 4)]]
            result = try
                extract_exact(case, volume, u0, u1, (l, n, float(h)); lmax=8)
            catch e
                println("  $l $n $(float(h)): ", first(sprint(showerror, e), 70))
                continue
            end
            (; w, ev) = result
            @printf("  %4d %3d  %6.4f  %.1e  %.1e  %.1e  %.1e  %.1e\n", l, n, h,
                    largest(w[:news]), largest(w[:psi4]), largest(w[:psi3]), largest(w[:strain]),
                    largest(ev.state.J[:, :, end]))
        end
    end
end

# The cubic ansatz on the first cone where the exact J is another.
function transient()
    println("\nthe cubic ansatz on the first cone, lmax = 16, n = 12, step 0.5: the largest ",
            "news after\n  case           0        1        10       50       100      200      300")
    hole = Moving(translate(KerrSchild(1.0), SVector(0.0, 1.0, 0.0, 0.5)), 15.0)
    for (name, case, u0) in (("displaced", hole, 0.0), ("bouncing", BOUNCING, 7.0),
                             ("orbiting", ORBITING, 0.0))
        (; w) = extract(case.metric, tube(case, 16), u0, u0 + 340, 0.5; lmax=8)
        at(q, t) = maximum(abs, w[q][:, round(Int, t / 0.5) + 1])
        for q in (:news, :psi4)
            @printf("  %-9s %s ", name, q)
            println(join([@sprintf("%.1e", at(q, t)) for t in (0, 1, 10, 50, 100, 200, 300)], "  "))
        end
        h = w[:strain]
        @printf("  %-9s the strain changes by %.1e to 100 M, and by %.1e after\n", name,
                largest(h[:, 201] - h[:, 1]), largest(h[:, 201:end] .- h[:, 201]))
    end
end

function linearised()
    println("\nthe linearised solution: errors over the amplitude\n  constants  a      lmax  n  ",
            " step   news     strain   Ψ₄")
    regular(a) = LinearizedBondi(; amplitude=a, B2=0, C2a=1.5, C2b=4.5, B3=0, C3a=1.5,
                                 C3b=-4.5im)
    general(a) = LinearizedBondi(; amplitude=a)
    for (name, m) in (("J⁽⁰⁾ = 0", regular), ("general", general)),
        (a, l, n, h) in ((1e-2, 8, 8, 0.1), (1e-3, 8, 8, 0.1), (1e-4, 8, 8, 0.1),
                         (1e-7, 8, 8, 0.8), (1e-7, 8, 8, 0.4), (1e-7, 8, 8, 0.2),
                         (1e-7, 8, 8, 0.1), (1e-7, 8, 5, 0.1), (1e-7, 8, 6, 0.1),
                         (1e-7, 4, 6, 0.1), (1e-7, 6, 6, 0.1))
        e = linearised_errors(m(a), l, n, h)
        @printf("  %-9s  %.0e  %3d  %2d  %.2f   %.1e  %.1e  %.1e  (news %.2f)\n", name, a, l, n,
                h, e.news / a, e.strain / a, e.psi4 / a, e.largest / a)
    end
end

function teukolsky()
    println("\nthe Teukolsky wave of width 1: errors over the largest value, and other modes",
            "\n  R     a      n   step    strain   news     Ψ₄       others")
    for (R, a, n, h) in [[(R, a, 8, 0.05) for R in (10.0, 20.0, 40.0) for a in (1e-1, 1e-2, 1e-4)];
                         [(20.0, 1e-4, 8, h) for h in (0.2, 0.1, 0.025)];
                         [(20.0, 1e-4, n, 0.05) for n in (6, 12, 16)]]
        e = teukolsky_errors(; a, R, h, n)
        @printf("  %3.0f  %.0e  %2d  %.3f   %.1e  %.1e  %.1e  %.1e\n", R, a, n, h, e.strain,
                e.news, e.psi4, e.others)
    end
    println("from the cubic ansatz in the middle of the pulse: the error of the news over the ",
            "peak of the strain\n  R    from      0        R        2R       3R       4R       5R    ",
            "strain")
    m = TeukolskyWave(; amplitude=1e-4, width=1.0)
    for R in (10.0, 20.0), from in (-0.5, 0.0, 0.5)
        (; w) = teukolsky_errors(; a=1e-4, R, h=0.1, n=8, from, to=from + 5.5R)
        peak = largest(teukolsky_strain.(Ref(m), -3:0.01:3))
        d = abs.(w[:news, 2, 0] - teukolsky_strain.(Ref(m), w.t .- R, 1)) / peak
        s = abs.(w[:strain, 2, 0] - teukolsky_strain.(Ref(m), w.t .- R)) / peak
        @printf("  %3.0f  %4.1f   ", R, from)
        println(join([@sprintf("%.1e", d[round(Int, k * R / 0.1) + 1]) for k in 0:5], "  "),
                "  ", @sprintf("%.1e", s[end]))
    end
end

function identities()
    println("\na strong wave on a flat worldtube, a = 0.3, |J₁| to 3, lmax = 12, step 0.025: ",
            "the largest residual\n   k   n   news     Ψ₃       Ψ₂       Ψ₁       Ψ₀       Im Ψ₂")
    names = (:news, :psi3, :psi2, :psi1, :psi0, :imaginary)
    for k in (6, 8), n in (12, 16, 20, 24)
        w = pulse_waveform(12, n, 0.025, 0.3; k)
        b = bianchi_residuals(w; lmax=8)
        @printf("  %2d  %2d   ", k, n)
        println(join([@sprintf("%.1e", maximum(b[q].residual)) for q in names], "  "))
        n == 24 && println("  the terms ",
                           join([@sprintf("%.1e", maximum(b[q].size)) for q in names], "  "))
    end
    # In flat space Ψ₀ = 0, so that J⁽³⁾ is ⅛ J̄⁽¹⁾J⁽¹⁾². Moxon et al. (2020), Eq. (93a), print ¼.
    println("Ψ₀ of flat space on the wavy surface, on the first cone, and with the printed 1/4",
            "\n  lmax   n   |J₁|     Ψ₀       printed")
    volume = exact_volume(WAVY, 0.7; lmax=28)
    for (l, n) in ((12, 12), (16, 12), (20, 12), (24, 12))
        cone = NullCone(l, n)
        flat = flatten_scri(cone, exact_J(volume, cone))
        ev = CharacteristicEvolution(cone, worldtube_source(WAVY, cone, 0.7, 1.7, 0.5);
                                     J=flat.J, gauge=PartiallyFlatGauge(flat.directions))
        cut = GravitationalWaveExtraction.ScriCut(cone, GravitationalWaveExtraction.solved!(ev))
        J1 = conj(cut.strain)                   # ů is still constant
        low(f) = largest(transform(cone.grid, f, 2)[1:81])
        @printf("  %4d  %2d   %.1e  %.1e  %.1e\n", l, n, largest(J1), low(cut.psi0),
                low(cut.psi0 + 3 / 16 * J1 .* abs2.(J1)))
    end
end

# The step's matrix on one ℓ about a hole at rest: `J` at the radial points and the map.
function linear_operator(cone, b, l; ε=1e-5)
    n = length(cone.radial)
    (; grid) = cone
    gauge = PartiallyFlatGauge()
    function harmonic(s)
        f = zeros(ComplexF64, (GravitationalWaveExtraction.lmax(cone) + 1)^2)
        f[l^2 + l + 1] = 1
        return evaluate(grid, f, s)
    end
    Y1, Y2 = harmonic(1), harmonic(2)
    ns = grid_directions(grid)
    q = dyad_vector.(ns)
    coefficient(f, s) = real(transform(grid, f, s)[l^2 + l + 1])
    function state(x)
        moved = [ns[i] + x[n + 1] * real.(Y1[i] * conj.(q[i])) for i in CartesianIndices(ns)]
        return (; J=stack(i -> x[i] * Y2, 1:n), directions=as_array(moved),
                time=zeros(size(b.R)))
    end
    function rate(x)
        c = solve_state(cone, gauge, b, state(x))
        d = c.∂extra.directions
        V = [sum(q[i] .* d[i, 1:3]) for i in CartesianIndices(ns)]
        return [[coefficient(c.fields.H[:, :, i], 2) for i in 1:n]; coefficient(V, 1)]
    end
    pinned(x) = coefficient(boundary_J(gauge, cone, b, Base.tail(state(x))), 2)
    unit(k) = [i == k ? ε : 0.0 for i in 1:(n + 1)]
    A = stack(k -> (rate(unit(k)) - rate(-unit(k))) / 2ε, 1:(n + 1))
    return A, (pinned(unit(n + 1)) - pinned(-unit(n + 1))) / 2ε
end
function largest_stable(A, c)
    n = size(A, 1) - 1
    P = Matrix{Float64}(I, size(A))         # the reset, `:linear`
    profile = (1 .- GravitationalWaveExtraction.RadialGrid(n).y) / 2
    P[1:n, 1] -= profile
    P[1:n, end] += c * profile
    radius(h) = maximum(abs, eigvals(P * (I + h * A * (I + h * A / 2 * (I + h * A / 3 * (I + h * A / 4))))))
    h = 0.0
    # The map's own mode is neutral, but for rounding.
    while radius(h + 0.005) < 1 + 1e-5
        h += 0.005
        h > 1 && break
    end
    return h
end

function steplimit()
    println("\nthe largest stable step over R, about a hole at rest\n  R/M   lmax   n = 8   12     16")
    for R in (15.0, 100.0), l in (12, 16, 20, 24)
        sphere = ExtractionSphere((0, 0, 0), R, l)
        b = bondi_worldtube(sample(analytic_provider(KerrSchild(1.0), 0.0), sphere, 0.0))
        hs = map((8, 12, 16)) do n
            cone = NullCone(l, n)
            minimum(k -> largest_stable((A -> (R * A[1], A[2]))(linear_operator(cone, b, k))...),
                    (2, l ÷ 2, l - 4, l - 3, l - 2))
        end
        @printf("  %4.0f   %3d    %.3f  %.3f  %.3f\n", R, l, hs...)
    end
end

function long()
    println("\nto 1000 M at R = 15 M, lmax = 12, n = 10, step 0.5, from the exact J: the largest ",
            "news, change of the strain, and error of Ψ₂'s (0, 0) mode")
    for (name, case) in (("bouncing", BOUNCING), ("orbiting", ORBITING), ("rotating", ROTATING))
        volume = exact_volume(case, 0.0; lmax=20)
        (; w, ev) = extract_exact(case, volume, 0.0, 1000.0, (12, 10, 0.5); lmax=8)
        ψ2 = w[:psi2, 0, 0]
        for (a, b) in ((0, 100), (450, 550), (890, 990))
            k = findall(t -> a ≤ t ≤ b, w.t)
            @printf("  %-9s %3d … %3d   %.1e   %.1e   %.1e\n", name, a, b, largest(w[:news][:, k]),
                    largest(w[:strain][:, k] .- w[:strain][:, 1]), largest(ψ2[k] .- ψ2[1]))
        end
        @printf("  the map's length is off by %.1e, and ů runs from %.2f to %.2f\n",
                largest(sqrt.(sum(abs2, ev.state.directions; dims=3)) .- 1),
                extrema(ev.state.time)...)
    end
end

function cost()
    println("\nthe wall time of a step and of its cut at scri⁺\n  lmax   n   step     cut")
    for l in (16, 20, 24), n in (12, 16, 20)
        cone = NullCone(l, n)
        ev = CharacteristicEvolution(cone, worldtube_source(BOUNCING, cone, 0.0, 20.0, 0.5);
                                     gauge=PartiallyFlatGauge())
        o = ScriObserver(ev; step=0.5)
        evolve!(ev; steps=8, observer=o)
        step = minimum(@elapsed(evolve!(ev; steps=1)) for _ in 1:20)
        cut = minimum(@elapsed(GravitationalWaveExtraction.ScriCut(cone, ev.solved)) for _ in 1:20)
        rows = minimum(@elapsed(evolve!(ev; steps=1, observer=o)) for _ in 1:4)
        @printf("  %4d %3d   %.0f ms    %.1f ms   (with a row %.0f ms)\n", l, n, 1e3step, 1e3cut,
                1e3rows)
    end
end

const PARTS = (; boundary, news, transient, linearised, teukolsky, identities, steplimit, long,
               cost)
for name in (isempty(ARGS) ? keys(PARTS) : Symbol.(ARGS))
    PARTS[name]()
    flush(stdout)
end
