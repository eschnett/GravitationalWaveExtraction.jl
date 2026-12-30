# The partially flat gauge, the waveform at scri⁺ and its file. The references are the null
# rays of a worldtube with other angles, exact solutions whose waveform is known, the Riemann
# tensor, and the identities among the outputs.

using HDF5
using LinearAlgebra
using SpacetimeMetrics
using StaticArrays
using Test
using TreeWaveExtract
using TreeWaveExtract: FlatBoundary, ScriCut, ScriSeries, SpinHarmonics, as_array, dyad_vector,
                       grid_directions, interpolate_modes, lagrange, mode_matrix, next_row!,
                       outer_data

include("helpers/scri_cases.jl")
isdefined(@__MODULE__, :OpaqueMetric) || include("helpers/opaque.jl")

# The exact cone of the orbiting hole, which three testsets start from.
const ORBITING_START = exact_volume(ORBITING, 0.0; lmax=12)

largest(f) = maximum(abs, f)
falls(errs, factor, floor) =
    all(errs[i + 1] < max(errs[i] / factor, floor) for i in 1:(length(errs) - 1))

@testset "Modes of every spin are evaluated at any point of the sphere" begin
    # Guards the recurrence and its signs against the harmonics' own formula, and the points
    # where φ is undefined or θ small.
    l = 14
    ns = [normalize(SVector(sin(3i + j), cos(i * j + 1), sin(i - 2j))) for i in 1:6, j in 1:5]
    ns[1], ns[2] = normalize(SVector(1e-9, -2e-9, 1)), normalize(SVector(1e-5, 1e-6, -1))
    ns[3], ns[4] = SVector(0.0, 0, 1), SVector(0.0, 0, -1)
    θ, φ = [atan(hypot(n[1], n[2]), n[3]) for n in vec(ns)], [atan(n[2], n[1]) for n in vec(ns)]
    for s in -2:2
        f = ComplexF64[j ≥ abs(s) ? cis(7.0j + m^2) : 0 for j in 0:l for m in (-j):j]
        v, w = interpolate_modes(SpinHarmonics(s, l), (f, 2f), ns)
        @test largest(vec(v) - mode_matrix(s, l, θ, φ) * f) < 1e-12
        @test w == 2v
    end
    @test_throws ArgumentError interpolate_modes(SpinHarmonics(0, 2), (zeros(ComplexF64, 4),), ns)
end

@testset "The worldtube's data in other angles are those of the null rays in them" begin
    # Guards every term of the gauge transformation, with angles that move and nothing that
    # vanishes. The rays start from the same surface with its points called by the new angles;
    # they know neither the transformation nor a field equation.
    u = 0.7
    errs = map((10, 14, 18)) do l
        sphere = tube(WAVY, l)
        surface = coordinate_sphere(sphere)
        data = at_y(cone_volume(WAVY.metric, (u, n) -> surface(u, moving_angles(u, n)), u, l),
                    [-1.0, 1.0])
        b = bondi_worldtube(sample(analytic_provider(WAVY.metric, u), sphere, u))
        ns = grid_directions(sphere.grid)
        f = FlatBoundary(sphere.grid, b, as_array(moving_angles.(u, ns)))
        (; a, b, ω, n) = f.map
        ∂n = sum(c * (moving_angles.(u + 0.01j, ns) - moving_angles.(u - 0.01j, ns))
                 for (j, c) in enumerate(STENCIL)) / 0.01
        p = [sum(dyad_vector(n) .* d) for (n, d) in zip(n, ∂n)]
        V = @. (conj(b) * p - a * conj(p)) / 2ω^2
        o = outer_data(sphere.grid, f, V)
        @test largest(f.J) > 0.1 && largest(V) > 0.01
        inner = boundary(data)
        [largest(f.R - data.R), largest(o.∂uR - data.∂uR), largest(f.β - inner.β),
         largest(f.Q - inner.Q), largest(f.U - V - inner.U), largest(o.W - inner.W),
         largest(o.H - inner.H), largest(f.J - data.J[:, :, 1])]
    end
    @info "R, ∂uR, β, Q, U, W, H, J against the rays" errs
    for k in 1:8
        @test falls(getindex.(errs, k), 10, 1e-12)
    end
    @test maximum(errs[3]) < 2e-6
end

@testset "A first cone is brought to angles in which J vanishes at scri⁺" begin
    # Guards the Newton iteration, down to what the grid cannot hold.
    J = map(l -> (cone = NullCone(l, 6);
                  flatten_scri(cone, exact_J(ORBITING_START, cone))), (6, 10))
    @test J[1].residual < 1e-6 && J[2].residual < J[1].residual / 100
    @test largest(J[2].J[:, :, end]) == J[2].residual
    # The default needs no transformation, and one that does is not taken without it.
    cone = NullCone(10, 6)
    source = worldtube_source(ORBITING, cone, 0.0, 1.0, 0.5)
    @test_throws "flatten_scri" CharacteristicEvolution(cone, source;
                                                        J=exact_J(ORBITING_START, cone),
                                                        gauge=PartiallyFlatGauge())
end

@testset "Moving coordinates make no news: $name" for (name, case, volume, u0, u1, table) in [
    ("flat space on a wavy surface", WAVY, () -> exact_volume(WAVY, 0.7; lmax=16), 0.7, 3.7,
     (; angular=[(l, 8, 0.25) for l in (8, 12, 16)], steps=[], floor=3e-3)),
    ("the bouncing hole", BOUNCING, () -> exact_volume(BOUNCING, 5.0; lmax=12), 5.0, 17.0,
     (; angular=[(l, 8, 0.25) for l in (6, 8, 10)], steps=[], floor=2e-5)),
    ("the orbiting hole", ORBITING, () -> ORBITING_START, 0.0, 12.0,
     (; angular=[(l, 8, 0.25) for l in (6, 8, 10)],
      steps=[(10, 8, h) for h in (2.0, 1.0, 0.5)], floor=1e-7))]
    # Guards the gauge: any term of it that is wrong is a wave where there is none. From the
    # exact J on the first cone, so that no transient hides it.
    first = volume()
    run(r) = extract_exact(case, first, u0, u1, r).w
    ws = run.(table.angular)
    errs = map(q -> [largest(w[q]) for w in ws], (:news, :psi4, :psi3))
    @info "$name: news, Ψ₄, Ψ₃" errs
    for e in errs
        @test falls(e, 2.5, 0.0)
    end
    @test errs[1][3] < table.floor
    # What does not vanish: a constant strain, a supertranslation, and the moving mass.
    @test largest(ws[3][:strain]) > 1e-2
    if !isempty(table.steps)
        steps = [largest(run(r)[:news]) for r in table.steps]
        @info "the news at steps of 2, 1, 1/2" steps
        @test falls(steps, 12, 0.0)
    end
    # Without curvature Ψ₀ = 0 says that J⁽³⁾ is ⅛ J̄⁽¹⁾J⁽¹⁾²: the ¼ of the paper gives 1.9.
    case === WAVY && @test largest(ws[3][:psi0][1:81, :]) < 1e-2
    case === WAVY || @test ws[3][:psi2, 0, 0] ≈ fill(-√(4π), length(ws[3])) rtol = 1e-3
end

@testset "The Weyl scalars of a single hole are of type D in any frame" begin
    # Guards the rotation of the tetrad to the cuts of constant inertial time, X² above all,
    # whose coefficient the papers misprint: with it Ψ₀Ψ₂ would be off ⅔Ψ₁² by ¾X²Ψ₂². In
    # the hole's own frame Ψ₂ is alone.
    errs = map((0.5, 0.25)) do h
        (; w, ev) = extract_exact(ORBITING, ORBITING_START, 0.0, 12.0, (10, 8, h))
        (; grid) = ev.cone
        k = findfirst(==(5.0), w.t)
        ψ0, ψ1, ψ2 = [evaluate(grid, w[q][:, k], s) for (q, s) in
                      ((:psi0, 2), (:psi1, 1), (:psi2, 0))]
        X = TreeWaveExtract.eth(grid, ev.state.time, 0)
        @test largest(@. 3 / 4 * X^2 * ψ2^2) > 0.04
        largest(@. ψ0 * ψ2 - 2 / 3 * ψ1^2)
    end
    @info "Ψ₀Ψ₂ − ⅔Ψ₁² at steps of 1/2 and 1/4" errs
    @test errs[1] > 10errs[2] && errs[2] < 5e-3
end

@testset "A rotation, a gauge wave and a hole at rest make nothing" begin
    # Guards the inertial time, whose rate alone sees the gauge wave, the map, which alone
    # sees the rotation, and the sign and factor of Ψ₂.
    run(m, u0, u1, h=0.25) =
        extract(m, ExtractionSphere((0, 0, 0), 10.0, 6), u0, u1, h; n=8, lmax=4)
    for (m, u0, u1) in ((KerrSchild(1.0), 0.0, 10.0),
                        (gauge_wave(; mass=1.0, u0=15.0, k=4.0), 10.0, 30.0))
        (; w, ev) = run(m, u0, u1)
        for q in (:strain, :news, :psi4, :psi3)
            @test largest(w[q]) < 1e-11
        end
        @test largest(w[:psi1]) < 1e-9 && largest(w[:psi0]) < 1e-6
        @test largest(w[:psi2, 0, 0] .+ √(4π)) < 1e-10
        m isa KerrSchild && @test all(≈(10.0), ev.state.time)
    end
    # The rotation is exact but for the step.
    coarse, fine = run(rotating(), 0.0, 10.0).w, run(rotating(), 0.0, 10.0, 0.125).w
    @test largest(fine[:psi2, 0, 0] .+ √(4π)) < 1e-10
    for q in (:strain, :news, :psi4, :psi3, :psi1, :psi0)
        @test largest(coarse[q]) > 12largest(fine[q])
    end
    @test largest(fine[:news]) < 1e-8
end

@testset "The linearised solution has its news, strain and Ψ₄" begin
    # Guards the factors and signs of the outputs and that the constants of the gauge, B and
    # C_a, drop out of them. The first solution has J = 0 at scri⁺, the second neither that
    # nor β = 0.
    solutions = (a -> LinearizedBondi(; amplitude=a, B2=0, C2a=1.5, C2b=4.5, B3=0, C3a=1.5,
                                      C3b=-4.5im), a -> LinearizedBondi(; amplitude=a))
    for (k, m) in enumerate(solutions)
        ab = map(a -> linearised_errors(m(a), 8, 6, 0.1), (1e-2, 1e-3))
        size = ab[1].largest / 1e-2
        for q in (:news, :strain, :psi4)
            @test ab[1][q] / ab[2][q] ≈ 100 rtol = 0.15         # of second order
        end
        @info "over a²" k size ab[1].news / 1e-4 ab[1].strain / 1e-4 ab[1].psi4 / 1e-4
    end
    small = solutions[1](1e-7)
    err(l, n, h) = linearised_errors(small, l, n, h).news / 1e-7
    steps = [err(6, 6, h) for h in (0.8, 0.4, 0.2)]
    radial = [err(6, n, 0.1) for n in (4, 5, 6)]
    angular = [err(l, 6, 0.1) for l in (4, 6, 8)]
    @info "the news' error over the amplitude" steps radial angular
    @test all(12 .< steps[1:2] ./ steps[2:3] .< 40)
    @test falls(radial, 5, 1e-6) && falls(angular, 5, 1e-6)
    @test radial[3] < 1e-6
end

@testset "The Teukolsky wave has its strain from two worldtube radii" begin
    # Guards the whole way from a metric to a waveform. What is left is the step's error and
    # the wave's own second order, which alone has other modes than (2, 0).
    for R in (10.0, 20.0)
        big, small = [teukolsky_errors(; a, R, h=0.1, n=8) for a in (1e-1, 1e-2)]
        fine = teukolsky_errors(; a=1e-4, R, h=0.05, n=8)
        @info "strain, news, Ψ₄, other modes" R Tuple(big)[1:4] Tuple(small)[1:4] Tuple(fine)[1:4]
        @test big.others / small.others ≈ 10 rtol = 0.1
        @test fine.strain < 2e-6 && fine.news < 2e-6 && fine.psi4 < 2e-5
        coarse = teukolsky_errors(; a=1e-4, R, h=0.1, n=8)
        @test 10 < coarse.strain / fine.strain < 25
    end
end

@testset "Ψ₄ at finite radius approaches that at scri⁺ as 1/R" begin
    # Guards the two halves of the package against each other: sign, factor and phase.
    m = TeukolskyWave(; amplitude=1e-4, width=1.0)
    (; w) = teukolsky_errors(; a=1e-4, R=10.0, h=0.05, n=8, to=2.0)
    k = findall(t -> -1 ≤ t - 10 ≤ 1, w.t)
    scri = w[:psi4, 2, 0][k]
    errs = map((20.0, 40.0, 80.0)) do R
        sphere = ExtractionSphere((0, 0, 0), R, 8)
        finite = map(w.t[k]) do t
            u = t - 10                                  # both clocks are t − r
            provider = analytic_provider(OpaqueMetric(m), R + u; order=2)
            psi4_modes(sample(provider, sphere, R + u)).modes[7]
        end
        largest(finite - scri) / largest(scri)
    end
    @info "R Ψ₄ at R = 20, 40, 80 against scri⁺" errs
    @test errs[1] / errs[2] ≈ 2 rtol = 0.2
    @test errs[2] / errs[3] ≈ 2 rtol = 0.2
end

@testset "The Weyl scalars are the Riemann tensor's: $name" for (name, metric, R, u0, u1, h, u,
                                                              scale, tol) in [
    ("a moving, displaced hole", boost(translate(KerrSchild(1e-4), SVector(0, 1.0, 0.3, 0.5)),
                                       SVector(0.2, 0.1, -0.15)),
     15.0, 0.0, 3.0, 0.25, -14.0, 1e-4, (3e-1, 1e-2, 1e-3, 5e-4, 5e-4)),
    ("the Teukolsky wave", TeukolskyWave(; amplitude=1e-4, width=1.0), 10.0, 4.0, 12.0, 0.05,
     0.8, 1e-4, (3e-3, 1e-3, 1e-3, 1e-3, 1e-3))]
    # Guards the tetrad, sign and factor of each, Ψ₁ and Ψ₀ above all, which no other exact
    # solution here has. To first order in the curvature the tetrad of scri⁺ is flat space's.
    l = 10
    sphere = ExtractionSphere((0, 0, 0), R, l)
    J = metric isa TeukolskyWave ? nothing :
        exact_J(exact_volume(Moving(metric, R), u0; lmax=14), NullCone(l, 8))
    (; w) = extract(metric, sphere, u0, u1, h; J, flatten=J !== nothing, n=8)
    k = findfirst(t -> abs(t - R - u) < 1e-9, w.t)
    ns = sphere.normals[2:3:end, 1:5:end]
    opaque = OpaqueMetric(metric)
    at(r) = map(ns) do n
        x = SVector(u + r, (r * n)...)
        flat_weyl(RiemannTensor(opaque, x), SpacetimeMetrics.metric(opaque, x), n)
    end
    a, b = at(500.0), at(1000.0)
    for (i, (q, s)) in enumerate((:psi0 => 2, :psi1 => 1, :psi2 => 0, :psi3 => -1, :psi4 => -2))
        # Without the term in 1/r.
        exact = @. 2 * 1000.0^(6 - i) * getindex(b, i) - 500.0^(6 - i) * getindex(a, i)
        ours = evaluate(sphere.grid, w[q][:, k], s)[2:3:end, 1:5:end]
        @info "$name, $q" largest(exact) / scale largest(ours - exact) / scale
        @test largest(ours - exact) < tol[i] * scale
        i in (1, 2, 3) && @test largest(exact) > 20tol[i] * scale
    end
end

@testset "The Bianchi identities hold on a strong wave and converge" begin
    # Guards the nonlinear terms of the news and the Weyl scalars, with |J₁| of order one: a
    # wave on a flat worldtube, exact until it comes back there.
    ns = (16, 20, 24)
    bs = [bianchi_residuals(pulse_waveform(12, n, 0.05, 0.3); lmax=8) for n in ns]
    for q in (:psi2, :psi1, :psi0)
        errs = [maximum(b[q].residual) for b in bs]
        @info "$q at n = $ns" errs maximum(bs[3][q].size)
        @test falls(errs, 4, 0.0)
        @test errs[3] < (psi2=1e-3, psi1=1e-4, psi0=2e-3)[q] * maximum(bs[3][q].size)
    end
    for q in (:strain, :news, :psi3, :imaginary)
        @test maximum(bs[3][q].residual) < 1e-5 * maximum(bs[3][q].size)
    end
    w = pulse_waveform(6, 6, 0.1, 0.1)
    @test_throws ArgumentError bianchi_residuals(ScriWaveform(w.t .^ 2, w.lmax, w.modes))
end

@testset "Rows of uniform inertial time are interpolated at each angle by itself" begin
    # Guards the window, its first and last rows and the derivative, on cuts whose time is
    # another function of the angles at each cone. Polynomials of degree 5 are exact.
    @test sum(lagrange((0.0, 1.0, 3.0), 2.0)[1] .* (0, 1, 9)) ≈ 4
    @test sum(lagrange((0.0, 1.0, 3.0), 2.0)[2] .* (0, 1, 9)) ≈ 4
    p(t) = 1 + t - t^3 / 20 + t^5 / 300
    dp(t) = 1 - 3t^2 / 20 + t^4 / 60
    s = ScriSeries(0.0, 0.5)
    rows = []
    for k in 0:12
        time = [k == 0 ? 0.0 : k * (0.4 + 0.03i + 0.01j) for i in 1:3, j in 1:2]
        z = zeros(ComplexF64, 3, 2)
        push!(s, ScriCut(time, z, p.(time), p.(time), z, z, z, z))
        while (row = next_row!(s)) !== nothing
            push!(rows, row)
        end
    end
    @test first.(rows) == 0.5 .* (0:(length(rows) - 1))
    # Three cones after the last row at the slowest angle, and not three after a next one.
    @test 10 * 0.44 < rows[end][1] + 0.5 && rows[end][1] < 10 * 0.44
    for (t, row) in rows
        @test all(≈(p(t)), row.news) && all(≈(-dp(t)), row.psi4)
    end
    @test length(s.cuts) < 9
end

file_modes(m, sphere, t) = worldtube_modes(sample(analytic_provider(m, t), sphere, t))
function write_rows(path, m, sphere, times; restart=nothing)
    open_worldtube(path, sphere; restart) do f
        foreach(t -> push!(f, file_modes(m, sphere, t)), times)
    end
end
same_waveform(a, b) = a.t == b.t && all(a[q] == b[q] for q in keys(SCRI_QUANTITIES))

@testset "The waveform of a growing worldtube file is the uninterrupted one, to the bit" begin
    # Guards the checkpoint of what the rows wait for, and rows that are lost or come twice.
    mktempdir() do dir
        whole, growing, out, again = joinpath.(dir, ("whole.h5", "growing.h5", "out.h5",
                                                     "again.h5"))
        m, sphere = BOUNCING.metric, tube(BOUNCING, 6)
        times = 0:0.25:8
        write_rows(whole, m, sphere, times)
        options = (; nradial=6, output_lmax=4)
        done = extract_waveform(whole, out; options...)
        w = read_waveform(out)
        @test done.u == 8 && done.steps == 16 && done.rows == length(w) ≥ 11
        @test w.t == 0.5 .* (0:(length(w) - 1)) && w.lmax == 4

        # In between a crash after rows that the checkpoint does not know.
        write_rows(growing, m, sphere, times[1:12])
        extract_waveform(growing, again; options...)
        cp(again * ".checkpoint", joinpath(dir, "old"))
        write_rows(growing, m, sphere, times[13:25]; restart=times[13])
        extract_waveform(growing, again; options..., checkpoint_steps=2)
        @test 8 < length(read_waveform(again)) < length(w)
        mv(joinpath(dir, "old"), again * ".checkpoint"; force=true)
        extract_waveform(growing, again; options...)
        write_rows(growing, m, sphere, times[26:33]; restart=times[26])
        @test extract_waveform(growing, again; options...).rows == length(w)
        @test same_waveform(read_waveform(again), w)
        @test extract_waveform(growing, again; options...).steps == 0
        @test same_waveform(read_waveform(again), w)

        # What it does not continue.
        @test_throws "nradial" extract_waveform(growing, again; options..., nradial=8)
        rm(again * ".checkpoint")
        @test_throws "no checkpoint" extract_waveform(growing, again; options...)
        mv(again, again * ".moved")
        @test extract_waveform(growing, again; options..., stride=2, cadence=0.25).steps == 8
        v = read_waveform(again)
        @test v.t[2] == 0.25
        # The coarser steps are the same waveform but for their error.
        @test largest(v[:psi2][:, 1:2:9] - w[:psi2][:, 1:5]) < 1e-2
    end
end

@testset "A waveform file returns what was written, and a restart cuts its rows" begin
    # Guards the layout that readers without this package rely on.
    mktempdir() do dir
        path = joinpath(dir, "w.h5")
        row(k) = map(s -> ComplexF64[k * s + im * j / 3 for j in 1:9], SCRI_QUANTITIES)
        file = open_waveform(path; lmax=2, attributes=(; worldtube_radius=50.0))
        for k in 1:5
            push!(file, k / 10, row(k))
        end
        @test_throws ArgumentError push!(file, 0.5, row(6))
        @test_throws ArgumentError push!(file, 0.6, map(f -> f[1:4], row(6)))
        close(file)
        w = read_waveform(path)
        @test w.t == (1:5) ./ 10 && w[:psi1] == stack(k -> row(k).psi1, 1:5)
        @test w[:strain, 1, -1] == [row(k).strain[2] for k in 1:5]
        h5open(path) do h5
            @test read(attributes(h5)["worldtube_radius"]) == 50
            @test h5["news"][:, 2] == [0.2; reinterpret(Float64, row(2).news)]
            @test all(k -> haskey(attributes(h5), String(k)), keys(SCRI_QUANTITIES))
        end
        @test_throws ArgumentError open_waveform(path; lmax=2)
        @test_throws ArgumentError open_waveform(path; lmax=3, restart=0.2)
        file = open_waveform(path; lmax=2, restart=0.3)
        push!(file, 0.35, row(9))
        close(file)
        @test read_waveform(path).t == [0.1, 0.2, 0.35]
        @test_throws ArgumentError read_waveform(joinpath(dir, "none.h5"))
    end
end

@testset "The script finds the differences from a file in SpECTRE's layout" begin
    # Guards the names and the columns. SpECTRE's own files have not been seen.
    include("../scripts/compare_spectre.jl")
    mktempdir() do dir
        ours, theirs = joinpath(dir, "ours.h5"), joinpath(dir, "theirs.h5")
        f(t, l, m, s) = l ≥ abs(s) ? cis(0.3t + l) / (l + abs(m - 1) + 1) : 0.0im
        modes(t, l) = map(s -> ComplexF64[f(t, l, m, s) for l in 0:l for m in (-l):l],
                          SCRI_QUANTITIES)
        file = open_waveform(ours; lmax=4)
        foreach(t -> push!(file, t, modes(t, 4)), 0:0.25:10)
        close(file)
        h5open(theirs, "w") do h5
            legend = ["time"; [p * " Y_$l,$m" for l in 0:3 for m in (-l):l
                               for p in ("Real", "Imag")]]
            for (name, theirname) in pairs(SPECTRE_NAMES)
                t = 0:0.4:12
                rows = stack(t -> (x = modes(t, 3)[name]; name === :psi1 && (x[7] += 1e-3);
                                   [t; reinterpret(Float64, x)]), t)
                h5["SpectreR0100.cce/$theirname"] = rows
                attributes(h5["SpectreR0100.cce/$theirname"])["Legend"] = legend
            end
        end
        r = compare_spectre(theirs, ours, 100; skip=1)
        @test r.strain.times == (1.2, 10.0) && r.strain.modes[1][3] < 1e-7
        @test r.psi1.modes[1][1:2] == (2, 0)
        @test r.psi1.modes[1][3] ≈ 1e-3 rtol = 1e-3
    end
end
