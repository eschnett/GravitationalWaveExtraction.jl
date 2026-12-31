# The worldtube files for SpECTRE: its points, the values at them, the format as
# `CODE.md`, "SpECTRE's worldtube file", has it, and the scripts around SpECTRE's run.

using AbstractSphericalHarmonics
using HDF5
using LinearAlgebra
using Random
using SpacetimeMetrics
using StaticArrays
using Test
using GravitationalWaveExtraction
using GravitationalWaveExtraction: evaluate, gauss_legendre, mode_matrix, radius_in_name,
                       spectre_angles

# The scripts define their functions and run only when they are the program.
module Scripts
include("../scripts/compare_strain.jl")
include("../scripts/check_spectre_points.jl")
end

const SPECTRE_HOLE = boost(KerrSchild(1.0, 0.5), SVector(0.3, 0.1, -0.2))
spectre_modes(m, sphere, t) = worldtube_modes(sample(analytic_provider(m, t), sphere, t))
# A dataset with its columns first, and one row of it without the time.
read_dat(path, name) = h5open(h5 -> read(h5[name]), path)

# What each dataset should hold, straight from SpECTRE's names.
const EXPECTED_DATASETS = let d = Dict{String,Function}()
    for (i, x) in enumerate("xyz"), (j, y) in enumerate("xyz")
        i ≤ j || continue
        d["g$x$y.dat"] = v -> v.g[i + 1, j + 1]
        d["Drg$x$y.dat"] = v -> v.∂rg[i + 1, j + 1]
        d["Dtg$x$y.dat"] = v -> v.∂tg[i + 1, j + 1]
    end
    for (i, x) in enumerate("xyz")
        d["Shift$x.dat"] = v -> v.β[i]
        d["DrShift$x.dat"] = v -> v.∂rβ[i]
        d["DtShift$x.dat"] = v -> v.∂tβ[i]
    end
    d["Lapse.dat"], d["DrLapse.dat"], d["DtLapse.dat"] = v -> v.α, v -> v.∂rα, v -> v.∂tα
    d
end

@testset "The Gauss–Legendre nodes and weights are the known ones" begin
    # Guards SpECTRE's points at their root. The closed forms, then exactness for
    # every polynomial a rule has to integrate, then SpECTRE's own table of angles.
    x, w = gauss_legendre(1)
    @test x == [0] && w ≈ [2]
    x, w = gauss_legendre(3)
    @test x ≈ [-√(3 / 5), 0, √(3 / 5)] && w ≈ [5, 8, 5] / 9
    x, w = gauss_legendre(5)
    a, b = √(5 - 2√(10 / 7)) / 3, √(5 + 2√(10 / 7)) / 3
    @test x ≈ [-b, -a, 0, a, b]
    @test w ≈ [322 - 13√70, 322 + 13√70, 512, 322 + 13√70, 322 - 13√70] / 900
    for n in (5, 6, 21, 33)
        x, w = gauss_legendre(n)
        @test issorted(x) && x == -reverse(x)
        @test all(abs(dot(w, x .^ k) - (iseven(k) ? 2 / (k + 1) : 0)) < 1e-14
                  for k in 0:(2n - 1))
    end
    # tests/Unit/NumericalAlgorithms/SphericalHarmonics/Test_Spherepack.cpp, l_max = 4, 5.
    θ4 = [4.366349492255221509e-01, 1.002176803643121561e+00, 1.570796326794896558e+00,
          2.139415849946671777e+00, 2.704957704364271187e+00]
    θ5 = [3.696066519448289456e-01, 8.483666264874876184e-01, 1.329852612388110256e+00,
          1.811740041201682860e+00, 2.293226027102305498e+00, 2.771986001644964226e+00]
    @test maximum(abs, spectre_angles(4)[1][1:9:end] - θ4) < 1e-15
    @test maximum(abs, spectre_angles(5)[1][1:11:end] - θ5) < 1e-15
end

@testset "SpECTRE's points have φ first, from the north pole and φ = 0" begin
    # Guards the order of a row. SpECTRE's tutorial states the opposite one, θ first,
    # and SpECTRE cannot notice a file that has it.
    sphere = ExtractionSphere((1.0, 2.0, 3.0), 10.0, 5)
    θ, φ = spectre_angles(5)
    @test length(θ) == 6 * 11
    @test allequal(θ[1:11]) && allunique(θ[1:11:end]) && issorted(θ)
    @test φ[1:11] ≈ 2π * (0:10) / 11 && φ[1] == 0
    points = spectre_points(sphere)
    @test length(points) == 66
    @test all(p -> norm(p - sphere.center) ≈ 10, points)
    @test points[1] ≈ sphere.center + 10 * SVector(sin(θ[1]), 0, cos(θ[1]))
    # A quarter of the way round, on the first ring, is towards +y.
    @test points[3][2] > 2 && points[1][3] > 12
    @test length(spectre_points(sphere; lmax=8)) == 9 * 17
end

@testset "The evaluation at points is `evaluate` on the package's grid, spin $s" for s in -2:2
    # Guards the matrix of harmonics, its mode index and its spin weight against the
    # transforms everything else uses.
    grid = EquiangularGrid(12)
    rng = Xoshiro(s + 10)
    flm = zeros(ComplexF64, ash_nmodes(grid))
    for l in abs(s):12, m in (-l):l
        flm[ash_mode_index(grid, s, l, m)] = randn(rng, ComplexF64)
    end
    f = evaluate(grid, flm, s)
    angles = [ash_point_coord(grid, ij) for ij in vec(CartesianIndices(f))]
    A = mode_matrix(s, 12, first.(angles), last.(angles))
    err = maximum(abs, A * flm - vec(f)) / maximum(abs, f)
    @info "evaluation at points" s err
    @test err < 1e-13
end

@testset "The file has the datasets, shapes, legends and types SpECTRE reads" begin
    # Guards the format: SpECTRE stops on a missing dataset, a legend in UTF-8, one of
    # fixed length or of the wrong count, and takes LMax from the number of columns.
    mktempdir() do dir
        sphere = ExtractionSphere((0.0, 0.0, 0.0), 20.0, 6)
        path = joinpath(dir, "KerrCceR0020.h5")
        open_spectre(path, sphere; lmax=8) do file
            foreach(t -> push!(file, spectre_modes(SPECTRE_HOLE, sphere, t)), 0.0:0.5:2.5)
        end
        h5open(path) do h5
            @test issetequal(keys(h5), keys(EXPECTED_DATASETS)) && length(keys(h5)) == 30
            for d in h5
                @test size(d) == (1 + 9 * 17, 6)
                @test HDF5.get_extent_dims(d)[2] == (154, -1)
                @test eltype(d) == Float64
                @test d[1, :] == 0.0:0.5:2.5
                legend = attributes(d)["Legend"]
                @test size(legend) == (154,)
                type = datatype(legend)
                @test HDF5.API.h5t_is_variable_str(type)
                @test HDF5.API.h5t_get_cset(type) == HDF5.API.H5T_CSET_ASCII
                @test HDF5.API.h5t_get_strpad(type) == HDF5.API.H5T_STR_NULLTERM
                names = read(legend)
                @test names[1:3] == ["time", "Phi_0_Theta_0", "Phi_1_Theta_0"]
                @test names[end] == "Phi_16_Theta_8" && allunique(names)
            end
        end
        # SpECTRE's formula for LMax, in its integer arithmetic
        # (`set_time_buffer_and_lmax`), for every LMax the writer allows.
        for L in 4:32
            columns = 1 + (L + 1) * (2L + 1)
            @test trunc(Int, sqrt(Float64(9 + 8 * (columns - 1 - 1))) - 3) ÷ 4 == L
        end
    end
end

@testset "Minkowski is written to rounding" begin
    # Guards the constants, and with them the normalisation of the (0, 0) mode.
    mktempdir() do dir
        sphere = ExtractionSphere((0.0, 0.0, 0.0), 100.0, 8)
        path = joinpath(dir, "FlatCceR0100.h5")
        open_spectre(f -> push!(f, spectre_modes(Minkowski(), sphere, 0.0)), path, sphere)
        for name in keys(EXPECTED_DATASETS)
            expected = name in ("gxx.dat", "gyy.dat", "gzz.dat", "Lapse.dat")
            @test maximum(abs, read_dat(path, name)[2:end, 1] .- expected) < 1e-14
        end
    end
end

@testset "The values are the fields at SpECTRE's points, converging in ℓ_max" begin
    # Guards every dataset's content: the component, the derivative, the index of the
    # shift, the order of the points. The hole has no symmetry that could hide a
    # mistake, and the fields are asked for at SpECTRE's points without any transform.
    t, L = 0.7, 10
    errors = map((4, 8, 12, 16, 20, 24)) do ℓ
        sphere = ExtractionSphere((0.5, -0.25, 1.0), 20.0, ℓ)
        points = spectre_points(sphere; lmax=L)
        values = [WorldtubeValues(jet, (x - sphere.center) / sphere.radius)
                  for (jet, x) in zip(analytic_provider(SPECTRE_HOLE, t)(points), points)]
        mktempdir() do dir
            path = joinpath(dir, "KerrCceR0020.h5")
            open_spectre(f -> push!(f, spectre_modes(SPECTRE_HOLE, sphere, t)), path,
                         sphere; lmax=L)
            maximum(maximum(abs, read_dat(path, name)[2:end, 1] - field.(values))
                    for (name, field) in EXPECTED_DATASETS)
        end
    end
    @info "values at SpECTRE's points against ℓ_max = 4, 8, …, 24" errors
    @test all(errors[k + 1] < errors[k] / 30 for k in 1:4)
    @test errors[end] < 1e-14
end

@testset "A file is the same from a series, from a file and row by row" begin
    # Guards the three ways to write, one of which reads in pieces of 64 rows.
    mktempdir() do dir
        sphere = ExtractionSphere((0.0, 0.0, 0.0), 20.0, 4)
        rows = [WorldtubeModes(t, sphere, randn(Xoshiro(n), ComplexF64, 25, 42))
                for (n, t) in enumerate(0.1 .* (0:69))]
        ours = joinpath(dir, "ours.h5")
        open_worldtube(f -> foreach(w -> push!(f, w), rows), ours, sphere)
        paths = joinpath.(dir, ["a", "b", "c"] .* "R0020.h5")
        open_spectre(f -> foreach(w -> push!(f, w), rows), paths[1], sphere)
        @test write_spectre(paths[2], read_worldtube(ours)) == paths[2]
        @test write_spectre(paths[3], ours) == paths[3]
        for name in keys(EXPECTED_DATASETS)
            a, b, c = read_dat.(paths, name)
            @test a == b == c && size(a) == (46, 70)
        end
        # And as written: the row is the real part of the sum over the modes.
        A = mode_matrix(0, 4, spectre_angles(4)...)
        @test read_dat(paths[1], "DtShifty.dat")[2:end, 3] ≈ real(A * rows[3][:dt_shift_y])
    end
end

@testset "SpECTRE's reading of a radius from the name, and what is refused" begin
    # Guards against a run with the wrong radius, which SpECTRE takes from the name
    # without a check, and against overwriting.
    @test spectre_filename("Teuk", 50) == "TeukCceR0050.h5"
    @test spectre_filename("a/b", 100.0) == "a/bCceR0100.h5"
    @test spectre_filename("", 62.5) == "CceR0062.5.h5"
    @test spectre_filename("", 12345) == "CceR12345.h5"
    for r in (50, 62.5, 100.0, 12345, 0.125)
        @test radius_in_name(spectre_filename("RunR2", r)) == r
    end
    @test radius_in_name("wave.h5") === nothing
    @test radius_in_name("Run.h5") === nothing
    mktempdir() do dir
        sphere = ExtractionSphere((0.0, 0.0, 0.0), 50.0, 4)
        @test_throws ArgumentError open_spectre(joinpath(dir, "CceR0100.h5"), sphere)
        @test_throws ArgumentError open_spectre(joinpath(dir, "CceR0050.hdf"), sphere)
        @test_throws ArgumentError open_spectre(joinpath(dir, "a.h5.CceR0050.h5"), sphere)
        @test_throws ArgumentError open_spectre(joinpath(dir, "a.h5"), sphere; lmax=3)
        @test_throws ArgumentError open_spectre(joinpath(dir, "a.h5"), sphere; lmax=33)
        @test isempty(readdir(dir))
        path = joinpath(dir, "CceR0050.h5")
        w = spectre_modes(Minkowski(), sphere, 1.0)
        open_spectre(path, sphere) do file
            push!(file, w)
            @test_throws ArgumentError push!(file, w)
            other = ExtractionSphere((0.0, 0.0, 0.0), 60.0, 4)
            @test_throws ArgumentError push!(file, spectre_modes(Minkowski(), other, 2.0))
        end
        @test_throws ArgumentError open_spectre(path, sphere)
    end
end

@testset "The scripts read what SpECTRE writes" begin
    # Guards the comparison before there is an output to compare: files made here, in
    # SpECTRE's layout from its source, with a strain whose error is known.
    mktempdir() do dir
        wave = Scripts.WAVE
        path = joinpath(dir, "out.h5")
        times = collect(68.0:0.25:132.0)
        strain = zeros(1 + 2 * 81, length(times))
        strain[1, :] = times
        # Mode (2, 0) is the seventh, its real part the 0-based column 13.
        exact = Scripts.analytic_strain_20.(times .- 100)
        strain[14, :] = 1.01 * exact .+ 1e-6
        strain[16, :] .= 3e-7
        h5open(path, "w") do h5
            h5["SpectreR0100.cce/Strain"] = strain
            legend = ["time"; ["$p Y_$l,$m" for l in 0:8 for m in (-l):l for p in ("Real", "Imag")]]
            attributes(h5["SpectreR0100.cce/Strain"])["Legend"] = legend
        end
        r = Scripts.compare_strain(path, 100; skip=4)
        peak = maximum(abs, exact)
        @test r.peak ≈ peak
        @test r.shifted ≈ 0.01 rtol = 0.2
        @test r.error ≈ 0.01 + 1e-6 / peak rtol = 1e-6
        @test r.others ≈ 3e-7 / peak
        # The strain's normalisation, against the metric far out: the mode of
        # R (h₊ − i h×), which is off by O(1/R).
        for (R, bound) in ((200.0, 0.03), (800.0, 0.0075))
            sphere = ExtractionSphere((0.0, 0.0, 0.0), R, 8)
            n = sphere.normals
            g = [jet.g for jet in analytic_provider(wave, R + 1.0)(sphere.points)]
            h = map(g, n) do g, n
                γ = g[SVector(2, 3, 4), SVector(2, 3, 4)] - I
                s = hypot(n[1], n[2])
                eθ = SVector(n[1] * n[3] / s, n[2] * n[3] / s, -s)
                eφ = SVector(-n[2] / s, n[1] / s, 0)
                R * complex((dot(eθ, γ, eθ) - dot(eφ, γ, eφ)) / 2, -dot(eθ, γ, eφ))
            end
            h20 = GravitationalWaveExtraction.transform(sphere.grid, h, -2)[7]
            @test abs(h20 - Scripts.analytic_strain_20(1.0)) < bound * peak
        end

        points = joinpath(dir, "points.txt")
        sphere = ExtractionSphere((0.0, 0.0, 0.0), 100.0, 12)
        write(points, join((join(p, " ") for p in spectre_points(sphere)), "\n"))
        @test Scripts.check_points(points, 100.0, 12) < 1e-12
        # θ first, as the tutorial has it, is told apart.
        transposed = vec(permutedims(reshape(spectre_points(sphere), 25, 13)))
        write(points, join((join(p, " ") for p in transposed), "\n"))
        @test Scripts.check_points(points, 100.0, 12) > 1
    end
end
