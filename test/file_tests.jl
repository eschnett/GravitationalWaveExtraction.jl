# The worldtube file: the round trip, the restart, and what it refuses.

using HDF5
using Random
using SpacetimeMetrics
using StaticArrays
using Test
using TreeWaveExtract

const LMAX = 5
const FILE_SPHERE = ExtractionSphere((0.5, -0.25, 1.0), 20.0, LMAX)
const HOLE = boost(KerrSchild(1.0, 0.5), SVector(0.3, 0.1, -0.2))
rows_at(times; hole=HOLE) =
    [worldtube_modes(sample(analytic_provider(hole, t), FILE_SPHERE, t)) for t in times]
const TIMES = collect(0.1 .* (0:11))        # not all of them binary fractions
const ROWS = rows_at(TIMES)

same_bits(a, b) = size(a) == size(b) && reinterpret(UInt64, vec(a)) == reinterpret(UInt64, vec(b))
write_rows(path, rows; kw...) = open_worldtube(f -> foreach(w -> push!(f, w), rows), path,
                                               FILE_SPHERE; kw...)

@testset "The file returns what was written, to the bit" begin
    # Guards against a conversion, a transposition or a lost column on the way
    # to the disk and back. Random bits test what a smooth field does not: signs
    # of zero, tiny and huge numbers.
    mktempdir() do dir
        path = joinpath(dir, "a.h5")
        rng = Xoshiro(1)
        odd = copy(ROWS[1].modes)
        odd .= randn.(rng, ComplexF64) .* exp10.(rand.(rng, Ref(-300:300)))
        odd[1:3] .= [-0.0 + 0.0im, 5e-324 - 0.0im, complex(-Inf, NaN)]
        rows = [ROWS; WorldtubeModes(2.0, FILE_SPHERE, odd)]
        write_rows(path, rows)
        s = read_worldtube(path)
        @test s.sphere == FILE_SPHERE
        @test same_bits(s.t, [TIMES; 2.0])
        @test length(s) == 13
        @test all(same_bits(s.modes[:, :, n], rows[n].modes) for n in 1:13)
        @test s[3].t == TIMES[3] && s[3].modes == ROWS[3].modes
        @test s[:dt_shift_y][:, 4] == ROWS[4][:dt_shift_y]
        part = read_worldtube(path; rows=4:6)
        @test part.t == TIMES[4:6] && part[2].modes == ROWS[5].modes
        @test_throws ArgumentError read_worldtube(path; rows=10:14)
    end
end

@testset "The layout is the documented one" begin
    # Guards readers in other languages, which have only the dataset names, the
    # columns and the attributes to go by; this reads them with HDF5 alone.
    mktempdir() do dir
        path = joinpath(dir, "a.h5")
        write_rows(path, ROWS)
        h5open(path, "r") do h5
            @test issetequal(keys(h5), String.(WORLDTUBE_QUANTITIES))
            @test read(attributes(h5)["radius"]) === 20.0
            @test read(attributes(h5)["lmax"]) == LMAX
            @test read(attributes(h5)["center"]) == [0.5, -0.25, 1.0]
            @test read(attributes(h5)["quantities"]) == collect(String.(WORLDTUBE_QUANTITIES))
            for name in ("format", "version", "signature", "coordinates", "derivatives",
                         "shift", "harmonics", "row")
                @test haskey(attributes(h5), name)
            end
            d = read(h5["dr_g_xy"])     # Julia's order: columns first
            @test size(d) == (1 + 2 * (LMAX + 1)^2, length(TIMES))
            @test d[1, :] == TIMES
            l, m = 3, -2
            k = l^2 + l + m
            @test complex(d[2 + 2k, 7], d[3 + 2k, 7]) == ROWS[7][:dr_g_xy][k + 1]
        end
    end
end

@testset "A restart from row $n leaves no duplicate and no gap" for n in (1, 6, 12, 13)
    # Guards the append: rows at or after the restart time that survive, or one
    # row too many deleted. The first run writes other numbers after the
    # restart, as a run that is repeated differently would. Row 13 is a restart
    # after the last row, where nothing is deleted.
    mktempdir() do dir
        path, whole = joinpath(dir, "a.h5"), joinpath(dir, "whole.h5")
        write_rows(whole, ROWS)
        stale = rows_at(TIMES; hole=KerrSchild(2.0))
        write_rows(path, [ROWS[1:(n - 1)]; stale[n:12]])
        restart = n ≤ 12 ? TIMES[n] : 1.15
        write_rows(path, ROWS[n:12]; restart)
        a, b = read_worldtube(path), read_worldtube(whole)
        @test same_bits(a.t, b.t) && allunique(a.t) && issorted(a.t)
        @test same_bits(a.modes, b.modes)
    end
end

@testset "A restart between two rows keeps the earlier one" begin
    # Guards the bisection: the restart time need not be a row's.
    mktempdir() do dir
        path = joinpath(dir, "a.h5")
        write_rows(path, ROWS)
        write_rows(path, []; restart=0.45)
        @test read_worldtube(path).t == TIMES[1:5]
    end
end

@testset "A row that a crash left incomplete is not read, and can be redone" begin
    # Guards a run that died between two datasets of one row: the reader has to
    # stop at the last complete row, and a restart has to repair the file.
    mktempdir() do dir
        path = joinpath(dir, "a.h5")
        write_rows(path, ROWS[1:6])
        ncol = 1 + 2 * (LMAX + 1)^2
        h5open(path, "r+") do h5
            for q in ("g_tt", "dr_lapse")
                HDF5.set_extent_dims(h5[q], (ncol, 7))
                h5[q][:, 7] = fill(TIMES[7], ncol)
            end
        end
        s = @test_logs (:warn, r"incomplete") read_worldtube(path)
        @test s.t == TIMES[1:6]
        # Keeping the partial row is refused, and deletes nothing.
        @test_throws ArgumentError open_worldtube(path, FILE_SPHERE; restart=TIMES[8])
        @test (@test_logs (:warn, r"incomplete") read_worldtube(path)).t == TIMES[1:6]
        write_rows(path, ROWS[7:12]; restart=TIMES[7])
        @test read_worldtube(path).t == TIMES
        @test same_bits(read_worldtube(path).modes, stack(w.modes for w in ROWS))
    end
end

@testset "The file refuses what would damage it" begin
    # Guards an existing waveform against being overwritten, and a file against
    # rows of another sphere or out of order.
    mktempdir() do dir
        path = joinpath(dir, "a.h5")
        @test_throws ArgumentError open_worldtube(path, FILE_SPHERE; restart=0.0)
        @test !ispath(path)
        write_rows(path, ROWS[1:3])
        @test_throws ArgumentError open_worldtube(path, FILE_SPHERE)
        other = ExtractionSphere((0.5, -0.25, 1.0), 21.0, LMAX)
        @test_throws ArgumentError open_worldtube(path, other; restart=0.1)
        open_worldtube(path, FILE_SPHERE; restart=1.0) do f
            @test_throws ArgumentError push!(f, ROWS[3])
            @test_throws ArgumentError push!(f, WorldtubeModes(NaN, FILE_SPHERE, ROWS[4].modes))
            @test_throws ArgumentError push!(f, WorldtubeModes(1.0, other, ROWS[4].modes))
        end
        @test read_worldtube(path).t == TIMES[1:3]
        @test_throws ArgumentError WorldtubeModes(0.0, FILE_SPHERE, zeros(ComplexF64, 4, 42))
        foreign = joinpath(dir, "b.h5")
        h5open(f -> (f["x"] = 1), foreign, "w")
        @test_throws ArgumentError read_worldtube(foreign)
    end
end
