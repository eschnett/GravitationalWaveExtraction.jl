# Compare the Bondi–Sachs data on the worldtube that SpECTRE's PreprocessCceWorldtube
# makes of a file of `write_spectre` with this package's, from the worldtube file that
# one was written from:
#
#     julia --project=test scripts/compare_bondi.jl DATA/R0100/WORLDTUBE.h5 \
#         DATA/R0100/BondiCceR0100.h5
#
# prints for each quantity the largest difference of any mode at any time, and the
# largest mode. The layout of SpECTRE's file is `CODE.md`, "How SpECTRE forms the
# Bondi–Sachs data". It has not been run on a file of SpECTRE's.

using HDF5
using GravitationalWaveExtraction

# SpECTRE's dataset => the field of `BondiWorldtube`.
const SPECTRE_BONDI = ["R" => :R, "DuR" => :∂uR, "Beta" => :β, "Q" => :Q, "U" => :U,
                       "W" => :W, "J" => :J, "H" => :H, "DrJ" => :∂rJ]

"""
    read_spectre_bondi(path, name, s) -> (t, modes)

One dataset of a `BondiCceRXXXX.h5`, of spin `s`: the times, and mode `(l, m)` at
`l² + l + m + 1` by times. A field of spin 0 is real there and has `m ≥ 0` only.
"""
function read_spectre_bondi(path, name, s)
    data, legend = h5open(path) do h5
        d = h5["$name.dat"]
        read(d), read(attributes(d)["Legend"])
    end
    size(data, 1) == length(legend) || error(
        "$path, $name: $(size(data, 1)) columns and $(length(legend)) names")
    N = length(legend) - 1
    lmax = isqrt(s == 0 ? N : N ÷ 2) - 1
    (s == 0 ? 1 : 2) * (lmax + 1)^2 == N || error(
        "$path, $name: $N columns are not the modes of a field of spin $s")
    # The columns by their names, so that another order is found out.
    function column(part, l, m)
        k = findfirst(==("$part($l,$m)"), legend)
        return k === nothing ? error("$path, $name: no column $part($l,$m)") : k
    end
    modes = zeros(ComplexF64, (lmax + 1)^2, size(data, 2))
    for l in 0:lmax, m in (s == 0 ? 0 : -l):l
        re = data[column("Re", l, m), :]
        im = s == 0 && m == 0 ? zero(re) : data[column("Im", l, m), :]
        modes[l^2 + l + m + 1, :] = complex.(re, im)
        s == 0 && m > 0 && (modes[l^2 + l - m + 1, :] = (-1)^m * complex.(re, -im))
    end
    return data[1, :], modes
end

"""
    compare_bondi(worldtube, bondi)

`name => (; difference, size, times)` for each quantity, over the times both files
have and the modes both resolve.
"""
function compare_bondi(worldtube, bondi)
    theirs = [f => read_spectre_bondi(bondi, name, BONDI_QUANTITIES[f])
              for (name, f) in SPECTRE_BONDI]
    series = read_worldtube(worldtube)
    difference, largest = zeros(length(theirs)), zeros(length(theirs))
    times = 0
    for n in 1:length(series)
        column = findfirst(t -> isapprox(t, series.t[n]; atol=1e-10), last(theirs[1])[1])
        column === nothing && continue
        times += 1
        ours = bondi_worldtube(series[n])
        for (k, (f, (_, modes))) in enumerate(theirs)
            a = bondi_modes(ours, f)
            shared = 1:min(length(a), size(modes, 1))
            b = modes[shared, column]
            difference[k] = max(difference[k], maximum(abs, a[shared] - b))
            largest[k] = max(largest[k], maximum(abs, b))
        end
    end
    times > 0 || error("$worldtube and $bondi have no time in common")
    return [f => (; difference=difference[k], size=largest[k], times)
            for (k, (f, _)) in enumerate(theirs)]
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: compare_bondi.jl WORLDTUBE_FILE BONDI_FILE")
    for (f, r) in compare_bondi(ARGS...)
        println(rpad(f, 6), "largest difference ", r.difference, " of ", r.size,
                " in $(r.times) times")
    end
end
