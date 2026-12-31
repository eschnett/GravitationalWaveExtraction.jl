# Compare a waveform file of this package with what SpECTRE's CharacteristicExtract returns
# for the same worldtube, mode by mode and for all the quantities both have:
#
#     julia --project=test scripts/compare_spectre.jl \
#         CharacteristicExtractReduction.h5 WAVEFORM.h5 RADIUS [SKIP]
#
# SKIP is how much inertial time after the first common one is left out, by default 0. What it
# assumes of SpECTRE's output is in `CODE.md`, "SpECTRE's waveform".

using HDF5
using GravitationalWaveExtraction

const SPECTRE_NAMES = (strain="Strain", news="News", psi4="Psi4", psi3="Psi3", psi2="Psi2",
                       psi1="Psi1", psi0="Psi0")

# One dataset: the times and the modes, `(l, m)` at `l² + l + m + 1`, found by their names.
function read_spectre(h5, group, name)
    d = h5["$group/$name"]
    data, legend = read(d), read(attributes(d)["Legend"])
    lmax = isqrt((length(legend) - 1) ÷ 2) - 1
    column(label) = something(findfirst(==(label), legend),
                              0) |> k -> k > 0 ? k : error("no column \"$label\" in $name")
    modes = stack([complex.(data[column("Real Y_$l,$m"), :], data[column("Imag Y_$l,$m"), :])
                   for l in 0:lmax for m in (-l):l]; dims=1)
    return data[column("time"), :], modes
end

# The rows of `w` at the time `t`, by the polynomial through the six around it.
function at_time(w, name, t)
    k = clamp(searchsortedlast(w.t, t) - 2, 1, length(w) - 5)
    value, _ = GravitationalWaveExtraction.lagrange(ntuple(i -> w.t[k + i - 1], 6), t)
    return sum(value[i] * w[name][:, k + i - 1] for i in 1:6)
end

"""
    compare_spectre(reduction, waveform, R; skip = 0)

For each quantity, `largest` is the largest mode of SpECTRE's over the common times, and
`modes` a vector of `(l, m, difference)`, the largest `|ours − SpECTRE's|` over these times,
largest first.
"""
function compare_spectre(reduction, waveform, R; skip=0)
    w = read_waveform(waveform)
    group = "SpectreR$(lpad(round(Int, R), 4, '0')).cce"
    return h5open(reduction, "r") do h5
        haskey(h5, group) || error("$reduction has no $group, but $(join(keys(h5), ", "))")
        map(NamedTuple{keys(SPECTRE_NAMES)}(keys(SPECTRE_NAMES))) do name
            t, theirs = read_spectre(h5, group, SPECTRE_NAMES[name])
            from = max(t[1], w.t[1]) + skip
            keep = findall(t -> from ≤ t ≤ w.t[end], t)
            isempty(keep) && error("the two waveforms have no times in common")
            n = min(size(theirs, 1), size(w[name], 1))
            ours = stack(k -> at_time(w, name, t[k])[1:n], keep)
            difference = vec(maximum(abs, ours - theirs[1:n, keep]; dims=2))
            lmax = isqrt(n) - 1
            modes = [(l, m, difference[l^2 + l + m + 1]) for l in 0:lmax for m in (-l):l]
            (; largest=maximum(abs, theirs[1:n, keep]), modes=sort(modes; by=x -> -x[3]),
             times=(t[keep[1]], t[keep[end]]))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (3, 4) || error(
        "usage: compare_spectre.jl REDUCTION_FILE WAVEFORM_FILE RADIUS [SKIP]")
    # Not called `skip`: at top level that name is `Base.skip`, and the function was passed.
    skipped = length(ARGS) == 4 ? parse(Float64, ARGS[4]) : 0.0
    result = compare_spectre(ARGS[1], ARGS[2], parse(Float64, ARGS[3]); skip=skipped)
    for (name, (; largest, modes, times)) in pairs(result)
        println(name, ": the largest of SpECTRE's modes from ", times[1], " to ", times[2],
                " is ", largest, "; the largest differences")
        for (l, m, d) in first(modes, 8)
            println("  (", l, ", ", m, ")   ", d)
        end
    end
end
