# Compare the strain at scri⁺ that SpECTRE's CharacteristicExtract returns for the
# Teukolsky wave's worldtube with the wave's analytic one:
#
#     julia --project=test scripts/compare_strain.jl \
#         RUN/R0050/CharacteristicExtractReduction.h5 50 \
#         RUN/R0100/CharacteristicExtractReduction.h5 100
#
# prints for each radius the number `PLAN.md`, step 3, asks to record. What it assumes
# of SpECTRE's output is in `CODE.md`, "The reference run".

using HDF5

@isdefined(WAVE) || include("teukolsky_run.jl")

"""
    compare_strain(path, R; skip = 8)

The errors of the strain in SpECTRE's reduction file for the worldtube at `R`, over
the peak of the analytic `(2, 0)` mode, from `skip` after the first time on:

- `error`, the largest of the `(2, 0)` mode;
- `shifted`, the same after the mean difference is taken off, which a constant
  supertranslation adds to the strain;
- `others`, the largest of any other mode with `l ≥ 2`.
"""
function compare_strain(path, R; skip=8)
    group = "SpectreR$(lpad(round(Int, R), 4, '0')).cce"
    data, legend = h5open(path) do h5
        haskey(h5, group) || error("$path has no $group, but $(join(keys(h5), ", "))")
        d = h5["$group/Strain"]
        read(d), read(attributes(d)["Legend"])
    end
    # The columns by their names, so that another order is found out.
    function column(part, l, m)
        k = findfirst(==("$part Y_$l,$m"), legend)
        return k === nothing ? error("$path has no column \"$part Y_$l,$m\"") : k
    end
    mode(l, m) = complex.(data[column("Real", l, m), :], data[column("Imag", l, m), :])
    lmax = isqrt((length(legend) - 1) ÷ 2) - 1
    t = data[1, :]
    keep = t .≥ t[1] + skip
    exact = analytic_strain_20.(t[keep] .- R)
    difference = mode(2, 0)[keep] - exact
    offset = sum(difference) / length(difference)
    peak = maximum(abs, exact)
    others = maximum(maximum(abs, mode(l, m)[keep])
                     for l in 2:lmax for m in (-l):l if (l, m) != (2, 0))
    return (; peak, error=maximum(abs, difference) / peak,
            shifted=maximum(abs, difference .- offset) / peak, offset=offset / peak,
            others=others / peak, times=(first(t[keep]), last(t)))
end

if abspath(PROGRAM_FILE) == @__FILE__
    !isempty(ARGS) && iseven(length(ARGS)) || error(
        "usage: compare_strain.jl REDUCTION_FILE RADIUS [REDUCTION_FILE RADIUS ...]")
    for (path, R) in Iterators.partition(ARGS, 2)
        r = compare_strain(path, parse(Float64, R))
        println("R = $R, inertial time from $(r.times[1]) to $(r.times[2]), ",
                "peak of the analytic (2, 0) mode $(r.peak)")
        println("  largest error of the (2, 0) mode over the peak: ", r.error)
        println("  the same without a constant offset:             ", r.shifted,
                "  (offset ", r.offset, ")")
        println("  largest other mode, l ≥ 2, over the peak:       ", r.others)
    end
end
