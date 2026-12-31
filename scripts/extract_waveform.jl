# The waveform at scri⁺ from a worldtube file:
#
#     julia --project=. scripts/extract_waveform.jl WORLDTUBE.h5 WAVEFORM.h5 [name=value …]
#
# The names are keywords of `extract_waveform`: the numbers `lmax`, `nradial`, `output_lmax`,
# `stride`, `cadence`, `until`, `checkpoint_steps`, and `reset`, `linear` or `point`. Run again,
# it goes on from the checkpoint beside the output with what the worldtube file has got since,
# with the checkpoint's `reset` if none is given. At the end it prints how far the rows are from
# the Bianchi identities. `CODE.md`, "How to extract a waveform".

using GravitationalWaveExtraction

function parse_options(args)
    pairs = map(args) do arg
        m = match(r"^(\w+)=(.+)$", arg)
        m === nothing && error("an option is name=value, got $arg")
        name, value = Symbol(m[1]), m[2]
        name in (:lmax, :nradial, :output_lmax, :stride, :checkpoint_steps) ?
            name => parse(Int, value) :
        name in (:cadence, :until) ? name => parse(Float64, value) :
        name === :reset ? name => Symbol(value) :
        error("there is no option $name")
    end
    return (; pairs...)
end

function print_identities(w)
    println("the identities at scri⁺ over the rows, and at the row where each is worst:")
    b = bianchi_residuals(w)
    t = w.t[4:(end - 3)]
    for (name, (; residual, size)) in pairs(b)
        k = argmax(residual)
        middle = sort(residual)[(end + 1) ÷ 2]
        println("  ", rpad(name, 10), " median ", round(middle; sigdigits=2), "   largest ",
                round(residual[k]; sigdigits=2), " at t = ", round(t[k]; digits=2),
                ", of terms up to ", round(maximum(size); sigdigits=2))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) ≥ 2 || error(
        "usage: extract_waveform.jl WORLDTUBE.h5 WAVEFORM.h5 [name=value ...]")
    progress(u, rows) = (println("  u = $u, $rows rows"); flush(stdout))
    seconds = @elapsed done = extract_waveform(ARGS[1], ARGS[2]; progress,
                                               parse_options(ARGS[3:end])...)
    println("$(done.steps) steps to u = $(done.u) in $(round(seconds; digits=1)) s, ",
            "$(done.rows) rows in $(ARGS[2])")
    done.rows ≥ 7 && print_identities(read_waveform(ARGS[2]))
end
