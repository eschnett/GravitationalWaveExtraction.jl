# The waveform's file, and the function that makes it from a worldtube file. `CODE.md`, "The
# waveform file" and "How to extract a waveform".

const WAVEFORM_FORMAT = "GravitationalWaveExtraction waveform at scri+"
const WAVEFORM_VERSION = 1

# What a reader without this package needs to know, one string attribute each.
const WAVEFORM_CONVENTIONS = [
    "signature" => "(-+++), G = c = 1",
    "time" => "the inertial retarded time at scri+; on the first cone it is the worldtube's " *
              "coordinate time t at every angle, so that it is about t - r + radius",
    "angles" => "the inertial angles at scri+; on the first cone they are the worldtube's " *
                "theta and phi",
    "frame" => "the Bondi frame that the first cone's cut fixes; no BMS transformation has " *
               "been applied",
    "strain" => "r*(h_plus - i*h_cross), h_plus = (h_thth - h_phph)/2 and h_cross = h_thph " *
                "in the orthonormal frame (e_theta, e_phi); spin weight -2",
    "news" => "the derivative of the strain in the time; spin weight -2",
    "psi4" => "r*Psi_4 = minus the derivative of the news in the time; spin weight -2",
    "psi3" => "r^2*Psi_3, spin weight -1",
    "psi2" => "r^3*Psi_2, spin weight 0; -M for a hole at rest",
    "psi1" => "r^4*Psi_1, spin weight 1",
    "psi0" => "r^5*Psi_0, spin weight 2",
    "tetrad" => "n = sqrt(2)*d_u, l = d_r/sqrt(2), m = (e_theta + i*e_phi)/sqrt(2) at " *
                "leading order; Psi_0 = C(l,m,l,m), Psi_1 = C(l,n,l,m), " *
                "Psi_2 = C(l,m,mbar,n), Psi_3 = C(l,n,mbar,n), Psi_4 = C(n,mbar,n,mbar)",
    "harmonics" => "spin-weighted, orthonormal, with the Condon-Shortley phase: spin -2 has " *
                   "Y_22 = sqrt(5/(64*pi))*(1 + cos(theta))^2*exp(2*i*phi)",
    "row" => "time, then Re and Im of mode (l, m) at the 0-based columns " *
             "1 + 2*(l^2 + l + m) and 2 + 2*(l^2 + l + m)"]

"""
    WaveformFile

A waveform file open for writing, from [`open_waveform`](@ref): `push!(file, t, modes)`
appends a row to every dataset and `close(file)` closes it.
"""
mutable struct WaveformFile
    const h5::HDF5.File
    const datasets::NamedTuple{keys(SCRI_QUANTITIES),NTuple{7,HDF5.Dataset}}
    const lmax::Int
    nrows::Int
    tlast::Float64
end

"""
    open_waveform(path; lmax, attributes = (;), restart = nothing) -> WaveformFile

Open the file of a waveform with modes to `lmax` for writing. Without `restart` it is new, and
an existing one is an error; `attributes` are numbers or vectors of them to be stored with it.
With `restart = t` the file exists, and its rows at `t` and after are deleted.
"""
function open_waveform(path::AbstractString; lmax::Integer, attributes::NamedTuple=(;),
                       restart::Union{Nothing,Real}=nothing)
    names = keys(SCRI_QUANTITIES)
    ncol = 1 + 2 * (lmax + 1)^2
    if restart === nothing
        ispath(path) && throw(ArgumentError(
            "$path exists; it can be continued with `restart`, or deleted first"))
        h5 = h5open(path, "cw")
        try
            a = HDF5.attributes(h5)
            a["format"] = WAVEFORM_FORMAT
            a["version"] = WAVEFORM_VERSION
            a["lmax"] = Int(lmax)
            a["quantities"] = collect(String.(names))
            for (name, value) in [WAVEFORM_CONVENTIONS; collect(pairs(attributes))]
                a[String(name)] = value
            end
            datasets = map(names) do q
                create_dataset(h5, String(q), datatype(Float64),
                               dataspace((ncol, 0); max_dims=(ncol, -1));
                               chunk=(ncol, max(1, 4096 ÷ ncol)))
            end
            flush(h5)
            return WaveformFile(h5, NamedTuple{names}(datasets), Int(lmax), 0, -Inf)
        catch
            close(h5)
            rethrow()
        end
    end
    isfile(path) || throw(ArgumentError("there is no waveform file $path to continue"))
    h5 = h5open(path, "r+")
    try
        found = waveform_lmax(h5, path)
        found == lmax || throw(ArgumentError(
            "$path has modes to lmax = $found, and not $lmax"))
        datasets = NamedTuple{names}(map(q -> h5[String(q)], names))
        keep = map(d -> rows_before(d, Float64(restart)), values(datasets))
        allequal(keep) || throw(ArgumentError(
            "the datasets of $path have from $(minimum(keep)) to $(maximum(keep)) rows " *
            "before t = $restart, and should have the same"))
        foreach(d -> HDF5.set_extent_dims(d, (ncol, keep[1])), datasets)
        flush(h5)
        tlast = keep[1] == 0 ? -Inf : datasets[1][1, keep[1]]
        return WaveformFile(h5, datasets, Int(lmax), keep[1], tlast)
    catch
        close(h5)
        rethrow()
    end
end

function waveform_lmax(h5, path)
    a = attributes(h5)
    haskey(a, "format") && read(a["format"]) == WAVEFORM_FORMAT || throw(ArgumentError(
        "$path is not a waveform file of this package"))
    version = read(a["version"])
    version == WAVEFORM_VERSION || throw(ArgumentError(
        "$path has version $version of the format, and this package reads " *
        "version $WAVEFORM_VERSION"))
    return read(a["lmax"])
end

function Base.push!(file::WaveformFile, t::Real, modes::NamedTuple)
    isfinite(t) && t > file.tlast || throw(ArgumentError(
        "the times of a waveform file increase: its last row is at $(file.tlast), and this " *
        "one at $t"))
    n = file.nrows + 1
    for (q, d) in pairs(file.datasets)
        f = modes[q]
        length(f) == (file.lmax + 1)^2 || throw(ArgumentError(
            "a row has the $((file.lmax + 1)^2) modes to lmax = $(file.lmax), got " *
            "$(length(f)) of `$q`"))
        HDF5.set_extent_dims(d, (1 + 2 * length(f), n))
        d[:, n] = [Float64(t); reinterpret(Float64, Vector{ComplexF64}(f))]
    end
    flush(file.h5)
    file.nrows, file.tlast = n, t
    return file
end

Base.close(file::WaveformFile) = close(file.h5)

"""
    read_waveform(path) -> ScriWaveform

The waveform in a file of [`extract_waveform`](@ref), with the rows that every dataset has.
The file's attributes have what it was made with.
"""
function read_waveform(path::AbstractString)
    isfile(path) || throw(ArgumentError("there is no waveform file $path"))
    return h5open(path, "r") do h5
        lmax = waveform_lmax(h5, path)
        names = keys(SCRI_QUANTITIES)
        n = minimum(q -> size(h5[String(q)], 2), names)
        rows = map(q -> h5[String(q)][:, 1:n], names)
        t = rows[1][1, :]
        all(r -> r[1, :] == t, rows) || throw(ArgumentError(
            "the datasets of $path have different times"))
        modes = map(r -> Matrix(reinterpret(ComplexF64, r[2:end, :])), rows)
        return ScriWaveform(t, lmax, NamedTuple{names}(modes))
    end
end

################################################################################
# From a worldtube file to a waveform file

"""
    StridedSource(source, stride)

Every `stride`-th sample of a [`WorldtubeSource`](@ref), the first one included.
"""
struct StridedSource{S<:WorldtubeSource} <: WorldtubeSource
    source::S
    stride::Int
    function StridedSource(source::S, stride::Integer) where {S<:WorldtubeSource}
        stride ≥ 1 || throw(ArgumentError("the stride is at least 1, got $stride"))
        return new{S}(source, stride)
    end
end
Base.length(s::StridedSource) = (length(s.source) + s.stride - 1) ÷ s.stride
Base.getindex(s::StridedSource, n::Integer) = s.source[(n - 1) * s.stride + 1]

# The cuts that the next rows need, in the checkpoint's own file.
const CUT_NAMES = ("time", "eth_time", "strain", "news", "psi3", "psi2", "psi1", "psi0")

function save_series(h5, s::ScriSeries, options)
    g = create_group(h5, "scri")
    a = attributes(g)
    a["t0"], a["step"], a["next"], a["first"] = s.t0, s.step, s.next, s.first
    a["cuts"] = length(s.cuts)
    for (name, value) in pairs(options)
        a[String(name)] = value
    end
    isempty(s.cuts) && return nothing
    for (name, field) in zip(CUT_NAMES, fieldnames(ScriCut))
        g[name] = stack(c -> getfield(c, field), s.cuts)
    end
    return nothing
end

function load_series(path, options)
    return h5open(path, "r") do h5
        haskey(h5, "scri") || throw(ArgumentError(
            "$path is a checkpoint of an evolution without a waveform"))
        g = h5["scri"]
        a = attributes(g)
        for (name, value) in pairs(options)
            found = name === :reset ? String(checkpoint_reset(a)) : read(a[String(name)])
            found == value || throw(ArgumentError(
                "$path was written with $name = $found, and now it is $value; a run is " *
                "continued with the options it was started with"))
        end
        s = ScriSeries(read(a["t0"]), read(a["step"]))
        s.next, s.first = read(a["next"]), read(a["first"])
        n = read(a["cuts"])
        n == 0 && return s
        fields = map(name -> read(g[name]), CUT_NAMES)
        append!(s.cuts, [ScriCut(map(f -> f[:, :, k], fields)...) for k in 1:n])
        return s
    end
end

"""
    extract_waveform(worldtube, output; lmax, nradial = 12, output_lmax = 8, stride = 1,
                     cadence, filter = ConeFilter(lmax - 2), reset = :linear, until = Inf,
                     checkpoint = output * ".checkpoint", checkpoint_steps = 200,
                     progress = nothing) -> (; u, steps, rows)

Extract the waveform at scri⁺ from the worldtube file `worldtube`, of
[`open_worldtube`](@ref), and write it to the file `output`, which [`read_waveform`](@ref)
reads.

- `lmax`: that of the cones, by default the worldtube's, and not below it;
- `nradial`: the radial points;
- `output_lmax`: the modes written;
- `stride`: a step of the evolution is `2 stride` samples of the worldtube;
- `cadence`: the inertial time between two rows, by default a step;
- `reset`: how `J` at the worldtube is set after a step, see [`CharacteristicEvolution`](@ref).
  `:linear` for a new run, and by default a continued one's own, which is `:point` if its
  checkpoint is from before there was a choice;
- `until`: the last worldtube time to use.

**A run can be continued.** After every `checkpoint_steps` steps and at the end its state is
written to `checkpoint`. If that file and `output` are there, the run goes on from it, to the
bit as if it had not stopped, with what the worldtube file has got since; the options have to
be the same. The first cone's data are the cubic ansatz.

`progress(u, rows)` is called after each checkpoint. The result has the time of the last cone,
the steps taken in this call, and the rows in the file. The last rows of a waveform wait for
three cones after them.
"""
function extract_waveform(worldtube::AbstractString, output::AbstractString;
                          lmax::Union{Nothing,Integer}=nothing, nradial::Integer=12,
                          output_lmax::Integer=8, stride::Integer=1,
                          cadence::Union{Nothing,Real}=nothing,
                          filter::Union{Nothing,ConeFilter,Missing}=missing,
                          reset::Union{Nothing,Symbol}=nothing,
                          until::Real=Inf,
                          checkpoint::AbstractString=output * ".checkpoint",
                          checkpoint_steps::Integer=200, progress=nothing)
    if reset === nothing
        reset = ispath(checkpoint) ?
                h5open(h5 -> checkpoint_reset(attributes(h5)), checkpoint, "r") : :linear
    end
    check_reset(reset)
    checkpoint_steps ≥ 1 || throw(ArgumentError(
        "there is at least one step between checkpoints, got $checkpoint_steps"))
    source = StridedSource(FileSource(worldtube; lmax), stride)
    length(source) ≥ 3 || throw(ArgumentError(
        "$worldtube has $(length(source.source)) samples, and the first step takes " *
        "$(2stride + 1)"))
    b = source[1]
    l = GravitationalWaveExtraction.lmax(b.sphere)
    cone = ismissing(filter) ? NullCone(l, nradial) : NullCone(l, nradial; filter)
    step = source[3].t - b.t
    row_step = Float64(something(cadence, step))
    φ = cone.filter
    options = (; worldtube_radius=b.sphere.radius, cone_lmax=l, nradial=Int(nradial),
               filter=φ === nothing ? Float64[] : [φ.lmax, φ.α, φ.halfpower],
               stride=Int(stride), row_step, output_lmax=Int(output_lmax),
               reset=String(reset))

    gauge = PartiallyFlatGauge()
    if ispath(checkpoint)
        ispath(output) || throw(ArgumentError(
            "there is a checkpoint $checkpoint and no $output that goes with it; delete the " *
            "checkpoint to start again"))
        series = load_series(checkpoint, options)
        ev = load_checkpoint(checkpoint, source; gauge)
        file = open_waveform(output; lmax=output_lmax, restart=row_time(series))
    else
        ispath(output) && throw(ArgumentError(
            "$output exists and there is no checkpoint $checkpoint to continue it from; " *
            "delete it to start again"))
        ev = CharacteristicEvolution(cone, source; gauge, reset)
        series = ScriSeries(ev.u, row_step)
        # Checked before there is a file.
        ScriObserver(ev; lmax=output_lmax, step=row_step, series)
        file = open_waveform(output; lmax=output_lmax,
                             attributes=(; options..., worldtube_center=collect(b.sphere.center),
                                         step, t0=ev.u))
    end
    try
        file.nrows == series.next || throw(ArgumentError(
            "$output has $(file.nrows) rows before the checkpoint's time, which has made " *
            "$(series.next)"))
        observer = ScriObserver(ev; lmax=output_lmax, step=row_step, series,
                                sink=(t, modes) -> push!(file, t, modes))
        save() = save_checkpoint(checkpoint, ev; also=h5 -> save_series(h5, series, options))
        steps = 0
        ispath(checkpoint) || save()
        while true
            n = evolve!(ev; until, steps=checkpoint_steps, observer)
            steps += n
            save()
            progress === nothing || progress(ev.u, file.nrows)
            n < checkpoint_steps && break
        end
        return (; ev.u, steps, rows=file.nrows)
    finally
        close(file)
    end
end
