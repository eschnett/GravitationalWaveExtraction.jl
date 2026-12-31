# The worldtube file. `CODE.md`, "The worldtube file", has the layout.

const FILE_FORMAT = "GravitationalWaveExtraction worldtube modes"
const FILE_VERSION = 1

# What a reader without this package needs to know, one string attribute each.
const FILE_CONVENTIONS = [
    "signature" => "(-+++), G = c = 1",
    "coordinates" => "Cartesian (t, x, y, z); a point of the sphere is center + " *
                     "radius*(sin(theta)*cos(phi), sin(theta)*sin(phi), cos(theta))",
    "derivatives" => "dr_ is the derivative along the coordinate radius from the " *
                     "center, dt_ the one in time at fixed Cartesian coordinates",
    "shift" => "beta^i, index up",
    "harmonics" => "spin 0, orthonormal, with the Condon-Shortley phase: " *
                   "Y_11 = -sqrt(3/(8*pi))*sin(theta)*exp(i*phi)",
    "row" => "t, then Re and Im of mode (l, m) at the 0-based columns " *
             "1 + 2*(l^2 + l + m) and 2 + 2*(l^2 + l + m)"]

ncolumns(sphere) = 1 + 2 * (lmax(sphere) + 1)^2

"""
    WorldtubeFile

A worldtube file open for writing, from [`open_worldtube`](@ref). `push!(file,
modes)` appends one row to every dataset and flushes; `close(file)` closes it.
"""
mutable struct WorldtubeFile
    const h5::HDF5.File
    const datasets::Vector{HDF5.Dataset}
    const sphere::ExtractionSphere
    nrows::Int
    tlast::Float64
end

"""
    open_worldtube(path, sphere; restart = nothing) -> WorldtubeFile
    open_worldtube(f, path, sphere; restart = nothing)

Open the worldtube file of `sphere` for writing. Without `restart` the file is
new, and an existing one is an error. With `restart = t` the file exists, and
its rows at `t` and after are deleted, so that a run that restarts from `t`
writes them again; a file of another sphere is an error.

The comparison with `t` is exact. The second form calls `f(file)` and closes
the file whatever happens.
"""
function open_worldtube(path::AbstractString, sphere::ExtractionSphere; restart=nothing)
    return restart === nothing ? create_file(path, sphere) :
           reopen_file(path, sphere, Float64(restart))
end

function open_worldtube(f, path::AbstractString, sphere::ExtractionSphere; restart=nothing)
    file = open_worldtube(path, sphere; restart)
    try
        return f(file)
    finally
        close(file)
    end
end

function create_file(path, sphere)
    ispath(path) && throw(ArgumentError(
        "$path exists; to continue it give the time to restart from, " *
        "`restart = t`, and to start again delete it first"))
    ncol = ncolumns(sphere)
    # About 32 kB a chunk: every flush writes the last chunk of each dataset.
    chunk = (ncol, max(1, 4096 ÷ ncol))
    h5 = h5open(path, "cw")
    try
        a = attributes(h5)
        a["format"] = FILE_FORMAT
        a["version"] = FILE_VERSION
        a["radius"] = sphere.radius
        a["lmax"] = lmax(sphere)
        a["center"] = collect(sphere.center)
        a["quantities"] = collect(String.(WORLDTUBE_QUANTITIES))
        for (name, text) in FILE_CONVENTIONS
            a[name] = text
        end
        datasets = [create_dataset(h5, String(q), datatype(Float64),
                                   dataspace((ncol, 0); max_dims=(ncol, -1)); chunk)
                    for q in WORLDTUBE_QUANTITIES]
        flush(h5)
        return WorldtubeFile(h5, datasets, sphere, 0, -Inf)
    catch
        close(h5)
        rethrow()
    end
end

function reopen_file(path, sphere, t)
    isnan(t) && throw(ArgumentError("the time to restart from is NaN"))
    isfile(path) || throw(ArgumentError(
        "there is no $path to restart; without `restart` a new file is created"))
    h5 = h5open(path, "r+")
    try
        found = read_sphere(h5, path)
        found == sphere || throw(ArgumentError(
            "$path is the file of $found and not of $sphere"))
        datasets = [h5[String(q)] for q in WORLDTUBE_QUANTITIES]
        keep = map(d -> rows_before(d, t), datasets)
        lasts = [n == 0 ? -Inf : d[1, n] for (d, n) in zip(datasets, keep)]
        # Checked before anything is deleted.
        allequal(keep) && allequal(lasts) || throw(ArgumentError(
            "the datasets of $path do not have the same rows before t = $t: " *
            "between $(minimum(keep)) and $(maximum(keep)) of them. A run that " *
            "died while it wrote a row leaves this; restart from a time no " *
            "later than $(minimum(lasts))"))
        foreach(d -> HDF5.set_extent_dims(d, (size(d, 1), keep[1])), datasets)
        flush(h5)
        return WorldtubeFile(h5, datasets, sphere, keep[1], lasts[1])
    catch
        close(h5)
        rethrow()
    end
end

# How many rows of `d` are before `t`, by bisection: the times increase.
function rows_before(d, t)
    lo, hi = 0, size(d, 2)
    while lo < hi
        mid = (lo + hi + 1) ÷ 2
        d[1, mid] < t ? (lo = mid) : (hi = mid - 1)
    end
    return lo
end

function read_sphere(h5, path)
    a = attributes(h5)
    haskey(a, "format") && read(a["format"]) == FILE_FORMAT || throw(ArgumentError(
        "$path is not a worldtube file of this package"))
    version = read(a["version"])
    version == FILE_VERSION || throw(ArgumentError(
        "$path has version $version of the format, and this package reads " *
        "version $FILE_VERSION"))
    return ExtractionSphere(read(a["center"]), read(a["radius"]), read(a["lmax"]))
end

function Base.push!(file::WorldtubeFile, w::WorldtubeModes)
    w.sphere == file.sphere || throw(ArgumentError(
        "these are modes on $(w.sphere), and the file is that of $(file.sphere)"))
    isfinite(w.t) && w.t > file.tlast || throw(ArgumentError(
        "the times of a worldtube file increase: its last row is at " *
        "t = $(file.tlast), and this one is at t = $(w.t)"))
    n = file.nrows + 1
    row = Vector{Float64}(undef, ncolumns(file.sphere))
    row[1] = w.t
    for (q, d) in enumerate(file.datasets)
        row[2:end] = reinterpret(Float64, view(w.modes, :, q))
        HDF5.set_extent_dims(d, (length(row), n))
        d[:, n] = row
    end
    flush(file.h5)
    file.nrows, file.tlast = n, w.t
    return file
end

Base.close(file::WorldtubeFile) = close(file.h5)

"""
    WorldtubeSeries

What [`read_worldtube`](@ref) returns: the `sphere`, the times `t`, and
`modes[k, q, n]`, mode `k` of `WORLDTUBE_QUANTITIES[q]` at `t[n]`.
`series[n]` is the [`WorldtubeModes`](@ref) of one time and `series[:lapse]` a
view of one quantity, modes by times.
"""
struct WorldtubeSeries
    sphere::ExtractionSphere
    t::Vector{Float64}
    modes::Array{ComplexF64,3}
end

Base.length(s::WorldtubeSeries) = length(s.t)
Base.getindex(s::WorldtubeSeries, n::Integer) =
    WorldtubeModes(s.t[n], s.sphere, s.modes[:, :, n])
Base.getindex(s::WorldtubeSeries, name::Symbol) = view(s.modes, :, quantity_index(name), :)

"""
    read_worldtube(path; rows = :) -> WorldtubeSeries

Read a worldtube file, or the range `rows` of its rows. The rows are those that
every dataset has: a run that died while it wrote one leaves a last row that
only some have, which is left out with a warning.
"""
function read_worldtube(path::AbstractString; rows=Colon())
    return open_series(path) do sphere, n, read_rows
        range = rows === Colon() ? (1:n) : UnitRange{Int}(rows)
        checkbounds(Bool, 1:n, range) || throw(ArgumentError(
            "$path has $n rows, and rows $range were asked for"))
        return read_rows(range)
    end
end

# `f(sphere, n, read_rows)` with the worldtube file open: `n` complete rows, of
# which `read_rows(range)` reads some into a `WorldtubeSeries`.
function open_series(f, path::AbstractString)
    isfile(path) || throw(ArgumentError("there is no worldtube file $path"))
    return h5open(path, "r") do h5
        sphere = read_sphere(h5, path)
        datasets = [h5[String(q)] for q in WORLDTUBE_QUANTITIES]
        n, nmax = extrema(d -> size(d, 2), datasets)
        n == nmax || @warn "the last rows of $path are incomplete and left out" n nmax
        return f(sphere, n, range -> read_rows(path, sphere, datasets, range))
    end
end

function read_rows(path, sphere, datasets, range)
    t = Vector{Float64}(undef, length(range))
    modes = Array{ComplexF64}(undef, (lmax(sphere) + 1)^2, length(datasets), length(range))
    for (q, d) in enumerate(datasets)
        block = d[:, range]
        q == 1 && (t .= view(block, 1, :))
        t == view(block, 1, :) || throw(ArgumentError(
            "the datasets $(WORLDTUBE_QUANTITIES[1]) and " *
            "$(WORLDTUBE_QUANTITIES[q]) of $path have different times"))
        modes[:, q, :] = reinterpret(ComplexF64, block[2:end, :])
    end
    return WorldtubeSeries(sphere, t, modes)
end
