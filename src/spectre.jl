# Worldtube files for SpECTRE's characteristic code, in its "metric nodal" format.
# `CODE.md`, "SpECTRE's worldtube file", has the format and where it comes from.

# The nodes and weights of Gauss–Legendre quadrature with `n` points on [−1, 1],
# the nodes ascending: Newton's iteration on `P_n` from Tricomi's estimate of its
# roots. Only the half with `x ≥ 0` is computed, so that they are symmetric.
function gauss_legendre(n::Integer)
    n ≥ 1 || throw(ArgumentError("a quadrature has at least one node, got n = $n"))
    x, w = zeros(n), zeros(n)
    for i in 1:((n + 1) ÷ 2)
        z = (1 - (1 - 1 / n) / (8 * n^2)) * cospi((4i - 1) / (4n + 2))
        2i == n + 1 && (z = 0.0)
        for _ in 1:10
            p, dp = legendre(n, z)
            step = p / dp
            z -= step
            abs(step) ≤ eps() && break
        end
        _, dp = legendre(n, z)
        x[i], x[n + 1 - i] = -z, z
        w[i] = w[n + 1 - i] = 2 / ((1 - z^2) * dp^2)
    end
    return x, w
end

# `P_n(x)` and `P_n′(x)`, `n ≥ 1`, by the three-term recurrence.
function legendre(n, x)
    p0, p1 = one(x), x
    for k in 2:n
        p0, p1 = p1, ((2k - 1) * x * p1 - (k - 1) * p0) / k
    end
    return p1, n * (p0 - x * p1) / (1 - x^2)
end

const SPECTRE_LMAX = 4:32

function check_spectre_lmax(L)
    L in SPECTRE_LMAX || throw(ArgumentError(
        "SpECTRE documents its nodal worldtube files for an LMax from " *
        "$(first(SPECTRE_LMAX)) to $(last(SPECTRE_LMAX)), got lmax = $L; the lmax of " *
        "the file may differ from the sphere's"))
    return Int(L)
end

# The angles of SpECTRE's points, in the order of a row: `φ` runs first.
function spectre_angles(L::Integer)
    x, _ = gauss_legendre(L + 1)
    nφ = 2L + 1
    θ = [acos(-x[i]) for _ in 1:nφ, i in 1:(L + 1)]
    φ = [2π * (j - 1) / nφ for j in 1:nφ, _ in 1:(L + 1)]
    return vec(θ), vec(φ)
end

"""
    spectre_points(sphere; lmax = the sphere's) -> Vector{SVector{3,Float64}}

The Cartesian points of `sphere` at which a file for SpECTRE of the given `lmax` has
its values, in the order of a row: Gauss–Legendre in `cos θ` from the north pole on,
equally spaced in `φ` from `φ = 0`, and **`φ` runs first**. SpECTRE's
`WriteCceWorldtubeCoordsToFile` writes the same points for a sphere about the origin.
"""
function spectre_points(sphere::ExtractionSphere; lmax::Integer=lmax(sphere))
    θ, φ = spectre_angles(check_spectre_lmax(lmax))
    return [sphere.center + sphere.radius *
            SVector(sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ)) for (θ, φ) in zip(θ, φ)]
end

# SpECTRE's dataset of each quantity that it reads. The time components of the
# metric are not among them: the lapse and the shift stand for them.
const SPECTRE_DATASETS = Pair{Symbol,String}[
    [Symbol(p, "g_", ij) => "$(P)g$ij.dat" for (p, P) in (("", ""), ("dr_", "Dr"), ("dt_", "Dt"))
     for ij in ("xx", "xy", "xz", "yy", "yz", "zz")];
    [Symbol(p, "shift_", i) => "$(P)Shift$i.dat"
     for (p, P) in (("", ""), ("dr_", "Dr"), ("dt_", "Dt")) for i in ("x", "y", "z")];
    [Symbol(p, "lapse") => "$(P)Lapse.dat"
     for (p, P) in (("", ""), ("dr_", "Dr"), ("dt_", "Dt"))]]

# The columns' names. SpECTRE counts them and does not read them.
spectre_legend(L) =
    ["time"; ["Phi_$(j)_Theta_$i" for i in 0:L for j in 0:(2L)]]

"""
    spectre_filename(prefix, radius)

The file name `<prefix>CceRXXXX.h5` from which SpECTRE reads the worldtube's radius,
`XXXX` the radius with at least four digits before the decimal point, which appears
only if the radius is not an integer.
"""
function spectre_filename(prefix::AbstractString, radius::Real)
    digits = isinteger(radius) ? string(Int(radius)) : string(Float64(radius))
    whole = first(split(digits, '.'))
    return string(prefix, "CceR", '0'^max(0, 4 - length(whole)), digits, ".h5")
end

# The radius that SpECTRE reads off a file name (`get_text_radius` and `std::stod`):
# the number that begins after the last `R`, or `nothing`.
function radius_in_name(name)
    m = match(r"R\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)[^R]*\.h5$", name)
    return m === nothing ? nothing : parse(Float64, m[1])
end

function check_spectre_name(path, sphere)
    name = basename(path)
    findfirst(".h5", name) == (lastindex(name) - 2):lastindex(name) || throw(ArgumentError(
        "SpECTRE opens a file only if its name has \".h5\" at the end and nowhere " *
        "else, got $name"))
    r = radius_in_name(name)
    r === nothing || r == sphere.radius || throw(ArgumentError(
        "SpECTRE takes the worldtube's radius from the file's name, and from $name it " *
        "would take $r instead of $(sphere.radius); `spectre_filename` makes a name"))
    return nothing
end

"""
    SpectreFile

A worldtube file for SpECTRE open for writing, from [`open_spectre`](@ref).
`push!(file, modes)` appends the [`WorldtubeModes`](@ref) of one time and flushes;
`close(file)` closes it.
"""
mutable struct SpectreFile
    const h5::HDF5.File
    const datasets::Vector{HDF5.Dataset}
    const quantities::Vector{Int}       # their columns in a `WorldtubeModes`
    const sphere::ExtractionSphere
    const reY::Matrix{Float64}          # the harmonics at SpECTRE's points
    const imY::Matrix{Float64}
    nrows::Int
    tlast::Float64
end

"""
    open_spectre(path, sphere; lmax = the sphere's) -> SpectreFile
    open_spectre(f, path, sphere; lmax)

Make a new worldtube file of `sphere` for SpECTRE's `PreprocessCceWorldtube`, in its
`MetricNodal` format. The second form calls `f(file)` and closes the file whatever
happens. An existing file is an error, and there is no restart: the file is made again
from the package's own.

`lmax` is SpECTRE's `LMax`, from 4 to 32. SpECTRE forms products of the fields on this
grid without a finer one, so a larger `lmax` than the sphere's makes their aliasing
smaller; a smaller one leaves the modes above it to alias.

If the file's name has a radius where SpECTRE looks for one it has to be the sphere's;
[`spectre_filename`](@ref) makes such a name. Without one, SpECTRE has to be told the
radius in its input file.
"""
function open_spectre(path::AbstractString, sphere::ExtractionSphere;
                      lmax::Integer=lmax(sphere))
    L = check_spectre_lmax(lmax)
    check_spectre_name(path, sphere)
    ispath(path) && throw(ArgumentError("$path exists; delete it first to make it again"))
    Y = mode_matrix(0, sphere.grid.lmax, spectre_angles(L)...)
    legend = spectre_legend(L)
    ncol = length(legend)
    # Few rows a chunk, as SpECTRE reads complete rows.
    chunk = (ncol, max(1, 4096 ÷ ncol))
    h5 = h5open(path, "cw")
    try
        datasets = map(SPECTRE_DATASETS) do (_, name)
            d = create_dataset(h5, name, datatype(Float64),
                               dataspace((ncol, 0); max_dims=(ncol, -1)); chunk)
            write_ascii_attribute(d, "Legend", legend)
            d
        end
        flush(h5)
        return SpectreFile(h5, datasets, quantity_index.(first.(SPECTRE_DATASETS)), sphere,
                           real(Y), imag(Y), 0, -Inf)
    catch
        close(h5)
        rethrow()
    end
end

function open_spectre(f, path::AbstractString, sphere::ExtractionSphere; kw...)
    file = open_spectre(path, sphere; kw...)
    try
        return f(file)
    finally
        close(file)
    end
end

# A vector of strings of variable length in ASCII. HDF5.jl declares its strings to be
# UTF-8, which SpECTRE refuses.
function write_ascii_attribute(parent, name, strings::Vector{String})
    type = HDF5.Datatype(HDF5.API.h5t_copy(HDF5.API.H5T_C_S1))
    HDF5.API.h5t_set_size(type, HDF5.API.H5T_VARIABLE)
    HDF5.API.h5t_set_cset(type, HDF5.API.H5T_CSET_ASCII)
    attribute = create_attribute(parent, name, type, dataspace((length(strings),)))
    GC.@preserve strings begin
        pointers = [Base.unsafe_convert(Cstring, s) for s in strings]
        HDF5.API.h5a_write(attribute, type, pointers)
    end
    close(attribute)
    close(type)
    return nothing
end

function Base.push!(file::SpectreFile, w::WorldtubeModes)
    w.sphere == file.sphere || throw(ArgumentError(
        "these are modes on $(w.sphere), and the file is that of $(file.sphere)"))
    isfinite(w.t) && w.t > file.tlast || throw(ArgumentError(
        "SpECTRE needs times that increase: the file's last row is at " *
        "t = $(file.tlast), and this one is at t = $(w.t)"))
    # The fields are real: the imaginary part of the sum over the modes is rounding.
    f = w.modes[:, file.quantities]
    values = file.reY * real(f) - file.imY * imag(f)
    n = file.nrows + 1
    row = Vector{Float64}(undef, 1 + size(values, 1))
    row[1] = w.t
    for (q, d) in enumerate(file.datasets)
        row[2:end] = view(values, :, q)
        HDF5.set_extent_dims(d, (length(row), n))
        d[:, n] = row
    end
    flush(file.h5)
    file.nrows, file.tlast = n, w.t
    return file
end

Base.close(file::SpectreFile) = close(file.h5)

"""
    write_spectre(path, series::WorldtubeSeries; lmax) -> path
    write_spectre(path, worldtube_path; lmax) -> path

Write all of `series`, or of the package's worldtube file at `worldtube_path`, to a new
worldtube file for SpECTRE at `path`; see [`open_spectre`](@ref). The second form reads
a few rows at a time.
"""
function write_spectre(path::AbstractString, series::WorldtubeSeries; kw...)
    open_spectre(path, series.sphere; kw...) do file
        foreach(n -> push!(file, series[n]), 1:length(series))
    end
    return path
end

function write_spectre(path::AbstractString, worldtube_path::AbstractString; kw...)
    open_series(worldtube_path) do sphere, n, read_rows
        open_spectre(path, sphere; kw...) do file
            for range in Iterators.partition(1:n, 64)
                series = read_rows(range)
                foreach(k -> push!(file, series[k]), 1:length(series))
            end
        end
    end
    return path
end
