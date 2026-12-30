# The modes of the worldtube data. `CODE.md`, "The modes of the worldtube data".

# One transform at a time in the whole process, each on one OpenMP thread. The
# backend's plans have work arrays, so two at once return wrong numbers without
# an error. The lock alone is not enough: the backend's OpenMP regions fail when
# they are entered from tasks on several threads, locked or not (`CODE.md`,
# "Known limitations"). OpenMP keeps the thread count per calling thread, so it
# is set before every call. Every transform of this package goes through
# `transform` and `evaluate`.
#
# FFTW is told to plan for one thread as well: a plan for more hands these small
# transforms to other threads and waits for them, ten to fifty times longer than they
# take. The backend makes a plan when it first meets a pair `(s, ℓ_max)`, so this too
# is set before every call.
const TRANSFORM_LOCK = ReentrantLock()

function one_thread()
    ft_set_num_threads(1)
    ft_fftw_plan_with_nthreads(1)
    return nothing
end

function transform(grid, f::AbstractMatrix, s::Integer)
    return @lock TRANSFORM_LOCK begin
        one_thread()
        ash_transform(grid, f, s)
    end
end

function evaluate(grid, flm::AbstractVector, s::Integer)
    return @lock TRANSFORM_LOCK begin
        one_thread()
        ash_evaluate(grid, flm, s)
    end
end

# The matrix that takes the modes of a field of spin `s` to its values at the points
# `(θ[p], φ[p])`: `A[p, l² + l + m + 1] = ₛYₗₘ(θ_p, φ_p)`, zero for `l < |s|`. It is
# for points off the package's grid; on it `evaluate` is faster.
function mode_matrix(s::Integer, lmax::Integer, θ::AbstractVector, φ::AbstractVector)
    length(θ) == length(φ) || throw(ArgumentError(
        "every point has a θ and a φ, got $(length(θ)) of the one and " *
        "$(length(φ)) of the other"))
    A = zeros(ComplexF64, length(θ), (lmax + 1)^2)
    for l in abs(s):lmax, m in (-l):l, p in eachindex(θ, φ)
        A[p, l^2 + l + m + 1] = sYlm(s, l, m, θ[p], φ[p])
    end
    return A
end

const METRIC_COMPONENTS = [("tt", 1, 1), ("tx", 1, 2), ("ty", 1, 3), ("tz", 1, 4),
                           ("xx", 2, 2), ("xy", 2, 3), ("xz", 2, 4), ("yy", 3, 3),
                           ("yz", 3, 4), ("zz", 4, 4)]

# The name of each quantity and how to read it off a `WorldtubeValues`.
const QUANTITY_READERS = Pair{Symbol,Function}[
    [Symbol(p, "g_", ab) => (v -> f(v)[a, b])
     for (p, f) in (("", v -> v.g), ("dr_", v -> v.∂rg), ("dt_", v -> v.∂tg))
     for (ab, a, b) in METRIC_COMPONENTS];
    [:lapse => (v -> v.α), :dr_lapse => (v -> v.∂rα), :dt_lapse => (v -> v.∂tα)];
    [Symbol(p, "shift_", x) => (v -> f(v)[i])
     for (p, f) in (("", v -> v.β), ("dr_", v -> v.∂rβ), ("dt_", v -> v.∂tβ))
     for (i, x) in enumerate("xyz")]]

"""
    WORLDTUBE_QUANTITIES

The names of the 42 real quantities on a worldtube, in the order of the columns
of [`WorldtubeModes`](@ref): `g_tt, g_tx, … g_zz`, their `∂_r` as `dr_g_tt, …`
and `∂_t` as `dt_g_tt, …`; `lapse, dr_lapse, dt_lapse`; and
`shift_x, shift_y, shift_z`, `dr_shift_x, …`, `dt_shift_x, …`, the shift with
its index up. They are also the names of a worldtube file's datasets.
"""
const WORLDTUBE_QUANTITIES = Tuple(first.(QUANTITY_READERS))

function quantity_index(name::Symbol)
    k = findfirst(==(name), WORLDTUBE_QUANTITIES)
    k === nothing && throw(ArgumentError(
        "there is no worldtube quantity `$name`; the names are " *
        join(WORLDTUBE_QUANTITIES, ", ")))
    return k
end

"""
    WorldtubeModes(t, sphere, modes)

The spin-0 modes of the worldtube data at one time: `modes[k, q]` is mode
`k = l² + l + m + 1` of `WORLDTUBE_QUANTITIES[q]`. Indexing with a name, as in
`w[:dr_lapse]`, is a view of that quantity's modes.
"""
struct WorldtubeModes
    t::Float64
    sphere::ExtractionSphere
    modes::Matrix{ComplexF64}
    function WorldtubeModes(t, sphere::ExtractionSphere, modes::AbstractMatrix)
        expected = ((lmax(sphere) + 1)^2, length(WORLDTUBE_QUANTITIES))
        size(modes) == expected || throw(ArgumentError(
            "the modes on a sphere of lmax = $(lmax(sphere)) are a matrix of " *
            "size $expected, modes by quantities, got $(size(modes))"))
        return new(t, sphere, modes)
    end
end

Base.getindex(w::WorldtubeModes, name::Symbol) = view(w.modes, :, quantity_index(name))

"""
    worldtube_modes(s::WorldtubeSample) -> WorldtubeModes

The spin-0 transform of every Cartesian component of the worldtube data. It may
be called from several tasks; the transforms then wait for each other.
"""
function worldtube_modes(s::WorldtubeSample)
    grid = s.sphere.grid
    modes = Matrix{ComplexF64}(undef, (lmax(s.sphere) + 1)^2, length(WORLDTUBE_QUANTITIES))
    f = Matrix{ComplexF64}(undef, size(s.values))
    for (q, (_, read)) in enumerate(QUANTITY_READERS)
        read_quantity!(f, read, s.values)
        modes[:, q] = transform(grid, f, 0)
    end
    return WorldtubeModes(s.t, s.sphere, modes)
end

# A function barrier: `read` is not inferred in the loop above.
read_quantity!(f, read::F, values) where {F} = map!(v -> complex(read(v)), f, values)
