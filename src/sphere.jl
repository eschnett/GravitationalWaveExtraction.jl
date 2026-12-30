# The extraction spheres. `CODE.md`, "Spheres".

"""
    ExtractionSphere(center, radius, lmax)

The coordinate sphere of the given `radius` about `center`, with an
`EquiangularGrid(lmax)` on it. `points[i, j]` is the Cartesian point at
`(θ_i, φ_j)` and `normals[i, j]` the coordinate unit vector from the centre to
it, both `SVector{3,Float64}`; `θ` runs first.

The sphere stands still: its centre does not depend on time. Two spheres are
equal if centre, radius and `lmax` are.
"""
struct ExtractionSphere
    center::SVector{3,Float64}
    radius::Float64
    grid::EquiangularGrid
    normals::Matrix{SVector{3,Float64}}
    points::Matrix{SVector{3,Float64}}
end

function ExtractionSphere(center, radius::Real, lmax::Integer)
    length(center) == 3 || throw(ArgumentError(
        "a sphere's centre has three Cartesian coordinates, got $(length(center))"))
    all(isfinite, center) || throw(ArgumentError(
        "the sphere's centre has to be finite, got $center"))
    0 < radius < Inf || throw(ArgumentError(
        "the sphere's radius has to be positive and finite, got $radius"))
    lmax ≥ 1 || throw(ArgumentError(
        "lmax = $lmax cannot hold the direction of a sphere's points, whose " *
        "Cartesian components are l = 1; it has to be at least 1"))
    c = SVector{3,Float64}(center)
    grid = EquiangularGrid(Int(lmax))
    normals = map(CartesianIndices(ash_grid_size(grid))) do ij
        θ, φ = ash_point_coord(grid, ij)
        SVector(sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ))
    end
    points = [c + Float64(radius) * n for n in normals]
    return ExtractionSphere(c, Float64(radius), grid, normals, points)
end

lmax(sphere::ExtractionSphere) = sphere.grid.lmax

Base.:(==)(a::ExtractionSphere, b::ExtractionSphere) =
    a.center == b.center && a.radius == b.radius && lmax(a) == lmax(b)
Base.hash(s::ExtractionSphere, h::UInt) =
    hash(s.center, hash(s.radius, hash(lmax(s), hash(:ExtractionSphere, h))))

Base.show(io::IO, s::ExtractionSphere) =
    print(io, "ExtractionSphere(", Tuple(s.center), ", ", s.radius, ", ", lmax(s), ")")
