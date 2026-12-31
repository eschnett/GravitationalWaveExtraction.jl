# Compare the points of this package's files for SpECTRE with SpECTRE's own, in order:
#
#     WriteCceWorldtubeCoordsToFile -r 100 -L 12 -o points.txt
#     julia --project=test scripts/check_spectre_points.jl points.txt 100 12
#
# The exit status says whether they agree to 10⁻¹² of the radius.

using LinearAlgebra
using StaticArrays
using GravitationalWaveExtraction

# The largest distance between a point of the file and ours in the same place.
function check_points(path, radius, lmax)
    theirs = [SVector{3}(parse.(Float64, split(line))) for line in eachline(path)
              if !isempty(strip(line))]
    ours = spectre_points(ExtractionSphere((0.0, 0.0, 0.0), radius, lmax))
    length(theirs) == length(ours) || error(
        "$path has $(length(theirs)) points, and LMax = $lmax has $(length(ours))")
    return maximum(norm.(theirs .- ours))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 3 || error("usage: check_spectre_points.jl FILE RADIUS LMAX")
    radius, lmax = parse(Float64, ARGS[2]), parse(Int, ARGS[3])
    distance = check_points(ARGS[1], radius, lmax)
    agree = distance < 1e-12 * radius
    println(agree ? "the points agree in order" : "THE POINTS OR THEIR ORDER DIFFER",
            "; largest distance $distance at radius $radius")
    exit(agree ? 0 : 1)
end
