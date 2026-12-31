# The hierarchy of hypersurface equations against the null cone followed out to scri⁺, on
# exact nonlinear metrics, at more resolutions than the test suite has, and its cost.
# `CODE.md`, "What was measured of the hierarchy", has the output.
#
#     julia --project=test --threads=6 scripts/check_cone.jl [accuracy] [cost]
#
# The reference follows its rays on all threads. The cost is the hierarchy's on one: run
# it alone, on a quiet machine.

using LinearAlgebra
using SpacetimeMetrics
using StaticArrays
using GravitationalWaveExtraction
using GravitationalWaveExtraction: evaluate, integrate_conjugate, transform

include("../test/helpers/cone_volume.jl")

const HOLE =
    translate(boost(rotate(KerrSchild(1.0, 0.8), 0.3, 0.7, 0.2), SVector(0.3, 0.1, -0.2)),
              SVector(0.0, 1.0, -2.0, 0.5))
const CASES = [
    ("flat space on the cones of a wavy surface", Minkowski(), wavy_surface, 0.7),
    ("a spinning, boosted, displaced hole at 12 M", HOLE,
     coordinate_sphere(ExtractionSphere((0.5, -0.25, 1.0), 12.0, 4)), 0.5),
    ("the bouncing hole at 15 M", bouncing(),
     coordinate_sphere(ExtractionSphere((0, 0, 0), 15.0, 4)), 7.0)]

function accuracy(; reference=32)
    for (name, metric, surface, u) in CASES
        volume = cone_volume(metric, surface, u, reference)
        println("\n", name, "\n  lmax   n  |J|      β       Q       U       W       H")
        for (lmax, n) in [[(l, 16) for l in (8, 12, 16, 20, 24, 28, 32)];
                          [(32, n) for n in (5, 6, 8, 10, 12, 20)]]
            cone = NullCone(lmax, n; filter=nothing)
            data = at_y(volume, cone.radial.y, lmax)
            errs = cone_errors(solve_cone(cone, data.J; boundary(data)...), data)
            short(x) = rpad(round(x; sigdigits=2), 8)
            println("  ", lpad(lmax, 4), lpad(n, 4), "  ", short(maximum(abs, data.J)),
                    short.(values(errs))...)
        end
    end
end

fastest(f, n) = minimum(@elapsed(f()) for _ in 1:n)

function cost()
    println("\n  lmax   n   solve_cone   transforms   H's systems   allocated")
    metric = LinearizedBondi(; amplitude=1e-2, ν=0.8)
    for lmax in (16, 20, 24), n in (12, 16, 20)
        cone = NullCone(lmax, n)
        ns = ExtractionSphere((0, 0, 0), 1.0, lmax).normals
        e = [bondi_exact(metric, 0.3, y == 1 ? 1e100 : 30 / (1 - y), x)
             for x in ns, y in cone.radial.y]
        J, e1 = getfield.(e, :J), e[:, :, 1]
        kw = (; R=fill(15.0, size(ns)), ∂uR=zeros(size(ns)), β=getfield.(e1, :β),
              Q=getfield.(e1, :Q), U=getfield.(e1, :U), W=getfield.(e1, :W),
              H=getfield.(e1, :Hr))
        solve_cone(cone, J; kw...)
        total = fastest(() -> solve_cone(cone, J; kw...), 20)
        f = J[:, :, 1]
        flm = transform(cone.grid, f, 2)
        there = fastest(() -> transform(cone.grid, f, 2), 300)
        back = fastest(() -> evaluate(cone.grid, flm, 2), 300)
        # 12 transforms and 17 back for every sphere, and one each to filter H.
        transforms = n * (13there + 18back)
        systems = fastest(() -> integrate_conjugate(cone, J, J, J, kw.H), 20)
        bytes = @allocated solve_cone(cone, J; kw...)
        ms(x) = lpad(string(round(1e3x; digits=1), " ms"), 12)
        println("  ", lpad(lmax, 4), lpad(n, 4), ms(total), " ", ms(transforms), "  ",
                ms(systems), "  ", lpad(round(Int, bytes / 1e6), 7), " MB")
    end
end

const PARTS = isempty(ARGS) ? ["accuracy", "cost"] : ARGS
"accuracy" in PARTS && accuracy()
"cost" in PARTS && cost()
