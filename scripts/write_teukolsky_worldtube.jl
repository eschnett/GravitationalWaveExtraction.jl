# Write the Teukolsky wave's worldtubes, from the analytic provider, in this package's
# format and in SpECTRE's:
#
#     julia --project=test scripts/write_teukolsky_worldtube.jl DIRECTORY
#
# makes `TeukolskyR0050.h5` and `TeukolskyCceR0050.h5` in DIRECTORY, and the same for
# `R = 100`. Existing files are an error.

include("teukolsky_run.jl")

function write_worldtubes(directory; radii=RADII, times=worldtube_times)
    mkpath(directory)
    for R in radii
        sphere = ExtractionSphere((0.0, 0.0, 0.0), R, SPHERE_LMAX)
        ours = joinpath(directory, "TeukolskyR$(lpad(R, 4, '0')).h5")
        open_worldtube(ours, sphere) do file
            for t in times(R)
                provider = analytic_provider(WAVE, float(t))
                push!(file, worldtube_modes(sample(provider, sphere, t)))
            end
        end
        spectre = write_spectre(spectre_filename(joinpath(directory, "Teukolsky"), R), ours;
                                lmax=SPECTRE_FILE_LMAX)
        println("R = $R: ", length(times(R)), " rows from t = ", float(first(times(R))),
                " to ", float(last(times(R))))
        foreach(p -> println("  ", p, ", ", round(filesize(p) / 1e6; digits=1), " MB"),
                (ours, spectre))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: write_teukolsky_worldtube.jl DIRECTORY")
    write_worldtubes(ARGS[1])
end
