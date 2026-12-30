# The test suite. With no arguments it runs every file of `TEST_FILES`; with
# test file names as arguments it runs those:
#
#     julia --project=test test/runtests.jl conventions_tests

using Test

# Every test file, in the order they run. Each runs on its own.
const TEST_FILES = ["package_tests", "conventions_tests", "sample_tests",
                    "modes_tests", "file_tests", "psi4_tests", "adm_tests",
                    "radiation_tests", "spectre_tests",
                    "bondi_tests", "cone_tests", "hypersurface_tests",
                    "evolution_tests", "scri_tests"]

const UNKNOWN = setdiff(ARGS, TEST_FILES)
isempty(UNKNOWN) || throw(ArgumentError(
    "no test file is called $(join(UNKNOWN, ", ")); the suite takes test file " *
    "names without `.jl`, and there are $(join(TEST_FILES, ", "))"))
const SELECTED = isempty(ARGS) ? TEST_FILES : filter(in(ARGS), TEST_FILES)

@info "Running $(length(SELECTED)) test file(s) on $(Threads.nthreads()) thread(s)"

@testset "TreeWaveExtract.jl" begin
    @testset "Every test file is listed" begin
        # A file that `TEST_FILES` does not name never runs, and nothing else
        # would notice.
        ondisk = [first(splitext(f)) for f in readdir(@__DIR__) if endswith(f, "_tests.jl")]
        @test issetequal(ondisk, TEST_FILES)
    end
    for file in SELECTED
        @testset "$file" begin
            include("$file.jl")
        end
    end
end
