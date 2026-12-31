# The test files and the tier of each ("Tests" in CODE.md, TreeAMR's
# TESTING.md for the rules). Every test file runs on its own after the
# helper files, so any split of them over processes is a correct one: the
# weights below only balance it. The split itself is the shared module's
# (`suite_plan` in TreeAMR's `test/shared/TreeTests.jl`).

# The helper files every test process includes, in this order. A
# definition that a second test file uses goes into one of them. Those
# that need another include it themselves if it is not there yet, for the
# scripts that take them one by one.
const TEST_HELPERS = ["helpers/comparisons.jl",
                      "helpers/opaque.jl",
                      "helpers/teukolsky.jl",
                      "helpers/psi4_cases.jl",
                      "helpers/bondi_solutions.jl",
                      "helpers/null_cone.jl",
                      "helpers/cone_volume.jl",
                      "helpers/evolution_cases.jl",
                      "helpers/scri_cases.jl"]

# Every test file, one line each, in the order a single process runs them,
# each a `testfile`: its seconds alone at one thread in the first tier
# that runs it, and that tier if it is not the quick one. A file in the quick
# tier may still leave testsets to the gate (`@tier`, `@tier_each`). The
# seconds are the laptop's (one process a file, 2026-12-30).
const TEST_FILES = [testfile("package_tests", 5),
                    testfile("conventions_tests", 7),
                    testfile("sample_tests", 40),
                    testfile("modes_tests", 10),
                    testfile("file_tests", 12),
                    testfile("psi4_tests", 80),
                    testfile("riemann_tests", 180, :gate),
                    testfile("adm_tests", 8),
                    testfile("radiation_tests", 6),
                    testfile("spectre_tests", 15),
                    testfile("bondi_tests", 30),
                    testfile("cone_tests", 10),
                    testfile("hypersurface_tests", 50),
                    testfile("evolution_tests", 65),
                    testfile("scri_tests", 85)]
