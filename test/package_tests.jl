# The scaffolding: the package loads what the design needs, and the transforms
# work through it alone.

using AbstractSphericalHarmonics
using Random
using SpacetimeMetrics: Minkowski, metric
using StaticArrays
using Test
using GravitationalWaveExtraction

@testset "The public names are the ones designed" begin
    # Guards against a helper becoming public interface before a step designs
    # it, and against an export of a name that does not exist.
    public = [:GravitationalWaveExtraction, :ExtractionSphere, :MetricJet1, :MetricJet2,
              :metric_time_derivative, :analytic_provider, :WorldtubeValues,
              :WorldtubeSample, :sample, :WORLDTUBE_QUANTITIES, :WorldtubeModes,
              :worldtube_modes, :WorldtubeFile, :WorldtubeSeries, :open_worldtube,
              :read_worldtube, :psi4, :Psi4Modes, :psi4_modes, :ADMIntegrals,
              :adm_integrals, :RadiatedIntegrals, :radiated_flux, :SpectreFile,
              :open_spectre, :write_spectre, :spectre_points, :spectre_filename,
              :BONDI_QUANTITIES, :BondiWorldtube, :bondi_worldtube, :bondi_modes,
              :NullCone, :ConeFilter, :ConeFields, :solve_cone, :filter_cone,
              :WorldtubeSource, :FileSource, :ProviderSource, :ConeGauge,
              :WorldtubeGauge, :SolvedCone, :CharacteristicEvolution, :evolve!,
              :inverse_cubic, :save_checkpoint, :load_checkpoint,
              :PartiallyFlatGauge, :flatten_scri, :SCRI_QUANTITIES, :ScriObserver,
              :ScriWaveform, :waveform, :bianchi_residuals, :WaveformFile,
              :open_waveform, :read_waveform, :StridedSource, :extract_waveform]
    @test issetequal(names(GravitationalWaveExtraction), public)
    @test all(name -> isdefined(GravitationalWaveExtraction, name), public)
end

@testset "Loading the package loads the EquiangularGrid backend" begin
    # Guards against the package dropping FastSphericalHarmonics, which looks
    # unused: every transform would then fail with "No transform backend
    # loaded" in a session that does not load it itself, as this file does not.
    @test Base.get_extension(AbstractSphericalHarmonics,
                             :AbstractSphericalHarmonicsFastSphericalHarmonicsExt) !== nothing
    @test ash_grid_size(EquiangularGrid(4)) == (5, 9)
end

@testset "A band-limited field of spin $s survives the round trip" for s in -2:2
    # Guards against a backend that loses modes at the band limit or for one
    # spin weight: every mode |s| ≤ l ≤ lmax is excited.
    grid = EquiangularGrid(16)
    rng = Xoshiro(1000 + s)
    flm = zeros(ComplexF64, ash_nmodes(grid))
    for l in abs(s):16, m in (-l):l
        flm[ash_mode_index(grid, s, l, m)] = randn(rng, ComplexF64)
    end
    f = ash_evaluate(grid, flm, s)
    @test f isa Matrix{ComplexF64}
    err = maximum(abs, ash_transform(grid, f, s) - flm)
    @info "round trip" s err
    @test err < 1e-13
end

@testset "The signature is (−+++)" begin
    # Guards the tests' source of metrics: every sign in CODE.md assumes it.
    @test metric(Minkowski(), SVector(0.0, 1.0, 2.0, 3.0)) ==
          SMatrix{4,4}(-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1)
end
