# Analytic providers: any metric of SpacetimeMetrics, with its derivatives by
# that package's automatic differentiation.

module GravitationalWaveExtractionSpacetimeMetricsExt

using SpacetimeMetrics: AbstractMetric, dmetric, ddmetric
using StaticArrays
using GravitationalWaveExtraction
import GravitationalWaveExtraction: analytic_provider

struct AnalyticProvider{O,M<:AbstractMetric}
    metric::M
    t::Float64
end

function analytic_provider(m::AbstractMetric, t::Real; order::Integer=1)
    order in (1, 2) || throw(ArgumentError(
        "a provider has first derivatives (order = 1) or first and second ones " *
        "(order = 2), got order = $order"))
    return AnalyticProvider{Int(order),typeof(m)}(m, t)
end

(p::AnalyticProvider)(xs::AbstractArray{<:SVector{3}}) = map(x -> jet(p, x), xs)

# SpacetimeMetrics has `dg[a, b, c] = ∂_c g_ab` with `c = 1` the time.
const SPACE = SVector(2, 3, 4)

function jet(p::AnalyticProvider{1}, x)
    g, dg = dmetric(p.metric, SVector(p.t, x...))
    return MetricJet1(g, dg[:, :, SPACE], dg[:, :, 1])
end

function jet(p::AnalyticProvider{2}, x)
    g, dg, ddg = ddmetric(p.metric, SVector(p.t, x...))
    return MetricJet2(g, dg[:, :, SPACE], dg[:, :, 1], ddg[:, :, SPACE, SPACE],
                      ddg[:, :, SPACE, 1])
end

end # module GravitationalWaveExtractionSpacetimeMetricsExt
