# A metric whose type hides what it is, so that SpacetimeMetrics' second derivatives
# and its Riemann tensor compile once for the whole suite and not once for each type
# of metric: 25 and 55 seconds the first time, 4 and 4 for each metric after it.

using SpacetimeMetrics: SpacetimeMetrics, AbstractMetric
using StaticArrays: SMatrix, SVector

struct OpaqueMetric <: AbstractMetric
    metric::Any
end

function SpacetimeMetrics.metric(o::OpaqueMetric, p::AbstractVector)
    q = SVector{4}(p)
    return SpacetimeMetrics.metric(o.metric, q)::SMatrix{4,4,eltype(q),16}
end
