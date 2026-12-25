using LinearAlgebra: norm
using Statistics: mean, std

"""
    TrackingMetrics

Tracking scores from Supplementary Note 3 (doi:10.1038/nmeth.2808).

- `α` is the fraction of the cost of missing all reference positions saved
  by the optimal assignment. `β` also penalizes positions in unpaired estimates.
- `TP`, `FN`, `FP` count matched, missed and extra positions. `JSC` is the
  fraction matched among all three counts. The corresponding track measures
  are `TP_θ`, `FN_θ`, `FP_θ`, and `JSC_θ`.
- `RMSE`, `min_error`, `max_error` and `SD` describe the Euclidean errors of
  matched positions in μm. `SD` is the population standard deviation.
- `RMSE_θ` is an additional, equally weighted mean of the per-track RMSEs.

All five error statistics are `NaN` if no positions matched.
"""
struct TrackingMetrics
    α::Float64
    β::Float64
    JSC::Float64
    JSC_θ::Float64
    RMSE::Float64
    RMSE_θ::Float64
    min_error::Float64
    max_error::Float64
    TP::Int
    FN::Int
    FP::Int
    TP_θ::Int
    FN_θ::Int
    FP_θ::Int
    SD::Float64
end

# Older callers supplying the original 14 fields have no SD measurement.
TrackingMetrics(values::Vararg{Any, 14}) = TrackingMetrics(values..., NaN)

function Base.show(io::IO, m::TrackingMetrics)
    r(x) = round(x; digits = 4)
    println(io, "TrackingMetrics:")
    println(io, "  Quality:  α = $(r(m.α)),  β = $(r(m.β))")
    println(io, "  Jaccard:  JSC = $(r(m.JSC)),  JSC_θ = $(r(m.JSC_θ))")
    if m.TP == 0
        println(io, "  Localization errors unavailable (no matched positions)")
    else
        println(io, "  RMSE (μm): overall = $(r(m.RMSE)),  per-track = $(r(m.RMSE_θ))")
        println(io, "  Errors (μm): min = $(r(m.min_error)),  max = $(r(m.max_error)),  SD = $(r(m.SD))")
    end
    println(io, "  Counts:   TP = $(m.TP),  FN = $(m.FN),  FP = $(m.FP)")
    return print(io, "  Tracks:   TP_θ = $(m.TP_θ),  FN_θ = $(m.FN_θ),  FP_θ = $(m.FP_θ)")
end

rms(errors) = norm(errors) / sqrt(length(errors))

function score_tracks(gt, est, lo, hi, gate)
    reference_count = sum(t -> length(indices_in(t, lo, hi)), gt)
    estimate_counts = [length(indices_in(t, lo, hi)) for t in est]
    isfinite((reference_count + sum(estimate_counts)) * gate) ||
        throw(ArgumentError("gate is too large for the number of positions"))

    assignment = optimal_pairing(gt, est, lo, hi, gate)
    paired_count = 0
    paired_cost = 0.0
    errors = Float64[]
    track_rmse = Float64[]
    spurious = trues(length(est))
    for (i, j) in enumerate(assignment)
        j == 0 && continue
        spurious[j] = false
        start = length(errors) + 1
        paired_count += length(indices_in(gt[i], lo, hi))
        paired_cost += track_distance(gt[i], est[j], lo, hi, gate; errors)
        push!(track_rmse, rms(@view errors[start:end]))
    end

    # A dummy incurs a gate only where its partner has a position.
    baseline = reference_count * gate
    # Unpaired costs cancel. Multiply the total count once so even a
    # non-binary gate gives exactly one for a perfect assignment.
    gain = max(0.0, paired_count * gate - paired_cost)
    α = gain / baseline
    β = gain / (baseline + sum(estimate_counts[spurious]) * gate)

    TP = length(errors)
    FN, FP = reference_count - TP, sum(estimate_counts) - TP
    TP_θ = count(!iszero, assignment)
    FN_θ, FP_θ = length(gt) - TP_θ, count(spurious)
    JSC = TP / (TP + FN + FP)
    JSC_θ = TP_θ / (TP_θ + FN_θ + FP_θ)

    if isempty(errors)
        rmse = avg_rmse = min_error = max_error = sd = NaN
    else
        rmse, avg_rmse = rms(errors), mean(track_rmse)
        min_error, max_error = extrema(errors)
        sd = std(errors; corrected = false)
    end
    return TrackingMetrics(
        α, β, JSC, JSC_θ, rmse, avg_rmse, min_error,
        max_error, TP, FN, FP, TP_θ, FN_θ, FP_θ, sd
    )
end

"""
    evaluate_tracking(gt, est; gate, frame_range=nothing, dims=nothing)

Compare two `Tracks` collections or two vectors of `Trajectory` using
one-to-one track assignment. Positions match in the same frame at a
Euclidean distance strictly below `gate` in μm. Both collections must
use aligned frame numbers and the same dimensionality by default. Set
`dims=2` to compare x and y only, including for mixed inputs, or `dims=3`
to require depth on every participating track. The time step
`dt` is metadata and does not resample trajectories.

The optional inclusive `frame_range=(first, last)` restricts the entire
evaluation, including unpaired tracks. At least one reference position
is required. Tracks tied with an empty partner are left unpaired.
Ties between real estimates can depend on input order and can change β,
counts and localization errors even when α is unchanged.
See [`TrackingMetrics`](@ref) for the results.

```jldoctest
julia> t = Trajectory(id=1, frames=[1], x=[1.0], y=[0.0], dt=0.01);

julia> evaluate_tracking([t], [t]; gate=0.5).α
1.0
```
"""
function evaluate_tracking(
        gt::Vector{Trajectory}, est::Vector{Trajectory};
        gate = nothing, frame_range::Union{Tuple{Int, Int}, Nothing} = nothing, dims = nothing
    )
    gate isa Real && !(gate isa Bool) ||
        throw(ArgumentError("Supply gate in μm, for example gate = 5 * pixel_size for a five-pixel threshold"))
    gate = Float64(gate)
    isfinite(gate) && gate > 0 || throw(ArgumentError("gate must be finite and positive in μm"))
    lo, hi = isnothing(frame_range) ? (1, typemax(Int)) : frame_range
    1 <= lo <= hi || throw(ArgumentError("frame_range must satisfy 1 ≤ first ≤ last"))
    in_window(t) = !isempty(indices_in(t, lo, hi))
    gt = filter(in_window, gt)
    est = filter(in_window, est)
    isempty(gt) && throw(ArgumentError("Scoring requires a ground-truth position in the frame range"))
    if dims isa Integer && dims == 2
        xy(t) = is_3d(t) ? Trajectory(t.id, t.frames, t.x, t.y, nothing, t.dt) : t
        gt, est = map(xy, gt), map(xy, est)
    elseif isnothing(dims) || (dims isa Integer && dims == 3)
        want_z = dims == 3 || is_3d(first(gt))
        all(t -> is_3d(t) == want_z, Iterators.flatten((gt, est))) ||
            throw(ArgumentError("All tracks must have the requested dimensionality. Use dims=2 for x and y only."))
    else
        throw(ArgumentError("dims must be 2 or 3"))
    end
    return score_tracks(gt, est, lo, hi, gate)
end

function evaluate_tracking(gt::Tracks, est::Tracks; kwargs...)
    return evaluate_tracking(gt.trajectories, est.trajectories; kwargs...)
end
