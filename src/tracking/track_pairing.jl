using Hungarian: hungarian

"""Default gate in μm."""
const DEFAULT_GATE = 5.0

# Limit both costs and counts to the same inclusive frame window. Empty
# ranges denote tracks that do not participate in this evaluation.
function indices_in(t::Trajectory, lo, hi)
    return searchsortedfirst(t.frames, lo):searchsortedlast(t.frames, hi)
end

function separation(a, i, b, j)
    dx, dy = a.x[i] - b.x[j], a.y[i] - b.y[j]
    if a.z === nothing
        return hypot(dx, dy)
    end
    return hypot(dx, dy, a.z[i] - b.z[j])
end

"""
    track_distance(a, b, lo, hi, gate; errors=nothing)

Sum the capped Euclidean distances over the union of occupied frames.
An empty track is represented by `nothing`. Optionally collect the
uncapped distances strictly below the gate for the chosen pairs.
"""
function track_distance(a, b, lo, hi, gate; errors = nothing)
    if a === nothing
        return b === nothing ? 0.0 : length(indices_in(b, lo, hi)) * gate
    elseif b === nothing
        return length(indices_in(a, lo, hi)) * gate
    end
    is_3d(a) == is_3d(b) || throw(ArgumentError("Cannot compare 2D and 3D tracks"))

    # Merge the sorted frame lists. Start with one penalty per detection.
    # A shared frame replaces two penalties with one capped distance.
    ia, ib = indices_in(a, lo, hi), indices_in(b, lo, hi)
    penalties = length(ia) + length(ib)
    distance = 0.0
    i, j = first(ia), first(ib)
    while i <= last(ia) && j <= last(ib)
        if a.frames[i] < b.frames[j]
            i += 1
        elseif a.frames[i] > b.frames[j]
            j += 1
        else
            penalties -= 1
            d = separation(a, i, b, j)
            if d < gate
                penalties -= 1
                distance += d
                errors === nothing || push!(errors, d)
            end
            i += 1
            j += 1
        end
    end
    # Multiplying once also keeps an entirely out-of-gate pair exactly
    # tied with the empty track when the gate is not exactly representable.
    return distance + penalties * gate
end

"""
    optimal_pairing(gt, est, lo, hi, gate)

Return the estimate index for each reference (zero for an empty partner).
"""
function optimal_pairing(gt, est, lo, hi, gate)
    n, m = length(gt), length(est)
    isempty(est) && return zeros(Int, n)

    # Supplementary Note 3 extends the estimates with n empty tracks,
    # even if there are already more estimates than references.
    cost = Matrix{Float64}(undef, n, m + n)
    for i in eachindex(gt)
        for j in eachindex(est)
            cost[i, j] = track_distance(gt[i], est[j], lo, hi, gate)
        end
        cost[i, (m + 1):end] .= track_distance(gt[i], nothing, lo, hi, gate)
    end
    assignment, _ = hungarian(cost)
    for (i, j) in enumerate(assignment)
        # A real track tied with an empty one contributes no evidence
        # toward the objective. Leave it spurious regardless of column order.
        if cost[i, j] >= cost[i, end]
            assignment[i] = 0
        end
    end
    return assignment
end
