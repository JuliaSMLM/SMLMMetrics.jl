using Test, SMLMMetrics

# Supplementary Note 3, figures N1–N10 and Table N1, doi:10.1038/nmeth.2808.
# Reconstruct the offsets and frame support, translating the two reference
# paths apart. Use 1 μm per pixel so errors have the printed numerical scale.
function path(id, frames, dx, dy)
    return Trajectory(;
        id, frames = collect(frames), x = 20.0 .* frames .+ dx,
        y = Float64.(dy), dt = 1.0
    )
end

red = path(1, 1:5, zeros(5), zeros(5))
green = path(2, 1:5, zeros(5), fill(50.0, 5))
near = path(1, 1:5, [-2, -3, 1, 3, -4], [3, 1, -1, -2, -1])
outside = path(1, 1:5, [-2, -3, 1, 7, -4], [3, 1, -1, -2, -1])
late = path(1, 2:6, [-3, 1, 7, -4, 5], [1, -1, -2, -1, -10])
second = path(2, 1:5, [-2, 0, -2, -2, 1], [47, 52, 48, 52, 52])
left = path(2, 1:2, [-2, 2], [47, 52])
right = path(3, 3:5, [-2, -2, 1], [48, 52, 52])
mixed1 = path(1, 1:6, [-2, 2, 1, 7, -4, 5], [47, 52, -1, -2, -1, -10])
mixed2 = path(2, 2:5, [-3, -2, -2, 1], [1, 48, 52, 52])

# Inputs, quality scores, position counts and Jaccard, track counts and
# Jaccard, then the four localization measures (RMSE, min, max, SD).
cases = [
    ([red], Trajectory[], 0.0, 0.0, (0, 5, 0), 0.0, (0, 1, 0), 0.0, (NaN, NaN, NaN, NaN)),
    ([red], [red], 1.0, 1.0, (5, 0, 0), 1.0, (1, 0, 0), 1.0, (0.0, 0.0, 0.0, 0.0)),
    ([red], [near], 0.364, 0.364, (5, 0, 0), 1.0, (1, 0, 0), 1.0, (3.317, 1.414, 4.123, 0.935)),
    ([red], [outside], 0.308, 0.308, (4, 1, 1), 0.667, (1, 0, 0), 1.0, (3.24, 1.414, 4.123, 1.018)),
    ([red], [late], 0.052, 0.052, (3, 2, 2), 0.429, (1, 0, 0), 1.0, (3.109, 1.414, 4.123, 1.121)),
    ([red, green], [late, second], 0.256, 0.256, (8, 2, 2), 0.667, (2, 0, 0), 1.0, (2.894, 1.414, 4.123, 0.822)),
    ([red, green], [late], 0.026, 0.026, (3, 7, 2), 0.25, (1, 1, 0), 0.5, (3.109, 1.414, 4.123, 1.121)),
    ([red], [late, second], 0.052, 0.026, (3, 2, 7), 0.25, (1, 0, 1), 0.5, (3.109, 1.414, 4.123, 1.121)),
    ([red, green], [late, left, right], 0.168, 0.14, (6, 4, 4), 0.429, (2, 0, 1), 0.667, (2.887, 1.414, 4.123, 0.828)),
    ([red, green], [mixed1, mixed2], 0.142, 0.089, (3, 7, 7), 0.176, (1, 1, 1), 0.333, (2.646, 2.236, 2.828, 0.279)),
]

@testset "Table N1, case $i" for i in eachindex(cases)
    gt, est, α, β, positions, jsc, tracks, jsc_tracks, errors = cases[i]
    m = evaluate_tracking(gt, est; gate = 5.0)
    @test round(m.α; digits = 3) == α
    @test round(m.β; digits = 3) == β
    @test (m.TP, m.FN, m.FP) == positions
    @test round(m.JSC; digits = 3) == jsc
    @test (m.TP_θ, m.FN_θ, m.FP_θ) == tracks
    @test round(m.JSC_θ; digits = 3) == jsc_tracks
    @test isequal(round.((m.RMSE, m.min_error, m.max_error, m.SD); digits = 3), errors)
end
