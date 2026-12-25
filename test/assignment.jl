using Test, SMLMMetrics

function track(frames, x = zeros(length(frames)); id = 1, z = nothing)
    return Trajectory(; id, frames = collect(frames), x, y = zeros(length(frames)), z, dt = 1.0)
end

@testset "Padding and gaps do not change scores" begin
    gt = track([2, 4, 7, 8])
    partial = track([2, 4])
    extra = track([1, 10], [9.0, 9.0]; id = 2)
    for last_frame in (10, 100, 1000)
        m = evaluate_tracking([gt], [partial, extra]; gate = 0.5, frame_range = (1, last_frame))
        @test m.α == 1 / 2
        @test m.β == 1 / 3
        @test (m.TP, m.FN, m.FP) == (2, 2, 2)
    end
    exact = [track([1], [Float64(i)]; id = i) for i in 1:20]
    @test evaluate_tracking(exact, exact; gate = 0.1).α == 1.0
    distance = SMLMMetrics.Tracking.track_distance
    @test distance(gt, nothing, 1, 1000, 0.5) == 2
    @test distance(nothing, gt, 4, 7, 0.5) == 1
    @test distance(nothing, nothing, 1, 1000, 0.5) == 0
end

@testset "An empty partner is always an option" begin
    a = track(1:10)
    for est in (
            [track(11:20)], [track(1:10, fill(0.1, 10))],
            [track(1:10, fill(0.2, 10)), track(8:30; id = 2)],
        )
        m = evaluate_tracking([a], est; gate = 0.1)
        @test m.α == m.β == m.JSC == m.JSC_θ == 0
        @test (m.TP_θ, m.FN_θ, m.FP_θ) == (0, 1, length(est))
        @test (m.TP, m.FN, m.FP) == (0, 10, sum(num_positions, est))
        @test all(isnan, (m.RMSE, m.RMSE_θ, m.min_error, m.max_error, m.SD))
        @test occursin("no matched positions", sprint(show, m))
    end
    # A good point plus an extra frame costs exactly as much as a dummy.
    tie = evaluate_tracking([track([1])], [track(1:2)]; gate = 0.5)
    @test (tie.TP_θ, tie.FN_θ, tie.FP_θ) == (0, 1, 1)
end

@testset "Global assignment beats the nearest first choice" begin
    a, b = track([1]), track([1], [0.4]; id = 2)
    x, y = track([1], [0.1]), track([1], [-0.2]; id = 2)
    for gt in ([a, b], [b, a]), est in ([x, y], [y, x])
        m = evaluate_tracking(gt, est; gate = 0.5)
        @test m.α ≈ 0.5
        @test m.β ≈ 0.5
        @test m.TP_θ == 2
        @test m.min_error ≈ 0.2
        @test m.max_error ≈ 0.3
    end
end

@testset "Inclusive scoring window covers every count" begin
    a, b = track(1:4), track(2:5, fill(1.0, 4); id = 2)
    gt = [a, b, track([1]; id = 3)]
    est = [a, track(3:6, fill(10.0, 4); id = 2), track([6]; id = 3)]
    wrap(tracks) = Tracks(; trajectories = tracks, frame_range = (1, 50))
    for (refs, candidates) in ((gt, est), (wrap(gt), wrap(est)))
        m = evaluate_tracking(refs, candidates; gate = 0.5, frame_range = (2, 3))
        @test (m.TP, m.FN, m.FP) == (2, 2, 1)
        @test (m.TP_θ, m.FN_θ, m.FP_θ) == (1, 1, 1)
        @test m.α == 0.5
        @test m.β == 0.4
    end
    @test_throws ArgumentError evaluate_tracking(gt, est; gate = 0.5, frame_range = (7, 9))
    @test_throws ArgumentError evaluate_tracking(gt, est; gate = 0.5, frame_range = (2, 1))
    @test_throws ArgumentError evaluate_tracking(Trajectory[], est; gate = 0.5)
    @test_throws ArgumentError Tracks(; trajectories = gt, frame_range = (1, 3))
end

@testset "Localization and dimensionality" begin
    gt = [track([1]), track(2:4; id = 2)]
    est = [track([1]), track(2:4, fill(0.25, 3); id = 2)]
    m = evaluate_tracking(gt, est; gate = 0.5)
    @test m.RMSE ≈ sqrt(3 / 4) * 0.25
    @test m.RMSE_θ == 0.125
    @test m.SD ≈ sqrt(3) / 16
    @test isnan(TrackingMetrics(ntuple(i -> getfield(m, i), 14)...).SD)
    a, b = track([1]; z = [0.0]), track([1]; z = [0.25])
    @test evaluate_tracking([a], [b]; gate = 0.5).RMSE == 0.25
    @test evaluate_tracking([a], [b]; gate = 0.25).TP == 0
    @test_throws ArgumentError evaluate_tracking(gt, [a]; gate = 0.5)
    @test_throws ArgumentError track([1, 1])
    @test_throws ArgumentError track([0])
    @test_throws ArgumentError track([1], [NaN])
    @test_throws ArgumentError track([1]; z = [Inf])
end
