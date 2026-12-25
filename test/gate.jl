using Test, SMLMMetrics

a = Trajectory(1, [1], [0.0], [0.0], nothing, 1.0)
b = Trajectory(1, [1], [1.0], [0.0], nothing, 1.0)
wrap(t) = Tracks(; trajectories = [t], frame_range = (1, 1))

@testset "An explicit physical gate is required" begin
    for (gt, est) in (([a], [b]), (wrap(a), wrap(b)))
        @test_throws ArgumentError evaluate_tracking(gt, est)
        # Ten pixels apart on a 0.1 μm grid. The former 5 μm gate
        # admits the pair, whereas a five-pixel gate does not.
        @test evaluate_tracking(gt, est; gate = 5.0).α ≈ 0.8
        @test evaluate_tracking(gt, est; gate = 5 * 0.1).TP == 0
        @test evaluate_tracking(gt, est; gate = 1).TP == 0
        @test evaluate_tracking(gt, est; gate = nextfloat(1.0)).TP == 1
    end
end

@testset "Reject invalid gates before assignment" begin
    for invalid in (0.0, -1.0, Inf, NaN, false)
        @test_throws ArgumentError evaluate_tracking([a], [b]; gate = invalid)
        @test_throws ArgumentError evaluate_tracking(wrap(a), wrap(b); gate = invalid)
    end
end
