using Test, SMLMMetrics
using MAT: matwrite

@testset "SMITE positions in μm" begin
    mktempdir() do dir
        file = joinpath(dir, "positions.mat")
        data = Dict{String, Any}(
            "X" => [30.0, 10.0], "Y" => [40.0, 20.0],
            "ConnectID" => [1, 1], "FrameNum" => [3, 1], "PixelSize" => 0.1
        )
        save() = matwrite(file, Dict("SMD" => data))
        save()
        t = only(load_tracks(SmiteFormat(), file).trajectories)
        @test t.frames == [1, 3]
        @test t.x ≈ [1.0, 3.0]
        @test t.y ≈ [2.0, 4.0]
        @test t.z === nothing
        exact = Trajectory(1, [1, 3], [1.0, 3.0], [2.0, 4.0], nothing, 0.01)
        @test evaluate_tracking([exact], [t]; gate = 0.5).JSC == 1
        data["Z"] = [0.35, -0.12]
        save()
        t = only(load_tracks(SmiteFormat(), file).trajectories)
        @test t.z == [-0.12, 0.35]
        @test t.x ≈ [1.0, 3.0]
        delete!(data, "PixelSize")
        save()
        @test_throws ArgumentError load_tracks(SmiteFormat(), file)
        calibrated = load_tracks(SmiteFormat(), file; pixel_size = 0.2)
        @test only(calibrated.trajectories).x ≈ [2.0, 6.0]
        @test only(calibrated.trajectories).z == t.z
        @test calibrated.metadata["pixel_size"] == 0.2
        data["PixelSize"] = 0.0
        save()
        @test_throws ArgumentError load_tracks(SmiteFormat(), file)
        data["Z"] = Float64[]
        save()
        @test !is_3d(load_tracks(SmiteFormat(), file; pixel_size = 0.1))
    end
end
