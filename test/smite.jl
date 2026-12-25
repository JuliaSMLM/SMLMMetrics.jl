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
        t = only(load_tracks(SmiteFormat(), file; pixel_origin = 0).trajectories)
        @test t.frames == [1, 3]
        @test t.x ≈ [1.0, 3.0]
        @test t.y ≈ [2.0, 4.0]
        @test t.z === nothing
        exact = Trajectory(1, [1, 3], [1.0, 3.0], [2.0, 4.0], nothing, 0.01)
        @test evaluate_tracking([exact], [t]; gate = 0.5).JSC == 1
        data["Z"] = [0.35, -0.12]
        save()
        t = only(load_tracks(SmiteFormat(), file; pixel_origin = 0).trajectories)
        @test t.z == [-0.12, 0.35]
        @test t.x ≈ [1.0, 3.0]
        delete!(data, "PixelSize")
        save()
        @test_throws ArgumentError load_tracks(SmiteFormat(), file; pixel_origin = 0)
        calibrated = load_tracks(SmiteFormat(), file; pixel_origin = 0, pixel_size = 0.2)
        @test only(calibrated.trajectories).x ≈ [2.0, 6.0]
        @test only(calibrated.trajectories).z == t.z
        @test calibrated.metadata["pixel_size"] == 0.2
        data["PixelSize"] = 0.0
        save()
        @test_throws ArgumentError load_tracks(SmiteFormat(), file; pixel_origin = 0)
        data["Z"] = Float64[]
        save()
        @test !is_3d(load_tracks(SmiteFormat(), file; pixel_origin = 0, pixel_size = 0.1))
    end
end

@testset "SMITE datasets have separate frame counters" begin
    mktempdir() do dir
        file = joinpath(dir, "positions.mat")
        data = Dict{String, Any}(
            "FrameNum" => [1, 2, 1, 2], "ConnectID" => [1, 1, 2, 2],
            "X" => [1.0, 2, 3, 4], "Y" => zeros(4), "PixelSize" => 0.1,
            "DatasetNum" => [1, 1, 2, 2], "NFrames" => Float64[], "FrameRate" => 20.0
        )
        matwrite(file, Dict("SMD" => data))
        @test_throws ArgumentError load_tracks(SmiteFormat(), file; pixel_origin = 0)
        data["DatasetNum"] = ones(4)
        matwrite(file, Dict("SMD" => data))
        tracks = load_tracks(SmiteFormat(), file; pixel_origin = 0)
        @test tracks.frame_range == (1, 2)
        @test all(t -> t.dt == 0.05, tracks.trajectories)
        @test first(load_tracks(SmiteFormat(), file; pixel_origin = 0, dt = 0.1).trajectories).dt == 0.1
    end
end
