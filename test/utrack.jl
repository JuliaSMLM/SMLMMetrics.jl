using Test, SMLMMetrics
using MAT: matwrite

@testset "u-track compound rows share the first frame" begin
    mktempdir() do dir
        file = joinpath(dir, "compound.mat")
        coords = zeros(2, 24)
        coords[1, 1:3] = [1, 2, 0]
        coords[1, 17:19] = [3, 4, 0]
        coords[2, 9:11] = [10, 20, 5]
        compound = Dict(
            "tracksCoordAmpCG" => coords,
            "tracksFeatIndxCG" => [1.0 0 2; 0 1 NaN],
            "seqOfEvents" => [4 1 1 NaN; 5 1 2 1; 5 2 2 NaN; 6 2 1 NaN]
        )
        matwrite(file, Dict("tracksFinal" => compound))
        @test_throws ArgumentError load_tracks(UTrackFormat(), file; pixel_origin = 0)
        @test_throws ArgumentError load_tracks(UTrackFormat(), file; pixel_size = 0.2)
        @test_throws ArgumentError load_tracks(UTrackFormat(), file; pixel_size = 0.2, pixel_origin = 0)
        @test_throws ArgumentError load_tracks(UTrackFormat(), file; pixel_size = 0.2, pixel_origin = 0, plane_spacing = 0.3)
        tracks = load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = 0.2, plane_spacing = 0.2, z_origin = 0)
        @test tracks.frame_range == (4, 6)
        @test num_trajectories(tracks) == 2
        a, b = tracks.trajectories
        @test a.frames == [4, 6]
        @test a.x ≈ [0.2, 0.6]
        @test a.z == [0.0, 0.0]
        @test b.frames == [5]
        @test (b.x, b.y, b.z) == ([2.0], [4.0], [1.0])
        @test_throws ArgumentError load_tracks(UTrackFormat(), file; flatten_compound = false)
        @test_throws ArgumentError load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = -0.1)

        single = Dict("tracksCoordAmpCG" => ones(1, 8), "tracksFeatIndxCG" => 1.0)
        matwrite(file, Dict("tracksFinal" => [single, compound]))
        tracks = load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = 0.25, first_frame = 1, plane_spacing = 0.25, z_origin = 0)
        @test num_trajectories(tracks) == 3
        @test first(tracks.trajectories).z == [0.25]

        flat = Dict("tracksCoordAmpCG" => vec(coords[1, :]), "tracksFeatIndxCG" => [1, 0, 2])
        matwrite(file, Dict("tracksFinal" => flat))
        @test_throws ArgumentError load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = 0.5)
        @test first(only(load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = 0.5, first_frame = 8).trajectories).frames) == 8
        t = only(load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = 0.5, first_frame = 1).trajectories)
        @test t.frames == [1, 3]
        @test t.x == [0.5, 1.5]
        @test t.z === nothing

        cells = Any[[1.0 2 0; NaN NaN NaN; 3 4 0], [3.0 4 1; 5 6 2]]
        matwrite(file, Dict("tracksFinal" => Dict("tracksCoordAmpCG" => cells)))
        a, b = load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = 0.5, first_frame = 1, plane_spacing = 0.5, z_origin = 0).trajectories
        @test a.frames == [1, 3]
        @test a.z == zeros(2)
        @test b.z == [0.5, 1.0]
    end
end
