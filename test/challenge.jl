using Test, SMLMMetrics

@testset "XML frame origin, pixel scale and contest wrapper" begin
    mktempdir() do dir
        file = joinpath(dir, "tracks.xml")
        particle = """
        <particle>
          <detection t="2" x="3" y="5" z="7"/>
          <detection t="0" x="1" y="2" z="4"/>
        </particle>"""
        for xml in (
                "<root>$particle</root>",
                "<root><TrackContestISBI2012>$particle</TrackContestISBI2012></root>",
            )
            write(file, xml)
            tracks = load_tracks(ChallengeFormat(), file; pixel_size = 0.25, plane_spacing = 0.25)
            t = only(tracks.trajectories)
            @test tracks.frame_range == (1, 3)
            @test t.frames == [1, 3]
            @test t.x == [0.25, 0.75]
            @test t.y == [0.5, 1.25]
            @test t.z == [1.0, 1.75]
        end
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file; pixel_size = NaN)
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file)
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file; pixel_size = 0.067)
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file; pixel_size = 0.067, plane_spacing = 0.0)
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file; pixel_size = 0.067, plane_spacing = 0.3, dims = 2)
        @test !is_3d(load_tracks(ChallengeFormat(), file; pixel_size = 0.067, dims = 2))
        write(file, replace("<root>$particle</root>", " z=\"4\"" => ""))
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file; pixel_size = 0.067, plane_spacing = 0.3)
        write(file, "<root><TrackContest>$particle</TrackContest></root>")
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file; pixel_size = 0.067, dims = 2)
        write(file, "<root><TrackContestISBI2012/></root>")
        empty_result = @test_logs (:warn, r"no tracks") load_tracks(ChallengeFormat(), file; pixel_size = 0.067)
        @test num_trajectories(empty_result) == 0
    end
end

using MAT: matwrite

@testset "Compare a common grid, physical distances, or projections" begin
    mktempdir() do dir
        xml = joinpath(dir, "positions.xml")
        mat = joinpath(dir, "positions.mat")
        pixel_size = 0.067
        gate = 5 * pixel_size
        function write_depth(offset)
            write(
                xml, """<root><TrackContestISBI2012><particle>
                <detection t="4" x="14" y="26" z="$(5.1 + offset)"/>
                <detection t="5" x="15" y="28" z="$(4.9 + offset)"/>
                </particle></TrackContestISBI2012></root>"""
            )
        end
        write_depth(0)
        physical = load_tracks(ChallengeFormat(), xml; pixel_size, plane_spacing = 0.3)
        grid = load_tracks(ChallengeFormat(), xml; pixel_size, plane_spacing = pixel_size)
        xy = load_tracks(ChallengeFormat(), xml; pixel_size, dims = 2)
        @test only(physical.trajectories).z ≈ [1.53, 1.47]
        @test !is_3d(xy)
        @test_throws ArgumentError evaluate_tracking(physical, xy; gate)
        @test_throws ArgumentError evaluate_tracking(xy, xy; gate, dims = 3)
        @test_throws ArgumentError evaluate_tracking(xy, xy; gate, dims = 1)
        @test evaluate_tracking(physical, xy; gate, dims = 2).α == 1
        @test evaluate_tracking(physical.trajectories, Trajectory[]; gate, dims = 2).FN == 2
        @test is_3d(physical)

        # MATLAB-style one-based lateral coordinates, physical depth.
        smd = Dict(
            "X" => [15.0, 16.0], "Y" => [27.0, 29.0], "FrameNum" => [5, 6],
            "ConnectID" => [1, 1], "Z" => [5.1, 4.9] .* 0.3, "PixelSize" => pixel_size
        )
        matwrite(mat, Dict("SMD" => smd))
        @test_throws ArgumentError load_tracks(SmiteFormat(), mat)
        @test_throws ArgumentError load_tracks(SmiteFormat(), mat; pixel_origin = true)
        smite = load_tracks(SmiteFormat(), mat; pixel_origin = 1)
        m = evaluate_tracking(physical, smite; gate, dims = 3)
        @test (m.α, m.RMSE, m.TP) == (1.0, 0.0, 2)
        @test evaluate_tracking(xy, smite; gate, dims = 2).RMSE == 0

        coords = zeros(1, 16)
        coords[1, 1:3] = [15, 27, 6.1]
        coords[1, 9:11] = [16, 29, 5.9]
        compound = Dict(
            "tracksCoordAmpCG" => coords, "tracksFeatIndxCG" => [1 1],
            "seqOfEvents" => [5 1 1 NaN; 6 2 1 NaN]
        )
        matwrite(mat, Dict("tracksFinal" => compound))
        utrack = load_tracks(UTrackFormat(), mat; pixel_size, pixel_origin = 1, plane_spacing = 0.3, z_origin = 1)
        @test evaluate_tracking(physical, utrack; gate).RMSE < 1.0e-14
        coords[1, [3, 11]] .= 0
        matwrite(mat, Dict("tracksFinal" => compound))
        flat = load_tracks(UTrackFormat(), mat; pixel_size, pixel_origin = 1)
        @test evaluate_tracking(xy, flat; gate).RMSE == 0

        # One plane of error is one grid pixel, or 0.300 μm physically.
        write_depth(1)
        other_grid = load_tracks(ChallengeFormat(), xml; pixel_size, plane_spacing = pixel_size)
        other_physical = load_tracks(ChallengeFormat(), xml; pixel_size, plane_spacing = 0.3)
        @test evaluate_tracking(grid, other_grid; gate).α ≈ 0.8
        @test evaluate_tracking(grid, other_grid; gate).RMSE ≈ pixel_size
        @test evaluate_tracking(physical, other_physical; gate).RMSE ≈ 0.3
        @test evaluate_tracking(physical, other_physical; gate, dims = 2).RMSE == 0
    end
end
