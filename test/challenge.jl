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
            tracks = load_tracks(ChallengeFormat(), file; pixel_size = 0.25)
            t = only(tracks.trajectories)
            @test tracks.frame_range == (1, 3)
            @test t.frames == [1, 3]
            @test t.x == [0.25, 0.75]
            @test t.y == [0.5, 1.25]
            @test t.z == [1.0, 1.75]
        end
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file; pixel_size = NaN)
        write(file, replace("<root>$particle</root>", " z=\"4\"" => ""))
        @test_throws ArgumentError load_tracks(ChallengeFormat(), file)
    end
end
