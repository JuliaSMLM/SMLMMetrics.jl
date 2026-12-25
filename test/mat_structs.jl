using Test, SMLMMetrics
using MAT: matread

# Write a Level 5 MAT structure array with dense real fields. Saving a
# vector of dictionaries with matwrite would test a cell array instead.
function write_structs(path, name, records)
    function element(io, kind, bytes)
        write(io, UInt32(kind), UInt32(sizeof(bytes)), bytes)
        return write(io, zeros(UInt8, mod(-sizeof(bytes), 8)))
    end
    function matrix(body, io, name, class, dims)
        buf = IOBuffer()
        element(buf, 6, UInt32[class, 0])
        element(buf, 5, Int32[dims...])
        element(buf, 1, name)
        body(buf)
        return element(io, 14, take!(buf))
    end
    return open(path, "w") do io
        write(io, rpad("MATLAB 5.0 MAT-file", 116), zeros(UInt8, 8), UInt16(0x0100), Base.ENDIAN_BOM == 0x04030201 ? "IM" : "MI")
        matrix(io, name, 2, size(records)) do buf
            fields = keys(first(records))
            element(buf, 5, Int32[32])
            element(buf, 1, join(string(k) * "\0"^(32 - ncodeunits(string(k))) for k in fields))
            for record in records, k in fields
                a = record[k]
                matrix(buf, "", 6, size(a)) do field
                    element(field, 9, Float64.(a))
                end
            end
        end
    end
end

@testset "MATLAB structure arrays preserve separate compound tracks" begin
    mktempdir() do dir
        file = joinpath(dir, "tracks.mat")
        function compound(start, xs)
            coords = zeros(1, 8 * length(xs))
            coords[1, 1:8:end] .= xs
            return (;
                tracksCoordAmpCG = coords, tracksFeatIndxCG = ones(1, length(xs)),
                seqOfEvents = [start 1 1 NaN; start + length(xs) - 1 2 1 NaN],
            )
        end
        a, b = compound(1, [2, 3]), compound(5, [4, 5, 6])
        for shape in ((2, 1), (1, 2))
            write_structs(file, "tracksFinal", reshape([a, b], shape))
            @test size(matread(file)["tracksFinal"]["tracksCoordAmpCG"]) == shape
            tracks = load_tracks(UTrackFormat(), file; pixel_origin = 0, pixel_size = 0.25)
            @test tracks.metadata["n_compound_tracks"] == 2
            @test [t.frames for t in tracks.trajectories] == [[1, 2], [5, 6, 7]]
            @test [t.x for t in tracks.trajectories] == [[0.5, 0.75], [1.0, 1.25, 1.5]]
        end
        track(id, ds) = (;
            X = [1.0 2], Y = [2.0 4], FrameNum = [1.0 2],
            ConnectID = fill(id, 1, 1), PixelSize = fill(0.5, 1, 1), DatasetNum = fill(ds, 1, 1),
        )
        write_structs(file, "TR", reshape([track(4, 1), track(7, 1)], 2, 1))
        tr = load_tracks(SmiteFormat(), file; pixel_origin = 0, varname = "TR")
        @test [t.id for t in tr.trajectories] == [4, 7]
        @test all(t -> t.x == [0.5, 1.0], tr.trajectories)
        write_structs(file, "TR", reshape([track(4, 1), track(7, 2)], 2, 1))
        @test_throws ArgumentError load_tracks(SmiteFormat(), file; pixel_origin = 0, varname = "TR")
    end
end
