using MAT: matread
using LightXML: parse_file, root, get_elements_by_tagname, attribute, free

# Import types from tracking module
using ..Tracking: Trajectory, Tracks

function positive_scale(value, label)
    if !(value isa Real) || value isa Bool || !isfinite(Float64(value)) || Float64(value) <= 0
        throw(ArgumentError("Supply a positive finite $label"))
    end
    return Float64(value)
end

checked_pixel_size(value) = positive_scale(value, "pixel_size in μm per pixel")

# MAT 0.10 decodes a MATLAB struct array as one dictionary, with one
# equally shaped cell array per field. A scalar struct has numeric fields.
function mat_records(data, field)
    data isa AbstractDict || return data
    haskey(data, field) || throw(ArgumentError("Expected a MATLAB structure with $field"))
    cells = data[field]
    cells isa AbstractArray{Any} || return (data,)
    all(v -> v isa AbstractArray{Any} && size(v) == size(cells), values(data)) ||
        throw(ArgumentError("Inconsistent MATLAB structure array fields for $field"))
    return [Dict(k => v[i] for (k, v) in data) for i in eachindex(cells)]
end

function optional_scalar(record, field, fallback)
    v = get(record, field, nothing)
    (isnothing(v) || isempty(v)) && return fallback
    length(v) == 1 || throw(ArgumentError("Expected a single $field value"))
    return only(v)
end

"""
    load_tracks(::SmiteFormat, filepath; varname="SMD", dt=nothing, pixel_size=nothing)

Load a SMITE localization structure or an array of tracks with `varname="TR"`.
The input must describe one dataset, with one ConnectID per position or
one shared ID per track. Split files containing multiple DatasetNum values
before loading, since the frame counter restarts in each dataset.

X and Y are pixels. Supply `pixel_size` in μm per pixel or use the stored
PixelSize. Z is already in μm. Set `dt` in seconds to override the reciprocal
of FrameRate. Without either, the time step defaults to 0.01 s.
"""
function load_tracks(::SmiteFormat, filepath::String; varname::String = "SMD", dt = nothing, pixel_size = nothing)
    data = matread(filepath)
    haskey(data, varname) || throw(ArgumentError("Missing SMITE variable $varname"))
    records = mat_records(data[varname], "X")
    trajectories = Trajectory[]
    datasets = Set{Int}()
    n_frames = 1
    calibration = nothing
    n_removed = 0
    for s in records
        for key in ("X", "Y", "FrameNum", "ConnectID")
            haskey(s, key) || throw(ArgumentError("SMITE $varname requires $key"))
        end
        if haskey(s, "DatasetNum") && !isempty(s["DatasetNum"])
            ds = s["DatasetNum"]
            length(ds) in (1, length(s["X"])) || throw(ArgumentError("Invalid SMITE DatasetNum length"))
            union!(datasets, Int.(ds))
            length(datasets) <= 1 || throw(
                ArgumentError(
                    "Multiple SMITE DatasetNum values restart frame numbering. Split the datasets before scoring."
                )
            )
        end
        scale = checked_pixel_size(isnothing(pixel_size) ? optional_scalar(s, "PixelSize", nothing) : pixel_size)
        isnothing(calibration) || calibration == scale || throw(ArgumentError("Inconsistent SMITE PixelSize values"))
        calibration = scale
        step = isnothing(dt) ? inv(positive_scale(optional_scalar(s, "FrameRate", 100.0), "SMITE FrameRate")) :
            positive_scale(dt, "dt in seconds")
        n_frames = max(n_frames, Int(optional_scalar(s, "NFrames", 1)))
        n_removed += append_smite!(trajectories, s, scale, step)
    end
    frame_range = isempty(trajectories) ? (1, n_frames) :
        (minimum(first(t.frames) for t in trajectories), max(n_frames, maximum(last(t.frames) for t in trajectories)))
    metadata = Dict{String, Any}(
        "source" => "SMITE", "original_file" => filepath,
        "pixel_size" => calibration, "n_tracks" => length(trajectories),
        "is_3d" => any(t -> !isnothing(t.z), trajectories)
    )
    n_removed > 0 && (metadata["n_complex_removed"] = n_removed)
    return Tracks(trajectories, frame_range, metadata)
end

function append_smite!(trajectories, s, pixel_size, dt)
    is_3d = haskey(s, "Z") && !isempty(s["Z"])
    n = length(s["X"])
    for field in ("Y", "FrameNum", "Z")
        field == "Z" && !is_3d && continue
        length(s[field]) == n || throw(ArgumentError("SMITE $field must have one entry for each X position"))
    end
    ids = s["ConnectID"]
    length(ids) in (1, n) || throw(ArgumentError("Invalid SMITE ConnectID length"))

    # Check for complex fields and get valid indices
    fields_to_check = haskey(s, "Z") ?
        ["X", "Y", "Z", "Photons", "Bg", "X_SE", "Y_SE", "Z_SE", "Photons_SE", "Bg_SE"] :
        ["X", "Y", "Photons", "Bg", "X_SE", "Y_SE", "Photons_SE", "Bg_SE"]

    has_complex, complex_indices = check_complex_fields(s, fields_to_check)

    valid_indices = if has_complex
        indices = get_valid_indices(s, complex_indices)
        n_removed = length(s["X"]) - length(indices)
        @warn "Found $n_removed emitters with non-zero imaginary components. These will be excluded."
        indices
    else
        1:length(s["X"])
    end

    # Group localizations by track ID (ConnectID)
    track_dict = Dict{Int, Vector{Int}}()  # track_id => indices
    for idx in valid_indices
        track_id = Int(length(ids) == 1 ? only(ids) : ids[idx])
        if !haskey(track_dict, track_id)
            track_dict[track_id] = Int[]
        end
        push!(track_dict[track_id], idx)
    end

    # Create Trajectory objects
    for (track_id, indices) in track_dict
        # Sort by frame number
        sort!(indices, by = i -> Int(s["FrameNum"][i]))

        # Extract coordinates and convert to micrometers
        frames = [Int(s["FrameNum"][i]) for i in indices]
        x_coords = [Float64(real(s["X"][i])) * pixel_size for i in indices]
        y_coords = [Float64(real(s["Y"][i])) * pixel_size for i in indices]
        z_coords = is_3d ? [Float64(real(s["Z"][i])) for i in indices] : nothing

        # Create trajectory
        traj = Trajectory(
            id = track_id,
            frames = frames,
            x = x_coords,
            y = y_coords,
            z = z_coords,
            dt = dt
        )
        push!(trajectories, traj)
    end

    return n - length(valid_indices)
end

"""
Helper functions for handling complex numbers in SMITE data.
"""
function check_complex_fields(s::Dict, field_names::Vector{String})
    complex_indices = Dict{String, Vector{Int}}()
    has_complex = false

    for field in field_names
        if haskey(s, field)
            data = s[field]
            if eltype(data) <: Complex
                # Find indices with non-zero imaginary parts
                complex_idx = findall(i -> abs(imag(data[i])) > 1.0e-10, 1:length(data))
                if !isempty(complex_idx)
                    complex_indices[field] = complex_idx
                    has_complex = true
                end
            end
        end
    end

    return has_complex, complex_indices
end

function get_valid_indices(s::Dict, complex_indices::Dict{String, Vector{Int}})
    # Combine all complex indices from all fields
    all_complex_idx = Set{Int}()
    for (field, indices) in complex_indices
        union!(all_complex_idx, indices)
    end

    # Get total number of emitters
    n_total = length(s["X"])

    # Valid indices are those not in the complex set
    valid_indices = filter(i -> !(i in all_complex_idx), 1:n_total)

    return valid_indices
end

# Collect just the observed rows. Decide the dimensionality after looking
# at every segment, since even a 3D trajectory can start in the z = 0 plane.
function utrack_segment!(segments, coords, start, features = nothing)
    size(coords, 2) >= 2 || throw(ArgumentError("u-track positions require x and y"))
    valid = Int[]
    for i in axes(coords, 1)
        if features !== nothing
            f = features[i]
            (iszero(f) || isnan(f)) && continue
        end
        (isnan(coords[i, 1]) || isnan(coords[i, 2])) && continue
        push!(valid, i)
    end
    isempty(valid) && return
    x, y = Float64.(coords[valid, 1]), Float64.(coords[valid, 2])
    z = size(coords, 2) >= 3 ? Float64.(coords[valid, 3]) : nothing
    push!(segments, (; frames = valid .+ (start - 1), x, y, z))
    return
end

# One feature column and eight coordinate/amplitude columns per frame.
# All rows begin at the start of the compound, including rows that split
# off later. Their leading zeros are gaps, already included in the offset.
function utrack_compound!(segments, compound)
    coords = compound["tracksCoordAmpCG"]
    # Some MAT writers squeeze a single row to a vector.
    coords isa AbstractVector && (coords = reshape(coords, 1, :))
    features = compound["tracksFeatIndxCG"]
    rows = size(coords, 1)
    nframes = size(coords, 2) ÷ 8
    if size(coords, 2) != 8 * nframes || length(features) != rows * nframes ||
            (features isa AbstractMatrix && size(features) != (rows, nframes))
        throw(ArgumentError("Inconsistent u-track feature and coordinate dimensions"))
    end
    features = reshape(features isa Number ? [features] : features, rows, nframes)
    start = haskey(compound, "seqOfEvents") ? Int(minimum(compound["seqOfEvents"][:, 1])) : 1
    for row in 1:rows
        positions = transpose(reshape(coords[row, :], 8, nframes))
        utrack_segment!(segments, positions, start, view(features, row, :))
    end
    return
end

"""
    load_tracks(::UTrackFormat, filepath; varname="tracksFinal", dt=0.01,
                pixel_size=0.1, flatten_compound=true)

Convert u-track pixel coordinates to μm using `pixel_size` in μm per pixel.
Read each compound segment as a separate trajectory. The result type
cannot represent branches, so `flatten_compound=false` raises an error.
Zero or NaN feature indices and NaN x or y coordinates indicate gaps.
The first column starts at the earliest event frame, or frame one without
event information. A cell array of frame-by-coordinate matrices is also
accepted, starting at frame one. Nonzero z values indicate 3D data.
"""
function load_tracks(
        ::UTrackFormat, filepath::String; varname::String = "tracksFinal",
        dt::Float64 = 0.01, pixel_size = 0.1, flatten_compound::Bool = true
    )
    flatten_compound || throw(
        ArgumentError(
            "Tracks cannot represent branches. Use flatten_compound=true to score separate segments."
        )
    )
    pixel_size = checked_pixel_size(pixel_size)
    data = matread(filepath)
    haskey(data, varname) || throw(ArgumentError("Missing u-track variable $varname"))
    tracks = data[varname]
    segments = NamedTuple[]
    if tracks isa AbstractDict && !haskey(tracks, "tracksFeatIndxCG")
        cells = tracks["tracksCoordAmpCG"]
        for positions in cells
            positions isa AbstractMatrix ||
                throw(ArgumentError("Expected a cell array of positions or tracksFeatIndxCG"))
            utrack_segment!(segments, positions, 1)
        end
        n_compound = length(cells)
    else
        compounds = mat_records(tracks, "tracksCoordAmpCG")
        for compound in compounds
            utrack_compound!(segments, compound)
        end
        n_compound = length(compounds)
    end

    is_3d = any(s -> s.z !== nothing && any(z -> !isnan(z) && !iszero(z), s.z), segments)
    trajectories = Trajectory[]
    for (id, segment) in enumerate(segments)
        is_3d && segment.z === nothing && throw(ArgumentError("Missing z coordinates in 3D u-track data"))
        z = is_3d ? segment.z .* pixel_size : nothing
        push!(
            trajectories, Trajectory(
                id, segment.frames, segment.x .* pixel_size,
                segment.y .* pixel_size, z, dt
            )
        )
    end
    frame_range = isempty(trajectories) ? (1, 1) :
        (minimum(first(t.frames) for t in trajectories), maximum(last(t.frames) for t in trajectories))
    metadata = Dict{String, Any}(
        "source" => "u-track", "original_file" => filepath, "pixel_size" => pixel_size,
        "flatten_compound" => flatten_compound, "n_compound_tracks" => n_compound,
        "n_tracks" => length(trajectories), "is_3d" => is_3d
    )
    return Tracks(trajectories, frame_range, metadata)
end

"""
    load_tracks(::BNPTrackFormat, filepath::String; varname="chain", dt=0.01)

Load BNP-Track tracking data and convert to Tracks format.

# Arguments
- `format::BNPTrackFormat`: Format specifier
- `filepath::String`: Path to the .mat file
- `varname::String`: Variable name in .mat file (default: "chain")
- `dt::Float64`: Time between frames in seconds (default: 0.01)

# Returns
- `Tracks`: Tracking dataset with trajectories

# Example
```julia
tracks = load_tracks(BNPTrackFormat(), "data/chain.mat")
tracks_3d = load_tracks(BNPTrackFormat(), "data/chain_3d.mat", dt=0.005)
```

# Notes
- BNP-Track outputs MCMC chains with posterior distributions
- This loader extracts the final sample state
- The chain.sample.K vector assigns time points to particles (atoms)
- Active particles are determined by chain.sample.b indicator
- Coordinates are assumed to be in microns
"""
function load_tracks(::BNPTrackFormat, filepath::String; varname::String = "chain", dt::Float64 = 0.01)
    # Load MATLAB file
    mat_data = matread(filepath)

    if !haskey(mat_data, varname)
        error("Variable '$varname' not found in $filepath")
    end

    chain = mat_data[varname]

    # Extract chain components
    if !haskey(chain, "params") || !haskey(chain, "sample")
        error("Invalid BNP-Track chain structure: missing 'params' or 'sample'")
    end

    params = chain["params"]
    sample = chain["sample"]

    # Get frame timing information
    t_mid = vec(params["t_mid"])
    n_frames = length(t_mid)

    # Extract final sample state
    X_final = sample["X"]  # N × M matrix (timepoints × particles)
    Y_final = sample["Y"]
    b_final = vec(sample["b"])  # Existence indicator (1 × M)
    K_final = vec(sample["K"])  # Atom assignment per time point (1 × N)

    # Check for 3D data
    is_3d = haskey(sample, "Z")
    Z_final = is_3d ? sample["Z"] : nothing

    n_timepoints = size(X_final, 1)
    max_particles = size(X_final, 2)

    # Filter to active particles only
    active_particles = findall(b -> b >= 0.5, b_final)
    n_active = length(active_particles)

    if n_active == 0
        @warn "No active particles found in BNP-Track output"
        return Tracks(
            trajectories = Trajectory[],
            frame_range = (1, n_frames),
            metadata = Dict{String, Any}(
                "source" => "BNP-Track",
                "original_file" => filepath,
                "n_active_particles" => 0,
                "is_3d" => is_3d
            )
        )
    end

    # Build trajectories from active particles
    # Each column of X/Y represents a potential particle
    # We iterate over active particles and extract their positions across all frames
    all_trajectories = Trajectory[]

    for particle_idx in active_particles
        frames = Int[]
        x_coords = Float64[]
        y_coords = Float64[]
        z_coords = Float64[]

        # Extract positions across all frames for this particle
        for frame_idx in 1:n_timepoints
            x = Float64(X_final[frame_idx, particle_idx])
            y = Float64(Y_final[frame_idx, particle_idx])

            # Skip NaN or invalid positions
            if isnan(x) || isnan(y) || isinf(x) || isinf(y)
                continue
            end

            push!(frames, frame_idx)
            push!(x_coords, x)
            push!(y_coords, y)

            if is_3d
                z = Float64(Z_final[frame_idx, particle_idx])
                push!(z_coords, z)
            end
        end

        # Create trajectory if it has positions
        if !isempty(frames)
            traj = Trajectory(
                id = particle_idx,
                frames = frames,
                x = x_coords,
                y = y_coords,
                z = is_3d ? z_coords : nothing,
                dt = dt
            )
            push!(all_trajectories, traj)
        end
    end

    # Determine frame range
    min_frame = isempty(all_trajectories) ? 1 : minimum(minimum(t.frames) for t in all_trajectories)
    max_frame = isempty(all_trajectories) ? n_frames : max(n_frames, maximum(maximum(t.frames) for t in all_trajectories))

    # Create metadata
    metadata = Dict{String, Any}(
        "source" => "BNP-Track",
        "original_file" => filepath,
        "n_active_particles" => n_active,
        "max_particles" => max_particles,
        "n_tracks" => length(all_trajectories),
        "is_3d" => is_3d
    )

    # Add chain statistics if available
    if haskey(chain, "length")
        metadata["chain_length"] = chain["length"]
    end
    if haskey(chain, "stride")
        metadata["chain_stride"] = chain["stride"]
    end

    return Tracks(
        trajectories = all_trajectories,
        frame_range = (min_frame, max_frame),
        metadata = metadata
    )
end

"""
    load_tracks(::ChallengeFormat, filepath::String; pixel_size=0.1, dt=0.01)

Load Particle Tracking Challenge ground truth XML files.

# Arguments
- `format::ChallengeFormat`: Format specifier
- `filepath::String`: Path to the XML file
- `pixel_size::Float64`: Pixel size in micrometers for coordinate conversion (default: 0.1)
- `dt::Float64`: Time between frames in seconds (default: 0.01)

# Returns
- `Tracks`: Tracking dataset with trajectories

# Example
```julia
gt_tracks = load_tracks(ChallengeFormat(), "ground_truth.xml", pixel_size=0.107)
```

# Notes
- Frame numbers are converted from 0-indexed (Challenge format) to 1-indexed (Julia)
- Coordinates are converted from pixels to micrometers using pixel_size
- The XML format uses `<particle>` elements containing `<detection>` elements
- Each detection has attributes: t (frame), x, y, and optionally z
"""
function load_tracks(::ChallengeFormat, filepath::String; pixel_size = 0.1, dt::Float64 = 0.01)
    pixel_size = checked_pixel_size(pixel_size)
    xdoc = parse_file(filepath)
    try
        return challenge_tracks(root(xdoc), filepath, pixel_size, dt)
    finally
        free(xdoc)
    end
end

function challenge_tracks(xroot, filepath, pixel_size, dt)
    # LightXML looks only at immediate children. Supplementary Note 4
    # nests particles inside a contest element under the document root.
    particles = get_elements_by_tagname(xroot, "particle")
    for contest in get_elements_by_tagname(xroot, "TrackContestISBI2012")
        append!(particles, get_elements_by_tagname(contest, "particle"))
    end

    all_trajectories = Trajectory[]
    min_frame = typemax(Int)
    max_frame = 0

    for (track_id, particle) in enumerate(particles)
        # Get all detections for this particle
        detections = get_elements_by_tagname(particle, "detection")

        if isempty(detections)
            continue
        end

        frames = Int[]
        x_coords = Float64[]
        y_coords = Float64[]
        z_coords = Float64[]
        is_3d = false

        for detection in detections
            # Get attributes
            t = parse(Int, attribute(detection, "t")) + 1  # Convert 0-indexed to 1-indexed
            x = parse(Float64, attribute(detection, "x")) * pixel_size
            y = parse(Float64, attribute(detection, "y")) * pixel_size

            # Check for z coordinate
            z_attr = attribute(detection, "z"; required = false)
            if z_attr !== nothing
                is_3d = true
                z = parse(Float64, z_attr) * pixel_size
                push!(z_coords, z)
            end

            push!(frames, t)
            push!(x_coords, x)
            push!(y_coords, y)

            min_frame = min(min_frame, t)
            max_frame = max(max_frame, t)
        end

        if is_3d && length(z_coords) != length(frames)
            throw(ArgumentError("A particle must have z on every detection or none"))
        end
        # Sort by frame number (in case detections are not ordered)
        if !issorted(frames)
            perm = sortperm(frames)
            frames = frames[perm]
            x_coords = x_coords[perm]
            y_coords = y_coords[perm]
            if is_3d
                z_coords = z_coords[perm]
            end
        end

        # Create trajectory
        traj = Trajectory(
            id = track_id,
            frames = frames,
            x = x_coords,
            y = y_coords,
            z = is_3d ? z_coords : nothing,
            dt = dt
        )
        push!(all_trajectories, traj)
    end

    # Handle empty case
    if isempty(all_trajectories)
        min_frame = 1
        max_frame = 1
    end

    # Create metadata
    metadata = Dict{String, Any}(
        "source" => "Particle Tracking Challenge",
        "original_file" => filepath,
        "pixel_size" => pixel_size,
        "n_tracks" => length(all_trajectories)
    )

    return Tracks(
        trajectories = all_trajectories,
        frame_range = (min_frame, max_frame),
        metadata = metadata
    )
end
