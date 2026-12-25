#!/usr/bin/env julia
"""
Check which detections u-track found vs ground truth
"""

using MAT
using SMLMMetrics

# Supply the input pixel origins explicitly (0 or 1). The optional
# third argument is the first frame for u-track files without events.
length(ARGS) in (2, 3) || error("Usage: julia --project=dev $PROGRAM_FILE SMITE_ORIGIN UTRACK_ORIGIN [FIRST_FRAME]")
smite_origin, utrack_origin = parse.(Int, ARGS[1:2])
first_frame = length(ARGS) == 3 ? parse(Int, ARGS[3]) : nothing


# Load ground truth
function load_custom_trajectories(filepath::String; dt::Float64 = 0.01)
    mat_data = matread(filepath)
    n_traj = Int(mat_data["n_trajectories"])
    trajectories = SMLMMetrics.Trajectory[]

    for i in 1:n_traj
        frames = vec(Int.(mat_data["trajectory_$(i)_frames"]))
        x = vec(Float64.(mat_data["trajectory_$(i)_x"]))
        y = vec(Float64.(mat_data["trajectory_$(i)_y"]))
        traj = SMLMMetrics.Trajectory(id = i, frames = frames, x = x, y = y, z = nothing, dt = dt)
        push!(trajectories, traj)
    end

    min_frame = minimum(minimum(t.frames) for t in trajectories)
    max_frame = maximum(maximum(t.frames) for t in trajectories)
    return SMLMMetrics.Tracks(trajectories = trajectories, frame_range = (min_frame, max_frame), metadata = Dict{String, Any}("pixel_size" => mat_data["pixel_size_um"]))
end

println("=== GROUND TRUTH POSITIONS (Frame 1) ===")
gt = load_custom_trajectories("results/tracking/ground_truth.mat")
for traj in gt.trajectories
    if 1 in traj.frames
        idx = findfirst(==(1), traj.frames)
        x = traj.x[idx]
        y = traj.y[idx]
        println("GT Track $(traj.id): ($(round(x, digits = 2)), $(round(y, digits = 2))) μm")
    end
end

println("\n=== U-TRACK POSITIONS (Frame 1) ===")
utrack = load_tracks(UTrackFormat(), "results/tracking/utrack_tracking_results.mat", pixel_size = gt.metadata["pixel_size"], pixel_origin = utrack_origin, first_frame = first_frame)
for traj in utrack.trajectories
    if 1 in traj.frames
        idx = findfirst(==(1), traj.frames)
        x = traj.x[idx]
        y = traj.y[idx]
        println("U-track $(traj.id): ($(round(x, digits = 2)), $(round(y, digits = 2))) μm")
    end
end

println("Number of compound tracks in tracksFinal: ", utrack.metadata["n_compound_tracks"])

println("\n=== SMITE POSITIONS (Frame 1) ===")
smite = load_tracks(SmiteFormat(), "results/tracking/smite_tracking_results.mat", varname = "SMD_TR", pixel_origin = smite_origin)
for traj in smite.trajectories
    if 1 in traj.frames
        idx = findfirst(==(1), traj.frames)
        x = traj.x[idx]
        y = traj.y[idx]
        println("SMITE Track $(traj.id): ($(round(x, digits = 2)), $(round(y, digits = 2))) μm")
    end
end
