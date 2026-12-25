"""
Compare estimated particle trajectories with reference trajectories using the
14 measures in [Supplementary Note 3](https://doi.org/10.1038/nmeth.2808)
and an additional track-averaged RMSE. Use [`load_tracks`](@ref) to convert
files to physical coordinates and [`evaluate_tracking`](@ref) to score them.
"""
module SMLMMetrics

# Include submodules
include("tracking/tracking.jl")
include("io/io.jl")

# Re-export from Tracking module
using .Tracking: Trajectory, Tracks, TrackingMetrics, evaluate_tracking,
    is_3d, dimensionality, num_positions, temporal_length, num_gaps,
    has_position, get_position, num_trajectories, num_frames, total_positions
export Trajectory, Tracks, TrackingMetrics
export evaluate_tracking
export is_3d, dimensionality, num_positions, temporal_length, num_gaps
export has_position, get_position
export num_trajectories, num_frames, total_positions

# Re-export from IO module
using .IO: SmiteFormat, UTrackFormat, BNPTrackFormat, ChallengeFormat, load_tracks
export SmiteFormat, UTrackFormat, BNPTrackFormat, ChallengeFormat
export load_tracks

end # module
