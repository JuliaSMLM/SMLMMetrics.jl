"""
Trajectory types, assignment and scoring. Use a common coordinate system
in μm and one-based frame numbers for every track in a comparison.
"""
module Tracking

include("types.jl")
include("track_pairing.jl")
include("tracking_metrics.jl")

# Export types
export Trajectory, Tracks, TrackingMetrics

# Export main evaluation function
export evaluate_tracking

# Export utility functions
export is_3d, dimensionality, num_positions, temporal_length, num_gaps
export has_position, get_position
export num_trajectories, num_frames, total_positions


end # module
