"""
Input formats for [`load_tracks`](@ref). SMITE stores lateral coordinates
in pixels and axial coordinates in μm. The XML and u-track readers scale
pixel coordinates on every axis. BNP-Track coordinates are assumed to be in μm.
"""
module IO

# Include format type definitions
include("formats.jl")

# Include unified loaders
include("loaders.jl")

# Export format types
export SmiteFormat, UTrackFormat, BNPTrackFormat, ChallengeFormat

# Export main loading function
export load_tracks

end # module
