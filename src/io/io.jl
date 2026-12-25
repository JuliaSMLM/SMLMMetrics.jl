"""
Input formats for [`load_tracks`](@ref). Pixel-based readers use the
first lateral pixel center as zero. Specify the input origin for SMITE
and u-track. Challenge XML already starts at zero. Check the axial
calibration separately. BNP-Track passes through coordinates in μm.
"""
module IO

include("formats.jl")
include("loaders.jl")

export SmiteFormat, UTrackFormat, BNPTrackFormat, ChallengeFormat
export load_tracks

end # module
