# SMLMMetrics.jl

Compare particle trajectories with a known reference. The package implements
the fourteen measures in [Supplementary Note 3](https://doi.org/10.1038/nmeth.2808)
and also reports a mean of per-track localization errors.

The [tutorial](tutorial.md) shows how to choose a distance threshold, score
partial tracks and interpret missing values. See the [API](api.md) for
constructors and supported input formats.

## Changes since 0.2

- Supply `gate` in μm. The old default was 5 μm. To use five pixels,
  multiply the pixel size in μm by five.
- Missing or extra positions cost one gate each when a track is unpaired.
  Frames empty on both sides cost zero. A track can remain unpaired even
  when the two collections have the same size.
- When no positions match, all localization statistics are `NaN`.
  An empty reference, mixed dimensions, invalid frames and nonfinite
  coordinates now raise errors.
- SMITE X and Y are in pixels. The loader uses the file's pixel size or
  the supplied calibration. Z is already in μm. Remove any compensating
  scale factor from earlier analyses and reload the original positions.
- The XML loader recognizes the contest wrapper. The u-track loader
  respects segment rows and their common start frame. It rejects
  `flatten_compound=false` because a trajectory cannot represent a branch.
- Julia 1.10 or later is required.
- Supply `pixel_size` for XML and u-track. The old default of 0.1 μm
  per pixel could silently put the reference and estimate on different scales.
- Supply `pixel_origin` for SMITE and u-track, and choose a 2D projection
  or a calibrated depth for XML that contains z. See the [tutorial](tutorial.md).
- Split SMITE datasets before loading. A file with several values of
  `DatasetNum` restarts frame numbers and cannot be scored as one movie.
- For u-track records without event timing, supply the one-based
  `first_frame`. For 3D, specify `plane_spacing` and `z_origin`.
