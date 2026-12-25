# SMLMMetrics.jl

SMLMMetrics is a Julia package for evaluating particle tracking performance in single molecule localization microscopy (SMLM) data. It implements the comprehensive performance metrics defined in Chenouard et al., "Objective comparison of particle tracking methods", Nature Methods 11, 281-289 (2014).

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaSMLM.github.io/SMLMMetrics.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaSMLM.github.io/SMLMMetrics.jl/dev/)
[![Build Status](https://github.com/JuliaSMLM/SMLMMetrics.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaSMLM/SMLMMetrics.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaSMLM/SMLMMetrics.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaSMLM/SMLMMetrics.jl)

## Features

- **All 14 Chenouard Performance Measures**: Complete implementation of standardized tracking evaluation metrics
- **Optimal Track Pairing**: Hungarian algorithm-based assignment between ground truth and estimated trajectories
- **Gated Distance Metric**: Configurable threshold for robust trajectory comparison
- **Unified Data Loading**: Support for SMITE, u-track, BNP-Track, and Particle Tracking Challenge formats
- **2D and 3D Trajectories**: Single data structure with optional z-coordinate support
- **Quality Metrics**: α (overall quality), β (quality with penalty), JSC (position-based Jaccard), JSC_θ (track-based Jaccard)
- **Accuracy Metrics**: RMSE (position-based), RMSE_θ (track-averaged), min/max localization errors

## Installation

To install SMLMMetrics, use the Julia package manager:

```julia
using Pkg
Pkg.add(url="https://github.com/JuliaSMLM/SMLMMetrics.jl")
```

## Documentation

- [**STABLE**](https://JuliaSMLM.github.io/SMLMMetrics.jl/stable/) - Documentation for the most recently tagged version of SMLMMetrics.
- [**DEVELOPMENT**](https://JuliaSMLM.github.io/SMLMMetrics.jl/dev/) - Documentation for the in-development version of SMLMMetrics.

## Upgrading from 0.2

Pass `gate` in micrometers to every call to `evaluate_tracking`.
The former `DEFAULT_GATE` applied 5 μm. The paper used five pixels for its
imaging conditions. For 0.1 μm pixels, `gate = 5 * 0.1` gives a 0.5 μm threshold.
Pass `gate = 5.0` only if you intend a 5 μm threshold.

Recompute scores from the original inputs. The distance to an empty track
now counts each occupied frame once. Unrelated estimates can stay unpaired
even when the track counts agree. The five localization statistics return
`NaN` without matching positions. Empty references raise errors.
Mixed dimensions require an explicit 2D projection with `dims=2`.

Supply `pixel_size` for XML and u-track. For SMITE and u-track, set
`pixel_origin` to the first pixel center in the input (0 or 1). For XML
with depth, set `plane_spacing` in μm or request a 2D projection.
See the [calibration guide](docs/src/tutorial.md) for worked examples.

## Quick Start

```julia
using SMLMMetrics

# Example for a 2D comparison with 67 nm pixels and one-based SMITE X and Y
pixel_size = 0.067
gt_tracks = load_tracks(ChallengeFormat(), "ground_truth.xml"; pixel_size, dims=2)
est_tracks = load_tracks(SmiteFormat(), "tracking_results.mat"; pixel_origin=1)
metrics = evaluate_tracking(gt_tracks, est_tracks; gate=5 * pixel_size, dims=2)

# Access the 14 performance measures
println("Quality Metrics:")
println("  α (overall quality): ", round(metrics.α, digits=3))
println("  β (quality with penalty): ", round(metrics.β, digits=3))

println("\nJaccard Indices:")
println("  JSC (positions): ", round(metrics.JSC, digits=3))
println("  JSC_θ (tracks): ", round(metrics.JSC_θ, digits=3))

println("\nAccuracy Metrics:")
println("  RMSE: ", round(metrics.RMSE, digits=3), " μm")
println("  SD: ", round(metrics.SD, digits=3), " μm")
println("  RMSE_θ: ", round(metrics.RMSE_θ, digits=3), " μm")
println("  Min error: ", round(metrics.min_error, digits=3), " μm")
println("  Max error: ", round(metrics.max_error, digits=3), " μm")

println("\nCounts:")
println("  Position level - TP: ", metrics.TP, ", FN: ", metrics.FN, ", FP: ", metrics.FP)
println("  Track level - TP_θ: ", metrics.TP_θ, ", FN_θ: ", metrics.FN_θ, ", FP_θ: ", metrics.FP_θ)
```

### Creating Trajectories Manually

```julia
using SMLMMetrics

# Create a 2D trajectory
traj = Trajectory(
    id=1,
    frames=[1, 2, 3, 4, 5],
    x=[0.0, 1.0, 2.0, 3.0, 4.0],
    y=[0.0, 0.5, 1.0, 1.5, 2.0],
    z=nothing,  # For 2D data
    dt=0.01     # Time between frames in seconds
)

# Create a 3D trajectory
traj_3d = Trajectory(
    id=2,
    frames=[1, 2, 3],
    x=[0.0, 1.0, 2.0],
    y=[0.0, 1.0, 2.0],
    z=[0.0, 0.2, 0.4],  # Include z for 3D
    dt=0.01
)

# Keep 2D and 3D comparisons separate
tracks = Tracks(
    trajectories=[traj],
    frame_range=(1, 5),
    metadata=Dict{String,Any}("experiment" => "test")
)

# Self-comparison should give perfect scores
metrics = evaluate_tracking(tracks, tracks; gate = 0.5)
```

## Core Components

### Data Types
- **`Trajectory`**: Single particle trajectory with frame numbers, positions (x, y, z), and time step
- **`Tracks`**: Collection of trajectories with frame range and metadata
- **`TrackingMetrics`**: Results containing all 14 Chenouard performance measures

### Main Functions
- **`evaluate_tracking(gt, est; gate)`**: Compute all performance metrics by comparing ground truth and estimated tracks
- **`load_tracks(format, filepath; kwargs...)`**: Load tracking data from various formats using multiple dispatch

### Format Types (for `load_tracks`)
- **`SmiteFormat()`**: SMITE (Single Molecule Imaging Toolbox Extraordinaire)
- **`UTrackFormat()`**: u-track (Danuser Lab)
- **`BNPTrackFormat()`**: BNP-Track (Bayesian Nonparametric Tracking)
- **`ChallengeFormat()`**: Particle Tracking Challenge ground truth XML

## Requirements

- Julia ≥ 1.10
- Hungarian.jl (optimal track pairing)
- MAT.jl (MATLAB file support)
- LightXML.jl (XML parsing for Challenge format)

## The 14 Chenouard Performance Measures

SMLMMetrics implements all performance measures from the standardized tracking evaluation framework:

### Primary Quality Metrics
- **α**: Overall tracking quality (considers all matching pairs)
- **β**: Quality with penalty for spurious tracks (penalizes false positives)

### Jaccard Indices
- **JSC**: Position-based Jaccard similarity coefficient
- **JSC_θ**: Track-based Jaccard similarity coefficient

### Accuracy Metrics
- **RMSE**: Root mean square error over all matched positions
- **SD** gives the population standard deviation of matched distances
- **RMSE_θ** is an extra measure that gives each matched track equal weight
- **min_error**: Minimum localization error across all matched positions
- **max_error**: Maximum localization error across all matched positions

### Supporting Counts
- **TP, FN, FP**: Position-level true positives, false negatives, false positives
- **TP_θ, FN_θ, FP_θ**: Track-level true positives, false negatives, false positives

For details on the metric definitions, see Chenouard et al., Nature Methods 11, 281-289 (2014).

## Contributing

Contributions to SMLMMetrics are always welcome! If you have any suggestions, feature requests, or bug reports, please open an issue on [GitHub](https://github.com/JuliaSMLM/SMLMMetrics.jl/issues).

## License

SMLMMetrics.jl is licensed under the [MIT License](LICENSE).
