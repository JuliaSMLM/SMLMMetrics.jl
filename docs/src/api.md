```@meta
CurrentModule = SMLMMetrics
```

# API

```@docs
SMLMMetrics
```

## Scoring

```@docs
SMLMMetrics.Tracking
evaluate_tracking
TrackingMetrics
```

## Trajectories

```@docs
Trajectory
Tracks
is_3d
dimensionality
num_positions
temporal_length
num_gaps
has_position
get_position
num_trajectories
num_frames
total_positions
```

## Loading tracks

```@docs
SMLMMetrics.IO
load_tracks
SmiteFormat
UTrackFormat
BNPTrackFormat
ChallengeFormat
```
