# Score a tracking result

## Choose the gate

Align the frame numbers, coordinate origins and dimensionality of both
collections. Positions are in μm and frame numbers start at one. A pair
of positions in the same frame matches if their Euclidean distance is
strictly below the gate. A five-pixel tolerance at 0.1 μm per pixel is
0.5 μm. Choose a tolerance appropriate for your images.

```@example scores
using SMLMMetrics
pixel_size = 0.1
gate = 5 * pixel_size
reference = Trajectory(1, [1, 2, 4], [1.0, 1.5, 2.0], zeros(3), nothing, 0.01)
estimate = Trajectory(7, [1, 4], [1.0, 2.1], zeros(2), nothing, 0.01)
m = evaluate_tracking([reference], [estimate]; gate)
```

The reference has three positions. The estimate misses frame two.
Neither track has a position in frame three, so it costs nothing.
Two positions match, with errors of 0 and 0.1 μm. The position Jaccard
score is two thirds and the track Jaccard score is one.

## Read the quality scores

The assignment minimizes the total capped distance from each reference
to a distinct estimate or an empty partner. An empty partner costs one gate
per reference position. If an estimate ties with the empty partner, this
implementation leaves it unpaired. Equal-cost choices between estimates can
depend on input order.

The quality score α measures the fraction saved over missing every
reference. Here the cost is 0.6 μm, compared with 1.5 μm for an empty
partner, so α is 0.6. An extra track leaves α unchanged. Its positions
increase the denominator of β by one gate each.

```@example scores
extra = Trajectory(8, [1], [8.0], [8.0], nothing, 0.01)
evaluate_tracking([reference], [estimate, extra]; gate)
```

## Handle unavailable errors

The localization statistics use matched positions only. Check `TP`
before averaging results. Zero error is meaningful only for a match.

```@example scores
miss = evaluate_tracking([reference], Trajectory[]; gate)
(miss.TP, isnan(miss.RMSE))
```

Use `frame_range = (first, last)` to restrict every measure to a window.
A track with no positions in that window drops out. The window must
contain at least one reference position. Scores compare frame numbers
directly, so time steps do not resample or shift tracks.

## Align file coordinates

Use the same physical origin, axis directions, frame numbers and units
for both collections. The readers convert their inputs as follows.

| Input | Lateral positions | Depth | Frames |
| --- | --- | --- | --- |
| Challenge XML | Multiply by `pixel_size`. The first pixel center is zero. | Supply `plane_spacing` for z or use `dims=2`. | Add one to the stored frame. |
| SMITE | Subtract `pixel_origin`, then multiply by the stored PixelSize or your override. | Z is already in μm. | Keep FrameNum. Split separate datasets before loading. |
| u-track | Subtract `pixel_origin`, then multiply by `pixel_size`. | Subtract `z_origin`, then multiply by `plane_spacing` for 3D. | Use the earliest event in each compound or supply `first_frame` when events are absent. |
| BNP-Track | Keep x and y in μm. | Keep z in μm if present. | Each row is one frame, starting at one. |

For MATLAB detections, check how the tracker numbered the first pixel
center. Choose `pixel_origin=1` for one-based positions and
`pixel_origin=0` for positions already measured from zero. A mismatch
on both axes creates an error of about 1.41 pixels even for a perfect
track. Check the origin and direction of the y axis in a BNP-Track export
before comparing it. The reader applies no shift or reflection.

### Compare in two dimensions

A 2D sequence can include z values that vary. Request x and y explicitly.
The XML reader can omit z on input. The scorer can also project tracks
from any reader without changing the original collections.

```julia
using SMLMMetrics
pixel_size = 0.067  # μm per pixel for this example
truth = load_tracks(ChallengeFormat(), "truth.xml"; pixel_size, dims=2)
found = load_tracks(SmiteFormat(), "positions.mat"; pixel_origin=1)
evaluate_tracking(truth, found; gate=5 * pixel_size, dims=2)
```

### Compare in three dimensions

[Supplementary Notes 2 and 4](https://doi.org/10.1038/nmeth.2808) describe
the image calibration and XML coordinates. The lateral sampling was
0.067 μm per pixel in the 3D scenario and 0.050 μm in scenario 2.
The 3D planes were 0.300 μm apart. An XML depth of 5.1 therefore means
1.53 μm from the first plane. Use the physical spacing for a comparison
with estimates in μm, after checking that both measure depth from the
same plane.

```julia
pixel_size = 0.067
truth = load_tracks(ChallengeFormat(), "truth.xml"; pixel_size, plane_spacing=0.300)
found = load_tracks(SmiteFormat(), "positions.mat"; pixel_origin=1)
evaluate_tracking(truth, found; gate=5 * pixel_size, dims=3)
```

For **contest grid scores** on two XML files, count a one-plane offset
as one pixel along z. Set the same scale on all axes in both files.
Divide the resulting localization errors by `pixel_size` to report grid
pixels. This convention gives a different distance from physical depth.

```julia
grid(path) = load_tracks(ChallengeFormat(), path; pixel_size, plane_spacing=pixel_size)
m = evaluate_tracking(grid("truth.xml"), grid("found.xml"); gate=5 * pixel_size)
error_in_pixels = m.RMSE / pixel_size
```

For u-track, check the input to the tracker. If the z coordinates are
one-based plane indices, set `z_origin=1` and supply the spacing of
those planes. For z already in μm from the reference plane, use
`z_origin=0, plane_spacing=1`. An all-zero z column is treated as 2D
unless you provide axial calibration.

## Keep the comparison population fixed

Include short tracks when measuring performance on the full sequence.
Removing them can hide missed or spurious tracks. If the scientific
question calls for a subset, report the selection along with the scores.

Missed positions can coexist with a perfect track Jaccard score, as in
published case 5. In case 9 a split estimate gives a track Jaccard score
of 0.667 and a position Jaccard score of 0.429. Inspect both counts before
drawing conclusions about fragmentation. The overall RMSE weights positions,
while the mean of per-track RMSEs gives each matched track equal weight.
Either value can be larger.
