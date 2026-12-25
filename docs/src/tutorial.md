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
