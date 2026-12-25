using SMLMMetrics

# Compare two simulated results on the same physical scale. A five-pixel
# tolerance corresponds to 0.5 μm for this example.
pixel_size = 0.1
gate = 5 * pixel_size
reference = Trajectory(1, [1, 2, 3], [1.0, 2.0, 3.0], zeros(3), nothing, 0.01)
partial = Trajectory(2, [1, 3], [1.1, 3.0], zeros(2), nothing, 0.01)
unrelated = Trajectory(3, [1, 2, 3], [4.0, 5.0, 6.0], zeros(3), nothing, 0.01)

for (label, candidates) in [
        ("Partial recovery", [partial]),
        ("Partial recovery with an extra track", [partial, unrelated]),
        ("No matching positions", [unrelated]),
    ]
    println(label)
    println(evaluate_tracking([reference], candidates; gate))
end
