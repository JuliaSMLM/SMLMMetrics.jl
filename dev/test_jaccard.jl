using SMLMMetrics, Test

# A split estimate can match only one fragment of the reference.
segment(id, frames) = Trajectory(id, collect(frames), Float64.(frames), zeros(length(frames)), nothing, 0.01)
reference = [segment(1, 1:5)]
estimated = [segment(1, 1:3), segment(2, 4:5)]
m = evaluate_tracking(reference, estimated; gate = 0.5)
@test (m.TP, m.FN, m.FP) == (3, 2, 2)
@test m.JSC ≈ 3 / 7
@test m.JSC_θ == 1 / 2
println(m)
