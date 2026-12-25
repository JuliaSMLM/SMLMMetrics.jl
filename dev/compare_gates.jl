# Reproduce the calibration example using only simulated positions in μm.
using Random, SMLMMetrics

function compare_gates()
    rng = Xoshiro(1)
    frames = collect(1:100)
    function walk(id)
        start = 12.8 .* rand(rng, 2)
        xy = start .+ cumsum(0.045 .* randn(rng, 2, length(frames)); dims = 2)
        return Trajectory(id, frames, xy[1, :], xy[2, :], nothing, 0.01)
    end
    truth = walk.(1:50)
    noisy(x) = x .+ 0.02 .* randn(rng, length(x))
    estimates = [Trajectory(t.id, frames, noisy(t.x), noisy(t.y), nothing, t.dt) for t in truth]
    unrelated = walk.(1:50)
    pixel_size = 0.1
    for gate in (5.0, 5 * pixel_size), (label, tracks) in (("noisy", estimates), ("unrelated", unrelated))
        m = evaluate_tracking(truth, tracks; gate)
        println("gate = $gate μm, $label tracks, α = ", round(m.α; digits = 3))
    end
    return
end

compare_gates()
