<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When should I sample the wave?

Choose a sampling time that exposes a phase error even when energy and every saved value look correct. This five-minute experiment needs only WaterWaveTestSuite.

Run the five blocks in order in one Julia session. Each comparison returns a row with `verdict`, `value`, `bound`, `reason` and `data`. A failed prediction in the script raises `AssertionError`.

## Predict the energy

Represent the linear deep-water standing wave of [Craik2004](@cite), pp. 6–7, and [Dean1991](@cite), pp. 86–87, by its elevation and scaled vertical velocity as the real and imaginary parts of the complex mode `cis(-t) = cos(t) − i sin(t)`. Both paths have unit modulus, so their energy divided by its initial value stays one. See [sampling](@manual) for the model.

[tut_phase-1](@example)

[The diamonds mark the three saved elevations at the antinode. The trial wave makes a complete extra oscillation between successive measurements.](@drawing:mode_samples)

## Test the saved fields

The trial wave completes one extra turn per time unit, an instance of temporal aliasing on a uniform sampling grid (compare periodic grid aliasing in [Trefethen2000](@cite), pp. 17–19). Predict where the two waves will meet before reading the verdict. The sampling identity is in [alias](@manual).

[tut_phase-2](@example)

[The radius measures amplitude and the dotted chord measures error. Halfway to the next sample the states are a diameter apart, although both retain unit energy.](@animation:phase_turn)

## Add a measurement halfway

An extra half turn places the waves on opposite sides of the unit circle. The separation must be two. Locate it by matching `data.errors` to `data.times`.

[tut_phase-3](@example)

[One extra turn is most visible halfway through the interval. Two extra turns hide there. The markers show quarter intervals.](@drawing:tut_phase)

The [sampled errors](@data:tut_phase) and [trial-phase](@manual) give the two paths.

## Restore the frequency

Keep the stricter observation times and the same tolerance. Reconstruct both components with the correct sign of the velocity.

[tut_phase-4](@example)

## Try two extra turns

Decide whether the halfway test still works. Add quarter times and check the corrected trajectory on this finer schedule too.

[tut_phase-5](@example)

For a gauge record, keep the time origin in seconds, elevation in metres and upward velocity in metres per second. Divide elevation by its amplitude and velocity by amplitude times angular frequency. Multiply time by angular frequency. Check clock alignment and sensor signs before interpreting a discrepancy. A dissipative or multimode wave needs its own reference.

Next decide [which step counts support a claim of order](tutorial-floor.md).
