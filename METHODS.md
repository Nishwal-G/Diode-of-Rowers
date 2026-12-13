# How to interpret the campaign

## What would count as a diode?

Drive bead 0 and read bead 5, then exchange the two at the same force, frequency and observation time. Forward always means left to right. A useful candidate should capture either input, yet lock the receiver more reliably in one direction. If both ends transmit deliberate phase steps and words equally well, report directional entrainment only. Use the message experiment for claims about communication. Negative differences should remain visible.

## Model and numerical decisions

The six centres start at (12i,0) with i from 0 to 5. Both ports remain fixed and horizontal in the search. The reference centres and the stroke axes are design parameters. The moving beads retain two in-plane degrees of freedom in every family. The transverse potential confines motion. A horizontal reference line therefore does not pin instantaneous y coordinates.

Write e = (cos θ,sin θ) and n = (−sin θ,cos θ). Relative to its reference centre each bead has local coordinates q and v along e and n. The potential is

    U = kx |q − s(A/2 + ε)|^α + ky |v|^β .

The side s switches at q = ±A/2, checked every 0.0025 simulation seconds. Below the negative threshold the positive trap is activated and above the positive threshold the negative trap is activated. The square wave F sign cos(2πft + ψ) acts along the sender's e from time zero. All trap coefficients are direct and identical. There is no background flow, index-dependent trap strength or pre-drive waiting interval. Initial q is uniform across the stroke, transverse displacement is zero and initial sides are random. These choices and the new random streams can differ from old trajectories.

Default A = 3, ε = 0.3, a = 1, η = 0.006, kx = ky = 10, α = 0.5 and β = 2 use the supplied project's simulation units. The exponent below one makes the force singular near the trap centre. As in the source, the component is set to zero at an offset below 10⁻¹⁸. Check step-size sensitivity, especially for noisy or strongly driven trajectories. The default dt is 0.00005. Decrease dt while keeping the feedback interval fixed. The isolated frequency and original-versus-half-dt control are numerical diagnostics. One comparison alone cannot certify convergence. In the noise benchmark the two time steps use separate discretisations of the random path. Compare ensembles for quantitative convergence.

For bulk Oseen, the self mobility is μ₀ I with μ₀ = 1/(6πηa). A pair has Mij = (I + r̂r̂ᵀ)/(8πηr). For Blake the code uses the equal-height point-force wall image system and the parallel and normal finite-radius self mobilities in the uploaded PhysicsEngine.cpp. It constrains all vertical velocities to zero using

    M = Mpp − Mpz (Mzz)⁻¹ Mzp .

The default height is 6 radii. The height sweep changes centre height at fixed drive and geometry. At large height the bulk limit provides a check. The point-force approximation omits lubrication and near-contact corrections. Both models reject instantaneous separations below 4 radii. The design search enforces at least 8 units between reference centres. Keeping these separate avoids calling a simulation failure a blocked signal. Use heights well above the radius.

The native integrator advances positions using Euler–Maruyama,

    Δx = [M Ftotal + kBT div M] dt + √(2 kBT dt) L ξ,    LLᵀ = M .

The random vector has independent standard normal components before multiplication by L. The in-plane divergence includes the derivative of the normal constraint. It is evaluated analytically. The test suite checks it against finite differences. tests/reference.txt contains two 12 × 12 matrices from the supplied C++ implementation at the coordinates in tests/test_physics.py. These checks compare mobility at fixed coordinates. They do not establish equality of whole simulated trajectories.

The projected coupling Hij = eiᵀ Mij ej is reciprocal for each fixed configuration. Rotating or moving beads changes how each force projects onto its neighbours. The driven trajectories can then switch traps at different times under port exchange. Coupling matrices in coupling.csv are evaluated at reference centres. Their symmetry is a useful check. The dynamical explanation needs both reflection and bead-resolved timing tests.

## Phase and lock

The event engine records trap switches and one interpolated positive midpoint crossing per positive stroke. This avoids thermal recrossings giving extra cycles. Phase increases by 2π between successive forward crossings. The clock lag is y(t) = φ(t) − 2πft. Four additional cycles allow the last readout to be bracketed. Phase is undefined outside measured crossings.

Following 40 settling cycles, sample 32 points per cycle over 80 cycles. R is the magnitude of the time average of exp(iy). The lag is the angle of that average, in radians. Frequency mismatch is the net change of unwrapped lag divided by 2π times the number of observed cycles. A slip occurs when the lag moves by at least 2π + 0.2 radians relative to the current reference. Advance that reference by one signed turn. Record total slips, signed net rate, absolute rate and first slip time. A locked repeat requires R ≥ 0.9, absolute mismatch ≤ 0.01 and zero slips.

Columns f_ and r_ describe forward and reverse receivers, src gives the corresponding sender lock indicator or probability. Prefixes f0 through f5 and r0 through r5 identify individual beads in laboratory order. A failed member invalidates a directional pair. Codes −1, −2, −3, −4 and −5 denote a distance violation, numerical or factorisation failure, event buffer exhaustion, invalid native arguments and insufficient phase coverage. Summary means generally condition on valid pairs. Inspect failed counts. Message failures are always charged as errors.

## Choosing the working drive

1. Estimate freely running single-bead and chain frequencies for each model, including a half-step check. The normalised reference map divides f by that model's isolated frequency and F by kx α A^(α−1), a characteristic trap force.
2. Scan all 176 physical drive points on the straight reference under both mobilities with 10 paired starts each. Use common starts across points. Require positive F, no invalid runs and at least 90% sender lock at both ports under both mobilities.
3. For each model compute the distance of the average of its two receiver R values from 0.5. Minimise the worse model's distance, then the average distance, then F and f. This targets a sensitive regime without using a selected diode. Distance from 0.5 is a heuristic. Check adjacent grid points and the actual lock, slip and mismatch panels. The same physical point is frozen for all six batches. A manual override bypasses these eligibility checks.
4. If nothing qualifies, inspect calibration/choices.csv and expand the grid in a new run. The software stops before search. Changing operating point after viewing finalists requires a separate exploratory campaign.

## Metropolis and selection

The three design spaces have 4, 4 and 12 adjustable coordinates. Interior x positions remain ordered, |y| ≤ 12 and undriven interior axes wrap modulo 180 degrees. A move selects an interior bead, then one allowed coordinate uniformly, with a Gaussian step of standard deviation 0.5 distance units or 10 degrees. Chain 0 starts straight. Other chains start after 16 attempted random moves. Search seeds vary across chains. The same five trajectory starts are used throughout training for fair comparisons.

For matched start k use receiver values Rf and Rr. The training loss is

    L = mean_k [ (1 − Rf,k)² + Rr,k² ] .

A lower loss wins. A valid uphill move is accepted with probability exp(−ΔL/0.05). This temperature belongs to the optimiser. It is unrelated to kBT. Every proposal is logged including rejected and invalid layouts. The search ignores sender lock. A chain's best observed layout is tested on 50 new paired starts. Keep designs with every pair valid and at least 90% capture at each sender. Sort by validation loss. Skip layouts closer than RMS 0.02 to a higher pick using interior coordinates scaled by (12,12,90°) and shortest axial angle differences. Select at most three. A batch with fewer qualifying devices stays short. A finalist may still be a poor diode.

Validation selects the finalists, so its best loss can be optimistic. Use the independent original control in controls_raw.csv and the operating map to check replication. Compare all 48 winners, including the eligibility fraction, to assess how reliably a family produces useful candidates. Three selected devices alone do not estimate that frequency.

Top_global pools the best 10% of unique valid evaluated layouts by exact coordinate values. Top_within takes the best tenth per chain. Top_winners uses the top five of 48 training winners. Counts round up. These are descriptive searches with correlated proposals. Use winners as an independent-chain check. Axial means use exp(2iθ). Positions stay in laboratory coordinates so opposite transverse bends may form two clusters. Inspect the density plot before inferring a straight mean geometry. Correlation.csv uses sine and cosine of double angles.

## Physical limits

- The map regime code is −1 for any failed repeat or insufficient sender capture, 0 for neither receiver locked reliably, 1 for forward only, 2 for reverse only and 3 for both. Reliable here means at least 80% of repeats lock. Additional boundary points bisect neighbouring cells once where the regime changes or contrast changes by more than 0.3.
- The stricter comparison area requires forward lock probability ≥ p and reverse ≤ 1−p with p = 0.7, 0.8 or 0.9. Trapezoidal weights on the common coarse grid give physical area, projected widths and area-weighted Jaccard overlaps at p = 0.8. Width sums qualifying intervals including disconnected regions. Blank Jaccard means empty union. Refined points are saved separately to preserve equal sampling between devices.
- Transfer tests reuse each layout under both mobilities and at multiple Blake heights with five frequencies. Controls interpolate selected x, y, angle and combined features from the reference toward the design while holding remaining features at their selected values. Fraction 1 recovers the candidate. Reflection reverses indices, maps x to 60−x and angles to −θ modulo 180°. This uses identical horizontal port axes after reflection. The symmetric traps permit reversal of the local stroke coordinate. Check for sign reversal across repeats, not equality for one random initialisation.
- Thermal noise is N = √(2 kBT μ₀ / fref) / A where fref is the measured isolated bulk frequency. This sets one common physical kBT per N even when drive frequency or mobility changes. Noise runs observe 250 cycles. No slip is censored at 250. The mean first time is a restricted mean. Survival is the fraction still slip-free among valid runs. Raw tables allow bead-by-bead localisation. Report decline of forward locking, improvement of reverse locking and invalid runs separately.
- Static disorder perturbs centres with independent Cartesian standard deviations 12σ and axes by 90σ degrees. It tests positions, angles and both together, then combined errors on one bead at a time. This can perturb the ports and leave the design family. Layouts are recorded, and dynamic separation checks remain in force.

## Isolated timing and messages

Each isolated step is compared to a run with the same initial state and random stream whose clock continues unchanged. Remove the circular offset over the last eight pre-step cycles. Average exp(iΔφ) over cycles 9–16 after the step to obtain z. Report angle, |z|, 1 − Re[z exp(−is)] and transfer Im(z)/sin(s) for nonzero step s. Transfer can exceed one. Delay is the first of two consecutive cycles reaching half the requested shift in its signed direction. Missing delays mean no such event. Cross and switch shifts are unshifted time minus shifted time in cycles. Positive means earlier. Compare event numbers only until a slip changes their correspondence.

For each word use 32 bits in four shuffled blocks containing four zeros and four ones. Each bit has h reference cycles at phase zero followed by h pulse cycles at +45° for 1 and −45° for 0. The simulation continues across bit boundaries. Average exp(iy) over the latter half of each interval. The received angle is arg(zpulse zref*). Positive gives 1, otherwise 0. Missing or vanishing averages give −1 and count as errors. The receiver knows the clock and boundaries. Bit rate is f/(2h).

Use the same 30 words and matched initialisations for both directions, all geometries, noise levels and rates. The reported directional difference is reverse error minus forward error, paired by word. Standard errors use words as units. Compare transitions 00, 01, 10 and 11 to test memory effects. MI is empirical mutual information in bits with an erasure output, subject to finite-sample bias. The optional linear decoder fits sine, cosine and intercept on even-index words and tests odd-index words against the sign rule. Its score is diagnostic.

The comparison table reports the highest sampled rate at or below 5% mean error and the next higher failing rate. Blank means no qualifying point or no higher failure. Check for disconnected passing rates and uncertainty before claiming a bandwidth. There is no automatic extrapolation.

## A possible paper sequence

1. Explain the rower, square-wave clock, crossings and three allowed geometric changes.
2. Justify the common operating point with the two straight-reference phase diagrams.
3. Show all winners, top-decile heatmaps and the three finalists per batch.
4. Compare operating regions and transfer the same geometries from bulk to wall and back.
5. Reflect, remove geometric features and follow the shift from the sender to the receiver.
6. Establish thermal and manufacturing limits with slip and error probabilities.
7. Compare isolated phase changes and continuous messages. State which type of directional response survives these tests.
