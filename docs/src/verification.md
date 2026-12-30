<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Verification and limits

Check a velocity prediction against an independent wave and distinguish the measured error at a probe from a guaranteed bound across the water.

The automated tests pass on Julia 1.10.14 and Julia 1.13.6. The comparisons below cover harmonic modes, graph transfer, errors between samples and the precision of a tolerance decision. The mathematical arguments are in [verification](@manual).

## Compare the same probe at three orders

The steady deep-water wave of [Clamond2018b](@cite) has steepness `kH_w/2 = 0.30`. Keep all 65 surface samples and the point one tenth of a unit below the crest fixed. Compare the reconstructed velocity vector with the conformal value as the expansion order changes.

[crest-plane-orders](@table)

A short-wave coefficient error grows exponentially during upward evaluation from `reference = 0`. The [crest-plane experiment](tutorial-crest-plane.md) repeats the comparison with `reference = :crest` and checks acceleration separately. The two Julia versions gave still-water errors of about `4.27 × 10⁸` and `4.52 × 10⁸` at order seven. The crest-plane errors agreed to the digits shown. Growth in a finite calculation is a warning. The infinite-series test needs [prop-ceiling](@manual).

## Test the quadratic term and the radius

For a cosine of wavenumber two transferred from zero to height `b` over unit depth, [prop-h2](@manual) gives the quadratic correction `2b²`. The extra term in equation (23) of [Bateman2003](@cite), p. 82, changes its sign.

[A single cosine tests the sign of the quadratic term and the convergence of the full series. The left panel compares the two expansions with exact transfer. The right panel shows absolute errors at target height 0.1 for two source heights at unit depth and one in deep water.](@drawing:h2-transfer-comparison)

For distinct graphs at unit depth the shape series at wavenumber two converges for source height `0.6` and diverges for `1.5`. The deep-water multiplier is entire. Its curve compares the partial sum with `exp(−2.8)` for source height `1.5` and target height `0.1`, using 70 decimal digits to resolve the smallest differences. The [periodic pole example](transfer.md) inspired by [Wilkening2015](@cite) tests a different series. Its critical vertical step is approximately [pole_d_crit](@number). At equality the pole is on the Taylor circle and the terms fail to decay.

## Look between fitting nodes

For each steady wave compare the `Float64` fitting residual, its continuous bound `R`, the surface velocity bound and the interior bounds at depth `7/8`. The ball estimate follows [Kresin2010](@cite). The direct contour must also pass [lem-clearance](@manual).

[stokes-certification](@table)

The adverse fit gives a `Float64` nodal discrepancy of [stokes_adverse_nodal](@number) and a continuous upper bound of [stokes_adverse_R](@number). The latter alone cannot prove a large error. The [Stokes experiment](tutorial-stokes-fit.md) checks a point between samples. More fitting points reduce the continuous upper bound to [stokes_refined_R](@number). The ratio of the ball bound to the direct contour bound is [contour_ratio_drop](@number).

## Check the sharp Hessian constants

Choose boundary data equal to the sign of the second directional derivative of the Poisson kernel in [Axler2001](@cite). At the centre of the unit ball the sharp factors are [hessian_const_1d](@number) in two spatial dimensions and [hessian_const_2d](@number) in three. Multiply by `R/ρ²` for other radii and potential bounds. See [thm-hessian](@manual) for the equality cases.

[hessian-sharpness](@table)

## Separate arithmetic from spatial resolution

The ball arithmetic of [Johansson2017](@cite) can resolve a narrow tolerance gap by repeating the calculation at higher precision. Compare one third with a tolerance larger by `2⁻¹⁰⁰`.

```jldoctest
using InternalWaveKinematics
using Arblib: Arb
function compare_bits(bits)
    setprecision(Arb, bits) do
        decision(Arb(1//3), 1//3 + 1//(big(2)^100))
    end
end
@assert compare_bits(64) == :refine
@assert compare_bits(192) == :pass
println((compare_bits(64), compare_bits(192)))

# output
(:refine, :pass)
```

Increasing precision cannot resolve an undersampled product. In the [directional example](tutorial-directional-2d.md), first enforce the grid condition of [sec-horner](@manual), then subdivide every cell that could still contain the crest (the geometry subdivision itself is independent of the product-aliasing rule). With seven subdivision levels (`levels = 7`, finer than the five-level tutorial demonstration), the computed height interval is enclosed between [dir2d_crest_lo](@number) and [dir2d_crest_hi](@number). Check that the horizontal box also contains the known maximiser.

The [spectral snapshot experiment](tutorial-hos-certification.md) separates the accuracy of subsurface recovery from the accuracy of surface evolution. The [missing-mode calculation](tutorial-missing-mode.md) tests all three decisions, including when an upper bound alone is inconclusive.

## Reproduce the figures

Run `make measure` and `make figures` from a source checkout with the tutorial environment available. The [probe errors](@data:crest_plane_orders) and [velocity profiles](@data:crest_plane_profiles) use the same steady wave. Select `x = 0` for the crest line. In the [transfer data](@data:h2_transfer_comparison) choose `b = 0.1` for the order comparison.

The [collar widths](@data:shallow_collar_sweep) use oscillation two in the `D2_` columns and one thousandth in the other columns. The [fit residuals](@data:stokes_adverse_anim) sample every eighth point of the independent cover. In the [travelling group](@data:hos_evolution_anim) (a separate `4π m` carrier of steepness `0.24` modulated by `0.8 − 0.2 cos(x/2)`), CSV coordinates are rounded for plotting while the error bound along the marked column at `crest_x` and height `crest_z` applies to the retained modal field (excluding Taylor-sampler roundoff), with the top level evaluated at exact surface depth `s = 0`. Match the [directional sections](@data:directional_2d_anim) to the [crest rectangles](@data:directional_2d_boxes) by frame number.
