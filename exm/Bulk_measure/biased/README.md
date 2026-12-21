# Biased monitored Fibonacci circuits

The record ensemble is $P_\beta(r)\propto P_0(r)\exp[\sum_n h_ns_n]$,
with $h_n=\beta\operatorname{atanh}(\gamma_n)/2$ and $s=+1$ favoring vacuum.
Stored bits follow the suppressed-channel convention: `true` means $s=-1$.
Periods measure odd bonds first and even bonds second. Defaults use full-strength
layers; `terminal_half_strength=true` halves both the final layer's $\lambda$ and
its bias field, matching the earlier FE runs. The anisotropy scan uses full-strength
layers, as in the staggered reference-probe protocol.

`simulate_biased_smc` and `simulate_biased_smc_mps` use a locally tilted proposal,
accumulate its exact importance correction, and perform systematic resampling
when ESS falls below the specified fraction. Resampling inherits the complete
measurement record and all associated particle histories. Final observables
must be averaged with final weights. SEMs require independent population runs;
particles within a population share ancestry.

The exact drivers group legal fusion paths into pairs $000,010$ and scalar
channels. One orthogonal Fibonacci $F$ move gives the two channel weights,
including all reference columns. Only the sampled Kraus branch is updated.
The SMC driver reconstructs the surviving records by following parent indices
backwards after the final layer. The record format is unchanged.

## Anisotropy

`biased_corr_calculate.jl` implements spatial and temporal two-reference copy
probes. SMC includes the warmup and both insertions in the biased ensemble.
The joint Born probability sums all reference branches, with one outcome shared
by them. Unprobed records do not have this same sampling law.

```julia
include("exm/Bulk_measure/biased/biased_corr_calculate.jl")
x = biased_reference_sample(8, 2, 1; gamma_even=0.9443045742873805,
    beta=0.1, warmup=8, final_periods=8, nparticles=1000)
```

The scan entry point matches mean temporal and antipodal spatial MI and returns
$\alpha=\operatorname{asinh}(1)L/(\pi t_*)$ using the existing cylinder ansatz.
Missing or ambiguous crossings return NaN. Its bootstrap resamples independent
SMC population estimates, preserving paired spatial/temporal covariance.
This is a direct probe calculation, not an inference from the ordinary density map.

```sh
julia --project=. exm/Bulk_measure/biased/biased_corr_calculate.jl 4 0.6 0.1 1 2 1,2,3 1 4 64 0.9 tmp/biased_reference_scan
```

Each seed shares its pre-insertion filtering population across the scan.
The prefix includes resampling at the warmup boundary whenever another
measurement follows. For a terminal spatial probe the last layer skips
resampling, exactly as in a standalone run.

To parallelize particles, start Julia with multiple threads and append
`--parallel-particles` to the scan command, or pass `parallel_particles=true`
to `run_biased_correlation_scan`. Draws follow the same order in both modes.

The ED routines `simulate_biased_born`, `simulate_biased_smc`,
`biased_reference_sample` and `run_biased_correlation_scan` accept
`fast_reductions=true`. The scan CLI accepts `--fast-reductions` with or
without `--parallel-particles`. This option uses SIMD sums on contiguous
Fibonacci paths for both projector probabilities. Floating-point rounding
can change a draw or resampling decision near a threshold. Leave it off
to reproduce the default summation order. A scan using this option stores
`fast_reductions=true` in each population file. A missing key means false.

## Lyapunov spectrum

```julia
include("exm/Bulk_measure/biased/biased_lyapunov.jl")
p = simulate_biased_smc(8, 32; gamma_even=0.9443045742873805,
    beta=0.1, nparticles=1000, terminal_half_strength=true)
qr = biased_lyapunov_spectrum(p; n_states=5, sector=:tau)
# Existing gamma/periods/samples/weights ensemble files are also accepted:
# qr = biased_lyapunov_spectrum("path/to/beta0.1_run1_records.jld2"; n_states=5)
```

The QR factors are the physical Kraus maps. Bias changes the record weights,
and no additional scalar bias is inserted into the product. Outputs are running
QR estimates per complete period, with absorbing $-\infty$ rank losses included
in the weighted mean. They are not finite-time singular-value exponents or energy
levels. A spectral gap requires a separate late-time convergence analysis.

`biased_lyapunov_spectrum(p; sector=:trivial/:tau)` resolves a QR sector on the
existing population. In contrast, `simulate_biased_lyapunov(...; sector)` projects
the sampling initial state into that sector before generating records. Each
sector-initialized ensemble has its own normalization. Use `sector=:all` for
the mixed-sector sampling state and unrestricted QR frame.

## MPS dynamics

```julia
include("exm/Bulk_measure/biased/biased_monitored_mps.jl")
p = simulate_biased_smc_mps(8, 32; gamma_even=0.9443045742873805,
    beta=0.1, nparticles=1000, ess_threshold=0.9,
    reference_charge=true, cutoff=1e-12, maxdim=128)
```

Without `reference_charge`, the initial system state is the same all-zero pure
fusion path as the exact FE calculation, with a product spectator reference.
With it, the reference tags the $y=1$ and $y=\tau$ projections, retaining their
original weights. The MPS result stores FE, reference entropy, reference diagonal
and conditional half-chain EE dynamics, plus the staggered final EE profiles,
I3, charge expectations and projected occupation correlator. The reference
diagonal labels charge sectors only in charge-tagged mode.

`average_reference_entropy` is a filtering mean at each prefix; the genealogical
history times final weights gives `smoothed_reference_entropy` for the full
horizon. These are distinct tilted ensembles. For deterministic replay, supply
a complete `samples` matrix and `nparticles=1`; replay returns NaN for logZ.
One may replay MPS-generated records through `biased_lyapunov_spectrum` with
exact QR frames only at sizes where the full fusion basis remains practical.

Gate probabilities are evaluated before truncating the chosen MPS branch.
Check `max_discarded_weight`, `max_bond_dimension`, cutoff and bond-dimension
convergence. Initial charge projection also depends on cutoff/maxdim.

Both `simulate_biased_smc_mps` and `simulate_staggered_ssb_mps` accept
`backend=:array`. The default remains `backend=:itensor`. For example,

```julia
p = simulate_biased_smc_mps(16, 12; gamma_even=0.8, beta=0.5, nparticles=3,
    ess_threshold=0.99, seed=31, reference_charge=true, maxdim=32, backend=:array)
s = simulate_staggered_ssb_mps(16, 0.9, 0.6, 12; seed=9, maxdim=32, backend=:array)
```

The real array backend groups each Kraus gate by the two unchanged neighboring
fusion labels and carries the distant label across the periodic cut. It keeps
the full reference density matrix. A measurement can flip the central bit, so
bit parity cannot label the Schmidt blocks. Biased SMC observers receive
ITensorMPS snapshots. Returned states are also ITensorMPS objects.

For the final occupation correlator both backends prepare the same approximate
$|u\rangle=\Pi_\tau|\psi\rangle$ with twice the evolution bond cap. On the
encoded space, $Y^2=P_{\mathrm{fib}}+Y$, where $P_{\mathrm{fib}}$ projects
onto legal periodic fusion paths. Thus for $\varphi=(1+\sqrt{5})/2$ the
array backend evaluates the Gram matrix directly,

$$
C_{ij}=\frac{1}{5}\langle u|n_i
(P_{\mathrm{fib}}+\sqrt{5}\,Y+\varphi^{-2}I)n_j|u\rangle .
$$

This contraction includes any leakage outside the legal subspace and avoids
compressing each $\Pi_1 n_j|u\rangle$ separately. At finite bond dimension
the two estimators can therefore differ. Compare at increasing bond caps.
For biased SMC, `final_observables=false` skips these final contractions.

Save records and necessary physical observables on HPC, omitting `states` and
QR `final_frame`. Transfer compact collected summaries to FiboMIPT, not individual
particles or seed files. None of these entry points automatically submits jobs.

## Small-system checks

```sh
julia --startup-file=no --project=. -e 'include("exm/Bulk_measure/biased/test_BiasedMonitoredDynamics.jl"); include("exm/Bulk_measure/biased/test_BiasedExtensions.jl")'
```

The checks compare reference MI and normalization with complete record enumeration,
QR sums with the physical product determinant (including the terminal boundary),
and MPS records, weights, FE and entropies with ED across actual resampling events.
They establish small-system agreement, not large-system MPS convergence.
