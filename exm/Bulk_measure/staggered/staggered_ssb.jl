using FibonacciChain
using JLD2
using LinearAlgebra
using Random
isdefined(@__MODULE__, :_reference_pair_masks) || include("../reference_pair.jl")

isdefined(@__MODULE__, :_FibPathBlocks) || include("../fibonacci_path_blocks.jl")

struct _StaggeredGateMap
    blocks::_FibPathBlocks
    a::Float64
    b::Float64
    d::Float64
    vacuum::Float64
    tau::Float64
end

"""
    StaggeredGateCache(L)

Share the fusion-path blocks across all strengths, signs and frame columns.
Only the five scalar coefficients depend on the measurement parameters.
"""
struct StaggeredGateCache
    L::Int
    blocks::Dict{Int,_FibPathBlocks}
    maps::Dict{Tuple{Int,Float64,Bool},_StaggeredGateMap}
    lock::ReentrantLock
end

StaggeredGateCache(L::Integer) = StaggeredGateCache(Int(L), Dict(), Dict(), ReentrantLock())

function _staggered_gate_map(cache, basis, model, site, strength, sign)
    lock(cache.lock) do
        get!(cache.maps, (site, strength, sign)) do
            blocks = get!(cache.blocks,site) do
                _fib_path_blocks(basis,cache.L,site)
            end
            gate(rows) = measure_basismap(model, Float64(strength), basis[first(rows)], site, sign)
            zero = gate(blocks.zero)
            _StaggeredGateMap(blocks, zero.w1, zero.w2, gate(blocks.one).w1,
                gate(blocks.vacuum).w1, gate(blocks.tau).w1)
        end
    end
end

function _apply_staggered_gate!(out, states, gate::_StaggeredGateMap, input_scale=1.0)
    (; blocks, a, b, d, vacuum, tau) = gate
    return _fib_apply_blocks!(out, states, blocks, a, b, d, vacuum, tau, input_scale)
end

function _staggered_layer_gates(cache, basis, model, strengths, layer_sites)
    map(strengths, layer_sites) do strength, sites
        iszero(strength) && return nothing
        ntuple(sign -> [_staggered_gate_map(cache, basis, model, site, strength, sign == 2)
            for site in sites], 2)
    end
end

function _staggered_block_qr!(states, reflectors, log_stretches)
    # The real frame is tall and thin. Form Q in place after reading diag(R).
    LinearAlgebra.LAPACK.geqrf!(states, reflectors)
    for i in axes(states, 2)
        stretch = abs(states[i,i])
        isfinite(stretch) && stretch > 0 || error("Numerical QR breakdown in a finite-strength block")
        log_stretches[i] += log(stretch)
    end
    LinearAlgebra.LAPACK.orgqr!(states, reflectors)
    return nothing
end

function _staggered_reference_entropy!(reference_entropy, sector_probabilities, time, states)
    # The two columns have distinct Y eigenvalues, so their overlap vanishes.
    w₁ = sum(abs2, view(states, :, 1))
    wτ = sum(abs2, view(states, :, 2))
    weight = w₁ + wτ
    p₁, pτ = w₁ / weight, wτ / weight
    sector_probabilities[time, 1] = p₁
    sector_probabilities[time, 2] = pτ
    # Match the small-eigenvalue cutoff used by ee.
    reference_entropy[time] = (p₁ > 1e-8 ? -p₁ * log(p₁) : 0.0) +
        (pτ > 1e-8 ? -pτ * log(pτ) : 0.0)
    return nothing
end

function _staggered_layer_sites(L, λ_layers)
    n_layers = length(λ_layers)
    n_layers in (2, 3) || throw(ArgumentError("expected two or three layer strengths"))
    L >= 4 && L % n_layers == 0 || throw(ArgumentError("L must be at least 4 and divisible by $n_layers"))
    all(λ -> !isnan(λ) && λ >= 0, λ_layers) ||
        throw(ArgumentError("layer strengths must be nonnegative (Inf is the projective limit)"))
    return ntuple(layer -> layer:n_layers:Int(L), n_layers)
end

function _staggered_layer_metadata(λ_layers, layer_sites)
    if length(λ_layers) == 2
        λ_odd, λ_even = Float64.(λ_layers)
        return (; λ_even, λ_odd, γ_even=tanh(λ_even), γ_odd=tanh(λ_odd),
            measurement_sites_even=collect(layer_sites[2]), measurement_sites_odd=collect(layer_sites[1]),
            time_unit="complete_odd_then_even_period", layer_order="odd_then_even")
    end
    strengths = Float64.(λ_layers)
    return (; λ_layers=strengths, γ_layers=tanh.(strengths),
        measurement_sites_by_layer=map(collect, layer_sites), translation_period=3,
        time_unit="complete_three_layer_period", layer_order="mod3_1_2_0")
end

function _staggered_evolve_layer!(states, buffer, strength, sites,
    record, index, rng, samples, layer_gates)
    if iszero(strength)
        # Both outcomes are I/√2, so the normalized conditional state is unchanged.
        for event in eachindex(sites)
            record[index, event] = isnothing(samples) ? rand(rng) < 0.5 : samples[index, event]
        end
        return states, buffer, Float32(length(sites) * log(2))
    end
    free_energy = 0.0
    # At moderate finite strength, M_false + M_true is a scalar times I.
    # Use the direct map near the projective limit to avoid cancellation.
    complement_scale = strength <= 8 ? (1 + exp(-strength)) / sqrt(1 + exp(-2strength)) : 0.0
    # Apply a pending normalization when the next gate loads its inputs.
    # Keep the multiply before the gate to preserve branch probabilities.
    input_scale = 1.0
    for (event, site) in enumerate(sites)
        use_complement = false
        if isnothing(samples)
            gate = layer_gates[1][event]
            _apply_staggered_gate!(buffer, states, gate, input_scale)
            p₀ = sum(abs2, buffer)
            suppressed_vacuum = rand(rng) < p₀
            probability = suppressed_vacuum ? p₀ : 1 - p₀
            if !suppressed_vacuum
                if complement_scale > 0
                    use_complement = true
                else
                    gate = layer_gates[2][event]
                    _apply_staggered_gate!(buffer, states, gate, input_scale)
                end
            end
        else
            suppressed_vacuum = samples[index, event]
            gate = layer_gates[suppressed_vacuum ? 1 : 2][event]
            _apply_staggered_gate!(buffer, states, gate, input_scale)
            probability = sum(abs2, buffer)
        end
        probability > 0 && isfinite(probability) || error("Invalid branch at layer $index, site $site")
        scale = inv(sqrt(probability))
        if use_complement
            @. buffer = (complement_scale * (states * input_scale) - buffer) * scale
            input_scale = 1.0
        else
            input_scale = scale
        end
        states, buffer = buffer, states
        record[index, event] = suppressed_vacuum
        free_energy -= log(probability)
    end
    isone(input_scale) || (states .*= input_scale)
    return states, buffer, Float32(free_energy)
end

"""
    simulate_staggered_ssb(L, λ_even, λ_odd, t; mode=:Born, seed=1,
        sign=true, samples=nothing, compute_final_observables=true, return_state=false,
        period_observer=nothing, gate_cache=StaggeredGateCache(L))
    simulate_staggered_ssb(L, (λ₁, λ₂, λ₀), t; kwargs...)

Prepare |0> Π1|00…0> + |1> Πτ|00…0> with the original sector weights.
Each two-layer period applies odd sites 1:2:L, then even sites 2:2:L. With three
strengths, L must be divisible by 3 and each period measures the site classes
1, 2, 0 modulo 3 in that order. The Born instrument is covariant under
translation by three, with the same translation applied to its outcomes.
Each event uses K_s = exp(-λ Π_i^s) / sqrt(1+exp(-2λ)) at its layer strength.
Here sign=true labels the suppressed vacuum channel, and false the τ channel.
Use mode=:Born to sample K_s, or :sample for a fixed record (default: all sign).
Time counts complete periods; no endpoint half-strength layer is added.
For m layers, fixed samples have size (m*t,L÷m), in period and layer order.
Reference entropy is in nats and includes t=0. λ=Inf gives the exact projective limit.
The return value additionally carries final-state observables from
[`_staggered_final_observables`](@ref): per-reference-block subsystem entropy
scaling `final_subsystem_entropy`, Y expectations (`y_expectation` and
`y_expectation_by_reference`) and the τ-sector projected occupation correlation
`occupation_correlation_tau`. The large joint state is returned only when
`return_state=true`, such as for continuation. Set `compute_final_observables=false`
to obtain the entropy dynamics and measurement record without evaluating the final observables.
If supplied, `period_observer(t, state)` runs at t=0 and after each complete
period. Treat the passed state as read-only and copy it if retaining it.
Pass the same `gate_cache` to reuse measurement maps across calls at fixed L.
"""
simulate_staggered_ssb(L::Integer, λ_even::Real, λ_odd::Real, t::Integer; kwargs...) =
    simulate_staggered_ssb(L, (λ_odd, λ_even), t; kwargs...)

function simulate_staggered_ssb(
    L::Integer,
    λ_layers::Tuple{Vararg{Real}},
    t::Integer;
    mode::Symbol = :Born,
    seed::Integer = 1,
    sign::Bool = true,
    samples::Union{Nothing,BitMatrix} = nothing,
    compute_final_observables::Bool = true,
    return_state::Bool = false,
    period_observer = nothing,
    gate_cache::StaggeredGateCache = StaggeredGateCache(L),
)
    layer_sites = _staggered_layer_sites(L, λ_layers)
    gate_cache.L == L || throw(ArgumentError("gate cache was built for a different L"))
    n_layers = length(layer_sites)
    t >= 0 || throw(ArgumentError("t must be nonnegative"))
    mode ∈ (:Born, :sample) || throw(ArgumentError("mode must be :Born or :sample"))
    mode == :Born && samples !== nothing &&
        throw(ArgumentError("A fixed record requires mode=:sample"))
    record_size = (n_layers*t, L÷n_layers)
    if mode == :sample
        samples = isnothing(samples) ? BitMatrix(fill(sign, record_size)) : samples
        size(samples) == record_size || throw(DimensionMismatch("samples must have size $record_size"))
    end

    model = AnyonModel(FibonacciAnyon(), Int(L); pbc = true)
    basis = anyon_basis(model)
    initial_state = zeros(length(basis))
    initial_state[1] = 1
    ϕ = (1 + √5) / 2
    Ystate = [Fsymmetry_coef(model, path, first(basis)) for path in basis]
    state_y₁ = (Ystate .+ inv(ϕ) .* initial_state) ./ (ϕ + inv(ϕ))
    state_yτ = initial_state .- state_y₁
    states = hcat(state_y₁, state_yτ)
    states ./= norm(states)
    buffer = similar(states)

    rng = MersenneTwister(seed)
    strengths = map(λ -> isinf(λ) ? 1000.0 : Float64(λ), λ_layers)
    gates = _staggered_layer_gates(gate_cache, basis, model, strengths, layer_sites)
    record = falses(record_size)
    sample_free_energy = zeros(n_layers*t)
    reference_entropy = zeros(t+1)
    sector_probabilities = zeros(t+1, 2)
    _staggered_reference_entropy!(reference_entropy, sector_probabilities, 1, states)
    isnothing(period_observer) || period_observer(0, vec(states))

    for step in 1:t
        for layer in eachindex(layer_sites)
            index = n_layers*(step-1) + layer
            states, buffer, sample_free_energy[index] = _staggered_evolve_layer!(
                states, buffer, strengths[layer], layer_sites[layer],
                record, index, rng, samples, gates[layer])
        end
        _staggered_reference_entropy!(reference_entropy, sector_probabilities, step+1, states)
        isnothing(period_observer) || period_observer(step, vec(states))
    end

    joint_state = vec(states)
    final_observables = if compute_final_observables
        Y = topological_charge_map(model)
        result = _staggered_final_observables(model, joint_state, Y)
        (; (key => value for (key, value) in pairs(result) if key != :reference_weights)...)
    else
        (;)
    end
    state_record = return_state ? (; state = joint_state) : (;)

    return (;
        L=Int(L), _staggered_layer_metadata(λ_layers, layer_sites)...,
        t=Int(t), times=collect(0:t), mode, seed=Int(seed), sign,
        samples=record, sample_free_energy,
        initial_reference_entropy=first(reference_entropy), reference_entropy,
        sector_probabilities,
        initial_state="all_zero_fusion_path", reference_assignment="0:y=1; 1:y=tau",
        kraus_operator="exp(-lambda*Pi_i^s)/sqrt(1+exp(-2lambda))",
        sample_convention="true: suppressed vacuum channel; false: suppressed tau channel",
        enable_τ_eff=false,
        final_observables..., state_record...,
    )
end

"""
    staggered_reference_warmup(L, λ_even, λ_odd, warmup, seed;
        samples=nothing, gate_cache=StaggeredGateCache(L))

Evolve the physical all-zero state before reference insertion. The returned state,
measurement prefix, and RNG can be shared by [`staggered_reference_sample`](@ref)
at every temporal separation. `samples` optionally supplies a fixed record prefix.
"""
staggered_reference_warmup(L::Integer, λ_even::Real, λ_odd::Real, warmup::Int, seed::Int; kwargs...) =
    staggered_reference_warmup(L, (λ_odd, λ_even), warmup, seed; kwargs...)

function staggered_reference_warmup(
    L::Integer,
    λ_layers::Tuple{Vararg{Real}},
    warmup::Int,
    seed::Int;
    samples = nothing,
    gate_cache::StaggeredGateCache = StaggeredGateCache(L),
)
    plan = _staggered_reference_plan(L, λ_layers, gate_cache)
    return _staggered_reference_warmup(plan, warmup, seed, samples)
end

function _staggered_reference_plan(L, λ_layers, gate_cache)
    layer_sites = _staggered_layer_sites(L, λ_layers)
    gate_cache.L == L || throw(ArgumentError("gate cache was built for a different L"))
    model = AnyonModel(FibonacciAnyon(), Int(L); pbc=true)
    basis = anyon_basis(model)
    strengths = map(λ -> isinf(λ) ? 1000.0 : Float64(λ), λ_layers)
    gates = _staggered_layer_gates(gate_cache, basis, model, strengths, layer_sites)
    return (; L, λ_layers, layer_sites, basis, strengths, gates)
end

function _staggered_reference_warmup(plan, warmup, seed, samples)
    (; L, λ_layers, layer_sites, basis, strengths, gates) = plan
    min(warmup, seed) >= 0 || throw(ArgumentError("Times and seed must be nonnegative"))
    n_layers = length(layer_sites)
    record_size = (n_layers * warmup, L ÷ n_layers)
    if samples !== nothing
        size(samples, 2) == record_size[2] && size(samples, 1) >= record_size[1] ||
            throw(DimensionMismatch("Record must contain at least $record_size"))
    end

    initial_state = zeros(length(basis))
    initial_state[1] = 1
    current = reshape(initial_state, length(basis), 1)
    buffer = similar(current)
    rng = MersenneTwister(seed)
    record = falses(record_size)
    sample_free_energy = zeros(n_layers * warmup)
    for time in 0:warmup-1, layer in eachindex(layer_sites)
        index = n_layers * time + layer
        current, buffer, sample_free_energy[index] = _staggered_evolve_layer!(
            current, buffer, strengths[layer], layer_sites[layer],
            record, index, rng, samples, gates[layer])
    end
    return (;
        L=Int(L), λ_layers=map(Float64, λ_layers), warmup, seed,
        state=vec(current), samples=record, sample_free_energy, rng, strengths, gates,
    )
end

"""
    staggered_reference_sample(L, λ_even, λ_odd, separation, seed;
        warmup, final_periods, record=nothing, warmup_data=nothing,
        gate_cache=StaggeredGateCache(L))

Two-reference mutual information in the staggered circuit, starting from the
all-zero fusion path. Insert R1 after `warmup` periods and R2 after
`warmup + separation`; spatial probes use antipodal sites and temporal probes
use site `L÷2+1` twice. Evolve `final_periods` after the second insertion.
Pass a previous result as `record` to replay its measurement outcomes. A shared
[`staggered_reference_warmup`](@ref) result avoids recomputing the same prefix.
"""
staggered_reference_sample(L::Integer, λ_even::Real, λ_odd::Real, separation::Int, seed::Int; kwargs...) =
    staggered_reference_sample(L, (λ_odd, λ_even), separation, seed; kwargs...)

function staggered_reference_sample(L::Integer, λ_layers::Tuple{Vararg{Real}},
    separation::Int, seed::Int; kwargs...)
    return _staggered_reference_series(identity, L, λ_layers, (separation,), seed; kwargs...)
end

function _staggered_reference_steps!(current, buffer, times, layer_sites, data, samples, costs, rng, fixed)
    for time in times, layer in eachindex(layer_sites)
        index = length(layer_sites) * time + layer
        current, buffer, costs[index] = _staggered_evolve_layer!(
            current, buffer, data.strengths[layer], layer_sites[layer],
            samples, index, rng, fixed, data.gates[layer])
    end
    return current, buffer
end

# Temporal probes have identical histories up to R2. The scan consumes
# each result immediately and can reuse its private pair buffers. Other
# callers retain independent states even if they keep every result.
function _staggered_reference_series(emit, L, λ_layers, separations, seed;
    warmup::Int,
    final_periods::Int,
    record = nothing,
    warmup_data = nothing,
    gate_cache::StaggeredGateCache = StaggeredGateCache(L),
    masks = nothing,
    pair_buffers = nothing,
)
    layer_sites = _staggered_layer_sites(L, λ_layers)
    gate_cache.L == L || throw(ArgumentError("gate cache was built for a different L"))
    min(warmup, first(separations), final_periods, seed) >= 0 ||
        throw(ArgumentError("Times and seed must be nonnegative"))
    record !== nothing && warmup_data !== nothing &&
        throw(ArgumentError("Pass either record or warmup_data, not both"))
    n_layers = length(layer_sites)
    max_time = warmup + last(separations)
    record_size = (n_layers * (max_time + final_periods), L ÷ n_layers)
    if record !== nothing
        size(record.samples) == record_size ||
            throw(DimensionMismatch("Record dimensions must be $record_size"))
    end
    fixed_samples = isnothing(record) ? nothing : record.samples
    warmup_data = isnothing(warmup_data) ? staggered_reference_warmup(
        L, λ_layers, warmup, seed; samples=fixed_samples, gate_cache) : warmup_data
    warmup_data.L == L && warmup_data.λ_layers == map(Float64, λ_layers) &&
        warmup_data.warmup == warmup && warmup_data.seed == seed ||
        throw(ArgumentError("warmup_data parameters do not match the reference sample"))

    isnothing(masks) && (masks = _reference_pair_masks(L))
    x2 = L ÷ 2 + 1
    x1 = first(separations) == 0 ? 1 : x2
    bits2 = masks.temporal
    bits1 = x1 == x2 ? bits2 : masks.spatial
    current = _copy_reference_bit(reshape(warmup_data.state,:,1), bits1)
    buffer = similar(current)
    rng = copy(warmup_data.rng)
    prefix = falses(n_layers*max_time, L÷n_layers)
    costs = zeros(n_layers*max_time)
    prefix[1:n_layers*warmup,:] .= warmup_data.samples
    costs[1:n_layers*warmup] .= warmup_data.sample_free_energy
    start = warmup
    result = nothing
    for separation in separations
        stop = warmup + separation
        current, buffer = _staggered_reference_steps!(current, buffer, start:stop-1, layer_sites,
            warmup_data, prefix, costs, rng, fixed_samples)
        start = stop
        total = stop + final_periods
        samples = falses(n_layers*total,L÷n_layers)
        sample_free_energy = zeros(n_layers*total)
        rows = 1:n_layers*stop
        @views samples[rows,:] .= prefix[rows,:]
        @views sample_free_energy[rows] .= costs[rows]
        pair, scratch = isnothing(pair_buffers) ?
            (similar(current,size(current,1),4), similar(current,size(current,1),4)) : pair_buffers
        _copy_reference_bit!(pair, current, bits2)
        pair, _ = _staggered_reference_steps!(pair, scratch, stop:total-1, layer_sites, warmup_data,
            samples, sample_free_energy, copy(rng), fixed_samples)
        s1, s2, s12 = _reference_pair_entropies(pair)
        result = emit((;
            L=Int(L), _staggered_layer_metadata(λ_layers, layer_sites)...,
            seed, warmup, separation, final_periods, x1, x2,
            layers_per_period=n_layers, insertion="copy", circuit="staggered",
            enable_τ_eff=false, correlation=s1+s2-s12, reference_entropies=[s1, s2, s12],
            state=vec(pair), samples, sample_free_energy, initial_state="all_zero_fusion_path",
            sample_convention="true: suppressed vacuum channel; false: suppressed tau channel",
        ))
    end
    return result
end

# Fibonacci rank of a legal open path is the sum of F_{k+2} for its
# occupied bits k (counting from zero at the right). The periodic basis
# is sorted, so the left rank advances by one at each prefix change.
function _staggered_entropies!(entropies, basis, blocks, weights, L)
    dim = size(blocks,1)
    right = ones(Int,dim)
    left = similar(right)
    f, next = 1, 2
    for n in 1:L-1
        last, rows = -1, 0
        @inbounds for i in eachindex(basis)
            path = Int(basis[i])
            prefix = path >> n
            rows += prefix != last
            last = prefix
            left[i] = rows
            right[i] += f * ((path >> (n-1)) & 1)
        end
        coeff = zeros(eltype(blocks), rows, next)
        for r in axes(blocks,2)
            weights[r] > 0 || continue
            scale = inv(sqrt(weights[r]))
            @inbounds for i in eachindex(basis)
                coeff[left[i],right[i]] = blocks[i,r] * scale
            end
            rho = rows <= next ? coeff*coeff' : coeff'*coeff
            entropies[L-n,r] = ee(rho)
        end
        f, next = next, f + next
    end
    return entropies
end

"""
    _staggered_final_observables(model, joint_state, Y)

Final-state observables of a `simulate_staggered_ssb` joint state (system ⊗ one
reference qubit, blocks ordered 0:y=1, 1:y=τ):

- `final_subsystem_entropy[x, r]`: von Neumann entropy of the normalized
  reference block `r` restricted to sites `1:x`, for `x = 1:L-1` (subsystem
  scaling of each sector's conditional pure state; NaN for zero-weight blocks);
- `y_expectation_by_reference[r]`: `<Y>` within block `r`;
- `reference_weights[r]`: squared norms of the blocks (match the final
  `sector_probabilities` row);
- `y_expectation`: weight-averaged `<Y>` of the physical state;
- `occupation_correlation_tau`, `occupation_weight_tau`: the
  `staggered_projected_occupation_correlation` result in the τ sector.
"""
function _staggered_final_observables(model, joint_state, Y)
    L = model.N
    blocks = reshape(joint_state, :, 2)
    subsystem_sizes = collect(1:L-1)
    final_subsystem_entropy = fill(NaN, L - 1, 2)
    y_expectation_by_reference = fill(NaN, 2)
    reference_weights = zeros(2)
    for reference in 1:2
        ψ = blocks[:, reference]
        w = sum(abs2, ψ)
        reference_weights[reference] = w
        w > 0 || continue
        y_expectation_by_reference[reference] = real(dot(ψ, Y * ψ)) / w
    end
    _staggered_entropies!(final_subsystem_entropy, anyon_basis(model), blocks, reference_weights, L)
    y_expectation = sum(
        w * y for (w, y) in zip(reference_weights, y_expectation_by_reference) if !isnan(y)
    ) / sum(reference_weights)
    occupation = staggered_projected_occupation_correlation(L, joint_state; Y = Y)
    return (;
        subsystem_sizes, final_subsystem_entropy,
        y_expectation_by_reference, reference_weights, y_expectation,
        occupation_correlation_tau = occupation.correlation,
        occupation_weight_tau = occupation.weight_tau,
        occupation_operator = occupation.operator,
        occupation_ordering = occupation.ordering,
        final_observables_note = "blocks of the final joint state, ordered 0:y=1, 1:y=tau; entropies in nats",
    )
end

"""
    staggered_projected_occupation_correlation(L, state; sites=collect(1:L), sector=:tau, Y=nothing)
    staggered_projected_occupation_correlation(result; kwargs...)

Equal-time C[i,j] = <O_i O_j†> with O_i = Πτ n_i Π1, where n_i is the
fusion-path bit-1 occupation. Set sector=:one for O_i = Π1 n_i Πτ.
Accepts a physical state or the joint state with one reference qubit returned
by simulate_staggered_ssb. The reference is traced out; sector weights are
retained without conditioning. A supplied Y can be reused across trajectories.

Returns the complex correlation matrix, τ-sector weight, sites and operator
metadata. For an ensemble, average abs.(correlation) per trajectory, not the
absolute value of the ensemble-averaged complex matrix. The result wrapper
evaluates the saved final state without replaying its measurement record.
"""
function staggered_projected_occupation_correlation(
    L::Integer,
    state::AbstractVector;
    sites = collect(1:L),
    sector::Symbol = :tau,
    Y = nothing,
)
    L >= 4 || throw(ArgumentError("L must be at least 4"))
    sector ∈ (:tau, :one) || throw(ArgumentError("sector must be :tau or :one"))
    !isempty(sites) && allunique(sites) &&
        all(i -> i isa Integer && 1 <= i <= L, sites) ||
        throw(ArgumentError("sites must be distinct integers in 1:L"))
    model = AnyonModel(FibonacciAnyon(), Int(L); pbc = true)
    basis = anyon_basis(model)
    dimension = length(basis)
    length(state) ∈ (dimension, 2dimension) ||
        throw(DimensionMismatch("Expected a physical state or a state with one reference qubit"))
    norm_squared = sum(abs2, state)
    all(isfinite, state) && isfinite(norm_squared) && norm_squared > 0 ||
        throw(ArgumentError("Invalid trajectory state"))
    Y = isnothing(Y) ? topological_charge_map(model) : Y
    size(Y) == (dimension, dimension) || throw(DimensionMismatch("Invalid Y matrix"))
    occupations = [Float64(path[L-site+1]) for path in basis, site in sites]
    states = reshape(state, dimension, :)
    ϕ = (1 + √5) / 2
    denominator = ϕ + inv(ϕ)
    tau_states = (ϕ .* states .- Y * states) ./ denominator
    sector_states = sector == :tau ? tau_states : states .- tau_states
    frame = zeros(promote_type(eltype(state), eltype(Y), Float64), length(state), length(sites))
    for reference in axes(states, 2)
        # Each block contains O_i†|ψ_reference>; the Gram matrix traces the reference.
        block = occupations .* sector_states[:, reference]
        block = sector == :tau ? (Y * block .+ inv(ϕ) .* block) ./ denominator :
            (ϕ .* block .- Y * block) ./ denominator
        frame[(reference-1)*dimension+1:reference*dimension, :] = block
    end
    return (;
        correlation = frame' * frame / norm_squared,
        weight_tau = sum(abs2, tau_states) / norm_squared,
        sites = collect(sites), sector,
        operator = sector == :tau ? "O_i = Pi_tau n_i Pi_1; n_i = fusion-path bit 1 occupation" :
            "O_i = Pi_1 n_i Pi_tau; n_i = fusion-path bit 1 occupation",
        ordering = "C[i,j] = <O_sites[i] O_sites[j]^dagger>; reference traced without sector conditioning",
    )
end

staggered_projected_occupation_correlation(result::NamedTuple; kwargs...) =
    staggered_projected_occupation_correlation(result.L, result.state; kwargs...)

"""
    staggered_lyapunov_spectrum(L, λ_even, λ_odd, samples;
        n_states=10, sector=:all, seed=0, rank_rtol=100eps(Float64),
        gate_cache=StaggeredGateCache(L), qr_block_strength=8.0)
    staggered_lyapunov_spectrum(L, (λ₁, λ₂, λ₀), samples; kwargs...)

Running QR estimates along a measurement record from [`simulate_staggered_ssb`](@ref).
Each period uses the same layer order as the trajectory, with the physical Kraus
normalization exp(-λ Π_i^s)/sqrt(1+exp(-2λ)). The record labels the suppressed
channel, so its bits are complemented when calling the native measurement map.

For finite strengths no larger than `qr_block_strength`, QR is performed on
blocks of Kraus maps whose summed strength stays within that bound. Every
period ends at a QR boundary. The bound limits the block condition number to
at most `exp(qr_block_strength)`. Set it to zero to use QR after each finite
local factor. In mixed projective circuits and at larger strengths, finite
gates are subdivided into factors of strength at most one. Each commuting
projective layer is treated as one orthogonal projector before rank detection
and QR, to avoid amplifying nullspace roundoff between projectors.
These are running QR estimates, not finite-time singular-value exponents.
`terminal_half_strength=true` halves only the last layer's strength, for replay
of records generated with the legacy terminal boundary convention.

Only `λ=Inf` permits rank loss. Its numerical rank is determined from the singular
values of the projected orthonormal frame, using `rank_rtol` relative to the unit
operator norm of an orthogonal projector. The leading independent QR columns are
retained; annihilated trailing directions have absorbing `-Inf` stretches and
exponents. `numerical_rank` records the retained frame size after each period,
capped by `n_states`. Rank decisions near the tolerance require a precision or
`rank_rtol` convergence check; they are not exact algebraic rank certificates.
An unresolved leading QR flag raises an error instead of propagating a spurious
frame. A zero product returns an empty frame and `-Inf` exponents.

`sector=:trivial` selects y=1 (Y eigenvalue ϕ); `:tau` selects y=τ (-1/ϕ).
The frame is projected into that sector initially and after each period. The
latter QR correction is included in the stretches; `sector_leakage` measures
leakage before correction. Every exact Fibonacci Kraus map commutes with Y.

`free_energy_spectrum` is `-lyapunov_exponents`. In the even-only projective,
fixed-record limits (λ_even=Inf, λ_odd=0), surviving rates approach -L*log(2)/4,
including the scalar odd-layer Kraus normalization. Random-record product ranks
are not zero-mode counts of a fixed projector Hamiltonian. Ensemble averages
must retain `-Inf`; finite-only conditional means describe a different ensemble.
"""
staggered_lyapunov_spectrum(L::Integer, λ_even::Real, λ_odd::Real, samples::BitMatrix; kwargs...) =
    staggered_lyapunov_spectrum(L, (λ_odd, λ_even), samples; kwargs...)

function staggered_lyapunov_spectrum(
    L::Integer,
    λ_layers::Tuple{Vararg{Real}},
    samples::BitMatrix;
    n_states::Int = 10,
    sector::Symbol = :all,
    seed::Integer = 0,
    rank_rtol::Real = 100eps(Float64),
    gate_cache::StaggeredGateCache = StaggeredGateCache(L),
    qr_block_strength::Real = 8.0,
    terminal_half_strength::Bool = false,
)
    layer_sites = _staggered_layer_sites(L, λ_layers)
    gate_cache.L == L || throw(ArgumentError("gate cache was built for a different L"))
    n_layers = length(layer_sites)
    isfinite(rank_rtol) && 0 < rank_rtol < 1 ||
        throw(ArgumentError("rank_rtol must lie strictly between zero and one"))
    0 <= qr_block_strength <= 8 || throw(ArgumentError("qr_block_strength must be in [0,8]"))
    block_qr = qr_block_strength > 0 && maximum(λ_layers) <= qr_block_strength
    sector ∈ (:all, :trivial, :tau) ||
        throw(ArgumentError("sector must be :all, :trivial (y=1) or :tau (y=τ)"))
    D, n_cols = size(samples)
    D % n_layers == 0 || throw(ArgumentError("samples must contain complete $n_layers-layer periods"))
    periods = D ÷ n_layers
    n_cols == L ÷ n_layers || throw(DimensionMismatch("samples must have $(L÷n_layers) columns, got $n_cols"))

    model = AnyonModel(FibonacciAnyon(), Int(L); pbc = true)
    basis = anyon_basis(model)
    l = length(basis)

    ϕ = (1 + √5) / 2
    y_eigenvalue = sector == :trivial ? ϕ : -inv(ϕ)
    y_other = sector == :trivial ? -inv(ϕ) : ϕ
    sector_dimension = sector == :all ? l : topological_sector_dimension(model, sector)
    Y = sector == :all ? nothing : topological_charge_map(model)
    project_frame(states, y_states) = (y_states .- y_other .* states) ./ (y_eigenvalue - y_other)
    1 <= n_states <= sector_dimension || throw(ArgumentError(
        "n_states must be between 1 and the $sector sector dimension $sector_dimension",
    ))
    k = n_states

    # A generic frame avoids the missing support of coordinate basis vectors.
    rng = MersenneTwister(seed)
    states = randn(rng, Float64, l, k)
    factor = qr(Y === nothing ? states : project_frame(states, Y * states))
    minimum(abs.(diag(factor.R))) > 100eps(Float64) || error(
        "the random frame is rank deficient after $sector projection; try another seed",
    )
    states = Matrix(factor.Q)[:, 1:k]
    scratch = block_qr ? similar(states) : states
    reflectors = zeros(k)
    local_log_stretches = fill(-Inf, k, periods)
    numerical_rank = zeros(Int, periods)
    sector_leakage = sector == :all ? Float64[] : fill(NaN, periods)

    strengths = map(Float64, λ_layers)
    gates = block_qr ? _staggered_layer_gates(gate_cache, basis, model, strengths, layer_sites) : nothing
    for step in 1:periods
        k_now = size(states, 2)
        k_now == 0 && break
        local_log_stretches[1:k_now, step] .= 0
        block_strength = 0.0
        log_stretches = view(local_log_stretches, 1:k_now, step)
        for (layer, λ) in enumerate(λ_layers)
            terminal_half_strength && step == periods && layer == n_layers && (λ /= 2)
            sites = layer_sites[layer]
            if λ == 0
                local_log_stretches[1:k_now, step] .-= length(sites) * log(2) / 2
                continue
            end
            if block_qr
                for (column, site) in enumerate(sites)
                    if block_strength + λ > qr_block_strength
                        _staggered_block_qr!(states, reflectors, log_stretches)
                        block_strength = 0.0
                    end
                    sign = !samples[n_layers*(step-1)+layer, column]
                    gate = λ == strengths[layer] ? gates[layer][sign ? 2 : 1][column] :
                        _staggered_gate_map(gate_cache, basis, model, site, Float64(λ), sign)
                    _apply_staggered_gate!(scratch, states, gate)
                    states, scratch = scratch, states
                    block_strength += λ
                end
                continue
            end
            if isinf(λ)
                # All gates in this layer commute. Intermediate QR can promote
                # nullspace roundoff to a spurious unit vector.
                buffer = similar(states)
                for (column, site) in enumerate(sites)
                    sign = !samples[n_layers*(step-1)+layer, column]
                    gate = _staggered_gate_map(gate_cache, basis, model, site, 1000.0, sign)
                    _apply_staggered_gate!(buffer, states, gate)
                    states, buffer = buffer, states
                end
                # SVD determines the rank only. Preserve the ordered QR flag.
                retained = count(>(rank_rtol), svdvals(states))
                local_log_stretches[retained+1:k_now, step] .= -Inf
                k_now = retained
                states = states[:, 1:k_now]
                k_now == 0 && break
                factor = qr!(states)
                stretches = abs.(diag(factor.R))
                all(>(rank_rtol), stretches) ||
                    error("Unresolved leading QR flag at period $step, layer $layer; increase precision or check rank_rtol")
                local_log_stretches[1:k_now, step] .+= log.(stretches)
                states = Matrix(factor.Q)
                continue
            end
            # Subdivide finite strengths to avoid the τ >= 100 sentinel.
            n_substeps = max(1, ceil(Int, λ))
            δ = Float64(λ / n_substeps)
            correction = (log1p(exp(-2δ)) - log1p(exp(-2λ)) / n_substeps) / 2
            for (column, site) in enumerate(sites)
                sign = !samples[n_layers*(step-1)+layer, column]
                gate = _staggered_gate_map(gate_cache, basis, model, site, δ, sign)
                for _ in 1:n_substeps
                    propagated = similar(states)
                    _apply_staggered_gate!(propagated, states, gate)
                    factor = qr!(propagated)
                    stretches = abs.(diag(factor.R))
                    all(isfinite, stretches) && minimum(stretches) > 0 ||
                        error("Numerical QR breakdown at period $step, site $site")
                    local_log_stretches[1:k_now, step] .+= log.(stretches) .+ correction
                    states = Matrix(factor.Q)
                end
            end
        end
        if block_strength > 0
            _staggered_block_qr!(states, reflectors, log_stretches)
        end
        numerical_rank[step] = k_now
        if Y !== nothing && k_now > 0
            y_states = Y * states
            sector_leakage[step] = norm(y_states - y_eigenvalue * states) / norm(states)
            factor = qr(project_frame(states, y_states))
            stretches = abs.(diag(factor.R))
            minimum(stretches) > 100eps(Float64) ||
                error("Numerical sector projection breakdown at period $step")
            local_log_stretches[1:k_now, step] .+= log.(stretches)
            states = Matrix(factor.Q)[:, 1:k_now]
        end
    end

    cumulative = cumsum(local_log_stretches; dims = 2)
    lyapunov_exponents = cumulative ./ reshape(collect(1:periods), 1, :)

    return (;
        local_log_stretches, lyapunov_exponents,
        free_energy_spectrum = -lyapunov_exponents,
        numerical_rank, rank_rtol = Float64(rank_rtol),
        frame_seed = Int(seed),
        method = block_qr ? "running_QR_estimates_per_bounded_block" :
            any(isinf, λ_layers) ? "running_QR_per_projective_layer_and_finite_substep" :
            "running_QR_estimates_per_local_factor",
        missing_value_convention = "-Inf: projective numerical rank loss; NaN is not a collapsed direction",
        sector, sector_dimension, sector_leakage, final_frame = states,
    )
end

"""
    staggered_lyapunov_spectrum(result; kwargs...)

Convenience wrapper taking the named tuple returned by
[`simulate_staggered_ssb`](@ref).
"""
function staggered_lyapunov_spectrum(result::NamedTuple; kwargs...)
    strengths = hasproperty(result, :λ_layers) ? result.λ_layers : (result.λ_odd, result.λ_even)
    return staggered_lyapunov_spectrum(result.L, strengths, result.samples; kwargs...)
end

"""
    simulate_staggered_sector_lyapunov(L, λ_even, λ_odd, t;
        sector=:trivial, n_states=10, trajectory_seed=1, seed=0,
        rank_rtol=100eps(Float64), gate_cache=StaggeredGateCache(L), qr_block_strength=8.0)
    simulate_staggered_sector_lyapunov(L, (λ₁, λ₂, λ₀), t; kwargs...)

Generate a Born trajectory from the normalized projection of the all-τ fusion
path into one topological charge sector, then compute its sector-restricted
running QR spectrum. `sector=:trivial` selects y=1 (Y=ϕ), while `:tau` selects
y=τ (Y=-1/ϕ). The layer order is the same as in [`simulate_staggered_ssb`](@ref).

Returns `(trajectory, spectrum)`. The trajectory contains the final physical
state, samples in the same suppressed-channel convention as
[`simulate_staggered_ssb`](@ref), layer free energies, and the normalized Y
expectation after every period. `seed` controls the initial QR frame and
`trajectory_seed` controls Born sampling independently.
"""
simulate_staggered_sector_lyapunov(L::Integer, λ_even::Real, λ_odd::Real, t::Integer; kwargs...) =
    simulate_staggered_sector_lyapunov(L, (λ_odd, λ_even), t; kwargs...)

function simulate_staggered_sector_lyapunov(
    L::Integer,
    λ_layers::Tuple{Vararg{Real}},
    t::Integer;
    sector::Symbol = :trivial,
    n_states::Int = 10,
    trajectory_seed::Integer = 1,
    seed::Integer = 0,
    rank_rtol::Real = 100eps(Float64),
    gate_cache::StaggeredGateCache = StaggeredGateCache(L),
    qr_block_strength::Real = 8.0,
)
    layer_sites = _staggered_layer_sites(L, λ_layers)
    gate_cache.L == L || throw(ArgumentError("gate cache was built for a different L"))
    n_layers = length(layer_sites)
    t >= 1 || throw(ArgumentError("t must be positive"))
    sector ∈ (:trivial, :tau) ||
        throw(ArgumentError("sector must be :trivial (y=1) or :tau (y=τ)"))

    model = AnyonModel(FibonacciAnyon(), Int(L); pbc = true)
    basis = anyon_basis(model)
    initial_state = zeros(Float64, length(basis))
    initial_state[1] = 1
    ϕ = (1 + √5) / 2
    y_eigenvalue = sector == :trivial ? ϕ : -inv(ϕ)
    y_other = sector == :trivial ? -inv(ϕ) : ϕ
    Y = topological_charge_map(model)
    state = (Y * initial_state .- y_other .* initial_state) ./ (y_eigenvalue - y_other)
    state_norm = norm(state)
    state_norm > 1e-14 || error("The all-τ path has zero weight in the $sector sector")
    states = reshape(state ./ state_norm, :, 1)
    buffer = similar(states)

    rng = MersenneTwister(trajectory_seed)
    strengths = map(λ -> isinf(λ) ? 1000.0 : Float64(λ), λ_layers)
    gates = _staggered_layer_gates(gate_cache, basis, model, strengths, layer_sites)
    samples = falses(n_layers*t, L÷n_layers)
    sample_free_energy = zeros(n_layers*t)
    y_expectation_values = zeros(t)

    for step in 1:t
        for layer in eachindex(layer_sites)
            index = n_layers*(step-1) + layer
            states, buffer, sample_free_energy[index] = _staggered_evolve_layer!(
                states, buffer, strengths[layer], layer_sites[layer],
                samples, index, rng, nothing, gates[layer])
        end
        state = vec(states)
        y_expectation_values[step] = real(dot(state, Y * state)) / sum(abs2, state)
    end

    spectrum = staggered_lyapunov_spectrum(
        L, λ_layers, samples;
        n_states, sector, seed, rank_rtol, gate_cache, qr_block_strength,
    )
    maximum(abs.(y_expectation_values .- y_eigenvalue)) < 1e-5 ||
        error("the Born trajectory left the $sector sector")
    all(leakage -> isnan(leakage) || leakage < 1e-9, spectrum.sector_leakage) ||
        error("the Lyapunov frame left the $sector sector")

    trajectory = (;
        L = Int(L), _staggered_layer_metadata(λ_layers, layer_sites)...,
        t = Int(t), sector, y_eigenvalue, trajectory_seed = Int(trajectory_seed),
        state, samples, sample_free_energy, y_expectation_values,
        sample_convention = "true: suppressed vacuum channel; false: suppressed tau channel",
    )
    return trajectory, spectrum
end

if abspath(PROGRAM_FILE) == @__FILE__
    entropy_only = "--entropy-only" in ARGS
    mod3 = "--mod3" in ARGS
    args = filter(arg -> arg ∉ ("--entropy-only", "--mod3"), ARGS)
    n_layers = mod3 ? 3 : 2
    length(args) >= n_layers+3 || error(
        "Usage: julia --project exm/Bulk_measure/staggered_ssb.jl " *
        "L lambda_even lambda_odd t Born|sample [seed] [sign] [output.jld2] [--entropy-only]\n" *
        "       julia --project exm/Bulk_measure/staggered_ssb.jl --mod3 " *
        "L lambda_1 lambda_2 lambda_0 t Born|sample [seed] [sign] [output.jld2] [--entropy-only]",
    )
    L = parse(Int, args[1])
    strengths = Tuple(parse.(Float64, args[2:n_layers+1]))
    λ_layers = mod3 ? strengths : reverse(strengths)
    t = parse(Int, args[n_layers+2])
    mode = Symbol(args[n_layers+3])
    seed = parse(Int, get(args, n_layers+4, "1"))
    sign = parse(Int, get(args, n_layers+5, "1")) == 1
    branch = mode == :Born ? "Born" : sign ? "sample_s1" : "sample_stau"
    root = mod3 ? "staggered_ssb/mod3" : "staggered_ssb"
    entropy_only && (root = joinpath(root, "reference_entropy"))
    parameter_dir = mod3 ? "lambda_1$(strengths[1])_lambda_2$(strengths[2])_lambda_0$(strengths[3])" :
        "lambda_even$(strengths[1])_lambda_odd$(strengths[2])"
    output = get(args, n_layers+6, joinpath(
        @__DIR__, "../data/Bulk_measure", root, branch,
        "L$L", parameter_dir, "t$t", "trajectory_seed$seed.jld2",
    ))
    ispath(output) && error("Output already exists: $output")
    gate_cache = StaggeredGateCache(L)
    result = simulate_staggered_ssb(L, λ_layers, t; mode, seed, sign,
        compute_final_observables = !entropy_only, gate_cache)
    if !entropy_only
        n_states = min(10, length(anyon_basis(AnyonModel(FibonacciAnyon(), L; pbc = true))))
        spectrum = staggered_lyapunov_spectrum(result; n_states = n_states, gate_cache)
        result = (; result...,
            n_states,
            local_log_stretches = spectrum.local_log_stretches,
            lyapunov_exponents = spectrum.lyapunov_exponents,
            free_energy_spectrum = spectrum.free_energy_spectrum,
            numerical_rank = spectrum.numerical_rank,
            rank_rtol = spectrum.rank_rtol,
            frame_seed = spectrum.frame_seed,
            lyapunov_method = spectrum.method,
            missing_value_convention = spectrum.missing_value_convention,
        )
    end
    mkpath(dirname(abspath(output)))
    JLD2.jldsave(output; result...)
    println("Saved $output")
    println("S_R(0)=$(first(result.reference_entropy)), S_R(t)=$(last(result.reference_entropy))")
    !entropy_only && t > 0 && println("final running QR estimates: $(spectrum.lyapunov_exponents[:, end])")
end
