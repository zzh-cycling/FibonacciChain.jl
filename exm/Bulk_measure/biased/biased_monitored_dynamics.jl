using FibonacciChain
using LinearAlgebra
using Random
using Statistics

"""Eq. (VI) convention: h = beta * atanh(gamma) / 2; fixed beta requires gamma < 1."""
function bias_field(beta::Real, gamma::Real)
    isfinite(beta) && 0 <= gamma < 1 || throw(ArgumentError("finite beta and 0 <= gamma < 1 required; use finite h at gamma=1"))
    return beta * atanh(gamma) / 2
end

"""
    biased_record_scores(samples; gamma_even, gamma_odd)

Read the existing suppressed-channel convention: true suppresses vacuum, hence
s=-1; false suppresses tau, hence s=+1. Rows alternate odd then even layers.
Returns prefix scores at complete periods, including t=0. At beta=0 and gamma=1
use a separate finite-h definition instead of these beta scores.
"""
function biased_record_scores(samples::AbstractMatrix{Bool}; gamma_even, gamma_odd)
    iseven(size(samples, 1)) || throw(DimensionMismatch("need complete odd/even periods"))
    strengths = (bias_field(1, gamma_odd), bias_field(1, gamma_even))
    t = size(samples, 1) ÷ 2
    A = zeros(Int, t+1)
    B_odd, B_even = zeros(t+1), zeros(t+1)
    for step in 1:t
        odd = sum(s -> s ? -1 : 1, samples[2step-1, :])
        even = sum(s -> s ? -1 : 1, samples[2step, :])
        A[step+1] = A[step] + odd + even
        B_odd[step+1] = B_odd[step] + strengths[1]*odd
        B_even[step+1] = B_even[step] + strengths[2]*even
    end
    return (; times=collect(0:t), A, B_odd, B_even)
end

"""Self-normalized importance mean, ESS and log(Z1) estimate for independent Born records."""
function tilted_mean(values::AbstractVector, logweights::AbstractVector)
    length(values) == length(logweights) > 0 || throw(DimensionMismatch("empty or mismatched samples"))
    all(isfinite, values) && all(x -> isfinite(x) || x == -Inf, logweights) ||
        throw(ArgumentError("invalid values or logweights"))
    shift = maximum(logweights)
    isfinite(shift) || throw(ArgumentError("all weights vanish"))
    weights = exp.(logweights .- shift)
    normalization = sum(weights)
    weights ./= normalization
    ess = inv(sum(abs2, weights))
    return (; mean=sum(weights .* values), ess, ess_fraction=ess/length(weights),
        logZ=shift+log(normalization)-log(length(weights)), max_weight=maximum(weights))
end

"""Scan endpoint observables from matched Born records; scores are final B_odd+B_even."""
scan_bias(scores, values, betas) = [(; beta, tilted_mean(values, beta .* scores)...) for beta in betas]

# The projective native map with sign=true is Pi_1. Construct finite-gamma gates
# from it to avoid the native tau>=100 projective sentinel.
_biased_amplitudes(gamma) = (sqrt((1+gamma)/2), sqrt((1-gamma)/2))

function _biased_kraus!(branch, state, projected, vacuum, tau)
    @. branch = tau * state + (vacuum - tau) * projected
    return branch
end

function _biased_kraus(model, state, site, gamma, plus)
    Pstate = measuremap(model, Inf, state, site, true)
    a, b = _biased_amplitudes(gamma)
    vacuum, tau = plus ? (a, b) : (b, a)
    return _biased_kraus!(similar(state), state, Pstate, vacuum, tau)
end

function _biased_initial_state(basis, initial_state)
    dimension = length(basis)
    state = isnothing(initial_state) ? [1.0; zeros(dimension-1)] : collect(1.0 .* initial_state)
    state_norm = norm(state)
    length(state) == dimension && isfinite(state_norm) && state_norm > 0 ||
        throw(ArgumentError("invalid initial state"))
    return state ./ state_norm
end

function _biased_fields(gamma_odd, gamma_even, beta, h)
    all(g -> 0 <= g <= 1, (gamma_odd, gamma_even)) || throw(ArgumentError("invalid gamma"))
    fields = isnothing(h) ? (bias_field(beta, gamma_odd), bias_field(beta, gamma_even)) : (h, h)
    all(isfinite, fields) || throw(ArgumentError("finite h required"))
    return fields
end

isdefined(@__MODULE__, :_FibPathBlocks) || include("../fibonacci_path_blocks.jl")
_biased_projectors(basis, L) = [_fib_path_blocks(basis,L,site) for site in 1:L]

# The orthogonal F move resolves the squared norms of both projectors.
# Compute each directly, even in the projective limit, without subtracting
# an almost-unit probability from one.
# Contiguous runs expose SIMD reductions without gather loads. Use only
# on request: the changed summation order can affect threshold decisions.
function _biased_channel_weights(state, runs::_FibPathRuns)
    c = sqrt(2 / (1 + sqrt(5.0)))
    s = 2 / (1 + sqrt(5.0))
    pv = pt = 0.0
    @inbounds for r in axes(state,2)
        for (i,j,n) in runs.pairs
            @simd for k in 0:n-1
                x, y = state[i+k,r], state[j+k,r]
                pv += abs2(c*x + s*y)
                pt += abs2(s*x - c*y)
            end
        end
        for rows in runs.vacuum
            @simd for i in rows
                pv += abs2(state[i,r])
            end
        end
        for rows in runs.tau
            @simd for i in rows
                pt += abs2(state[i,r])
            end
        end
    end
    return pv, pt
end

function _biased_channel_weights(state, gate::_FibPathBlocks, fast_reductions=false)
    if fast_reductions && !isnothing(gate.runs)
        return _biased_channel_weights(state, gate.runs)
    end
    c = sqrt(2 / (1 + sqrt(5.0)))
    s = 2 / (1 + sqrt(5.0))
    pv = pt = 0.0
    @inbounds for r in axes(state,2)
        @simd for k in eachindex(gate.zero)
            x, y = state[gate.zero[k],r], state[gate.one[k],r]
            pv += abs2(c*x + s*y)
            pt += abs2(s*x - c*y)
        end
        @simd for k in eachindex(gate.vacuum)
            pv += abs2(state[gate.vacuum[k],r])
        end
        @simd for k in eachindex(gate.tau)
            pt += abs2(state[gate.tau[k],r])
        end
    end
    return pv, pt
end

function _biased_apply!(state, gate, vacuum, tau, scale)
    s = 2 / (1 + sqrt(5.0))
    a = (vacuum*s + tau*s^2)*scale
    b = ((vacuum-tau)*s*sqrt(s))*scale
    d = (vacuum*s^2 + tau*s)*scale
    return _fib_apply_blocks!(state, state, gate, a, b, d, vacuum*scale, tau*scale)
end

"""
    simulate_biased_born(L, t; gamma_even, gamma_odd=gamma_even, seed=1,
                         initial_state=nothing)

Unmodified Born sampling, full odd-then-even periods, all-zero fusion-path
initial state by default. Returns physical replay record, prefix scores and
logp (normalized Kraus probabilities). No bias is applied during evolution.
Final state is returned in memory for observable evaluation; no files are written.
Set `fast_reductions=true` for contiguous SIMD sums. The default retains the
original order for seed replay, including near a sampling threshold.
"""
function simulate_biased_born(L::Int, t::Int; gamma_even::Real,
    gamma_odd::Real=gamma_even, seed::Integer=1, initial_state=nothing, fast_reductions::Bool=false)
    L >= 4 && iseven(L) && t >= 0 || throw(ArgumentError("need even L>=4 and t>=0"))
    bias_field(1, gamma_even)
    bias_field(1, gamma_odd)
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    basis = anyon_basis(model)
    state = _biased_initial_state(basis, initial_state)
    gates = _biased_projectors(basis,L)
    rng = MersenneTwister(seed)
    samples = falses(2t, L÷2)
    logp = zeros(t+1)
    for step in 1:t
        logp[step+1] = logp[step]
        for (layer, gamma) in enumerate((gamma_odd, gamma_even))
            for (column, site) in enumerate(layer:2:L)
                a, b = _biased_amplitudes(gamma)
                pv, pt = _biased_channel_weights(state, gates[site], fast_reductions)
                pp = a^2*pv + b^2*pt
                0 <= pp <= 1+1e-12 || error("invalid Born probability")
                chosen_plus = rand(rng) < clamp(pp, 0, 1)
                probability = chosen_plus ? pp : b^2*pv + a^2*pt
                probability > 0 || error("sampled zero-probability branch")
                vacuum, tau = chosen_plus ? (a,b) : (b,a)
                _biased_apply!(state, gates[site], vacuum, tau, inv(sqrt(probability)))
                samples[2(step-1)+layer, column] = !chosen_plus
                logp[step+1] += log(probability)
            end
        end
    end
    scores = biased_record_scores(samples; gamma_even, gamma_odd)
    return (; L, t, gamma_even, gamma_odd, seed, samples, logp, scores..., state,
        sample_convention="true: suppressed vacuum; false: suppressed tau",
        time_unit="complete_odd_then_even_period")
end

function _biased_smc_step!(rng, state, gate, amplitudes, field, fast_reductions=false)
    a, b = amplitudes
    pv, pt = _biased_channel_weights(state, gate, fast_reductions)
    np, nm = sqrt(a^2*pv + b^2*pt), sqrt(b^2*pv + a^2*pt)
    plus, logC = _biased_smc_choice(rng, np, nm, field)
    vacuum, tau, n = plus ? (a,b,np) : (b,a,nm)
    _biased_apply!(state, gate, vacuum, tau, inv(n))
    return (plus ? 1 : -1), logC, -2log(n)
end

function _biased_smc_choice(rng, norm_plus, norm_minus, field)
    log_plus = 2log(norm_plus) + field
    log_minus = 2log(norm_minus) - field
    shift = max(log_plus, log_minus)
    isfinite(shift) || error("invalid tilted branch probabilities")
    weight_plus, weight_minus = exp(log_plus-shift), exp(log_minus-shift)
    total = weight_plus + weight_minus
    draw = rng isa Real ? rng : rand(rng)
    choose_plus = draw * total < weight_plus
    # e^(s*h) p_s / q_s = C for either outcome.
    return choose_plus, shift + log(total)
end

"""Charge-tagged all-zero state, with columns |0> Pi_1 psi and |1> Pi_tau psi."""
function biased_reference_initial_state(L::Int)
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    psi = _biased_initial_state(anyon_basis(model), nothing)
    phi = (1+sqrt(5.0))/2
    ypsi = topological_charge_map(model)*psi
    return hcat((ypsi .+ inv(phi).*psi)./sqrt(5), (phi.*psi .- ypsi)./sqrt(5))
end

function _biased_systematic_parents(rng, weights)
    n = length(weights)
    parents = Vector{Int}(undef, n)
    offset = rand(rng)
    parent, cumulative = 1, weights[1]
    for i in eachindex(parents)
        position = (i-1+offset)/n
        while parent < n && position >= cumulative
            parent += 1
            cumulative += weights[parent]
        end
        parents[i] = parent
    end
    return parents
end

# Uniform weights can round to ESS=N-eps; do not consume an extra resampling draw.
_biased_should_resample(ess,n,threshold) = ess < threshold*n - 100eps(Float64)*n

function _biased_layer!(states, gates, sites, amplitudes, field, rng, counts, costs,
    logweights, parity, samples, layer, workspace, fast_reductions)
    if isnothing(workspace)
        for (column,site) in enumerate(sites), particle in eachindex(states)
            outcome, logC, cost = _biased_smc_step!(rng, states[particle], gates[site], amplitudes, field, fast_reductions)
            costs[particle] += cost
            counts[parity,particle] += outcome
            samples[layer,column,particle] = outcome == -1
            logweights[particle] += logC
        end
        return
    end
    # Preserve serial site-then-particle draws. Write packed bits only after
    # joining the workers, since adjacent particles can share BitArray words.
    draws, bits = workspace
    for column in axes(draws,2), particle in axes(draws,1)
        draws[particle,column] = rand(rng)
    end
    Threads.@threads :static for particle in eachindex(states)
        for (column,site) in enumerate(sites)
            outcome, logC, cost = _biased_smc_step!(draws[particle,column], states[particle],
                gates[site], amplitudes, field, fast_reductions)
            costs[particle] += cost
            counts[parity,particle] += outcome
            bits[column,particle] = outcome == -1
            logweights[particle] += logC
        end
    end
    samples[layer,:,:] = bits
end

# Systematic parents are sorted. Give each sibling the buffer of an
# unselected particle. Never overwrite a parent still needed by the layer.
function _biased_descendants(states, parents)
    children = similar(states)
    spare = cursor = 1
    for i in eachindex(parents)
        src = states[parents[i]]
        if i == 1 || parents[i] != parents[i-1]
            children[i] = src
            continue
        end
        while cursor <= length(parents) && parents[cursor] <= spare
            parents[cursor] == spare && (spare += 1)
            cursor += 1
        end
        dest = states[spare]
        children[i] = size(dest) == size(src) && typeof(dest) == typeof(src) ?
            copyto!(dest, src) : copy(src)
        spare += 1
    end
    return children
end

# Keep one physical record per layer. Walk back through resampling only once
# at the end instead of copying the entire horizon at every resampling.
function _biased_trace_records!(samples, layers, ancestry)
    isempty(layers) && return samples
    n = size(samples,3)
    indices = collect(1:n)
    row = Matrix{Bool}(undef,size(samples,2),n)
    for k in reverse(eachindex(layers))
        indices = ancestry[k][indices]
        first_layer = k == 1 ? 1 : layers[k-1]+1
        for layer in first_layer:layers[k]
            @inbounds for p in 1:n, j in axes(row,1)
                row[j,p] = samples[layer,j,indices[p]]
            end
            samples[layer,:,:] = row
        end
    end
    return samples
end

"""
    simulate_biased_smc(L, t; gamma_even, gamma_odd=gamma_even, beta=0, h=nothing,
                        nparticles=1000, ess_threshold=0.5, seed=1, initial_state=nothing)

Estimate the tilted Born ensemble with a locally tilted proposal and the exact
per-event importance correction. `h` overrides beta for both layers, including
at gamma=1. The initial state and odd-then-even schedule match `simulate_biased_born`.
As in `simulate_biased_born`, `fast_reductions=true` changes the floating-point
summation order and can change resampling at a threshold.
Set `terminal_half_strength=true` to halve the final layer's lambda and bias
field, matching the legacy monitored-dynamics boundary convention.

Returns final `states`, normalized `weights`, and signed vacuum counts `A_odd`
and `A_even` for those same particles. `logZ` estimates the log normalizer of
the full record ensemble. `ess_history` gives ESS before resampling at each
layer, and `resampled_layers` lists the layers resampled. Set `ess_threshold=0`
to disable resampling. Estimate errors from independent runs, since descendants
of a resampled particle share the same history.
`record_free_energy` retains `-log P0(record)` along each surviving ancestry;
estimate its tilted mean with the returned final weights.
`initial_state` may be a physical vector or a matrix of joint-reference columns.
`state_transform(period,state)` applies norm-preserving reference insertions at
period boundaries, including period zero; it must preserve the physical row basis.
`period_observer(period,states,weights)` sees the normalized filtering population
after insertions and any resampling. Treat its arguments as read-only. Prefix
means and full-horizon means using final weights are different ensembles.
"""
function simulate_biased_smc(L::Int, t::Int; gamma_even::Real,
    gamma_odd::Real=gamma_even, beta::Real=0, h::Union{Nothing,Real}=nothing,
    nparticles::Int=1000, ess_threshold::Real=0.5, seed::Integer=1, initial_state=nothing,
    terminal_half_strength::Bool=false, state_transform=nothing, period_observer=nothing,
    parallel_particles::Bool=false, fast_reductions::Bool=false)
    return _biased_smc(L, t; gamma_even, gamma_odd, beta, h, nparticles, ess_threshold,
        seed, initial_state, terminal_half_strength, state_transform, period_observer,
        parallel_particles, fast_reductions)
end

# A reusable prefix is an in-memory filtering population before R1 or R2. Its last
# layer is an interior layer of every continuation, including the resampling
# decision. Keep the log weights and RNG exactly as in the uninterrupted run.
function _biased_smc(L, t; gamma_even, gamma_odd, beta, h, nparticles, ess_threshold,
    seed, initial_state, terminal_half_strength=false, state_transform=nothing,
    period_observer=nothing, parallel_particles=false, fast_reductions=false, prefix=nothing,
    continuing=false, transform_times=nothing, geometry=nothing)
    L >= 4 && iseven(L) && t >= 0 || throw(ArgumentError("need even L>=4 and t>=0"))
    nparticles > 0 || throw(ArgumentError("nparticles must be positive"))
    0 <= ess_threshold <= 1 || throw(ArgumentError("ess_threshold must be in [0,1]"))
    fields = _biased_fields(gamma_odd, gamma_even, beta, h)
    amplitudes = _biased_amplitudes.((gamma_odd, gamma_even))
    if isnothing(geometry)
        basis = anyon_basis(AnyonModel(FibonacciAnyon(), L; pbc=true))
        projector_maps = _biased_projectors(basis,L)
    else
        (; basis, projector_maps) = geometry
    end
    state = if !isnothing(prefix)
        nothing
    elseif initial_state isa AbstractMatrix
        size(initial_state,1)==length(basis) && size(initial_state,2)>0 &&
            isfinite(norm(initial_state)) && norm(initial_state)>0 ||
            throw(ArgumentError("invalid joint initial state"))
        normalize(collect(1.0 .* initial_state))
    else
        _biased_initial_state(basis, initial_state)
    end
    workspace = parallel_particles ? (Matrix{Float64}(undef,nparticles,L÷2),
        Matrix{Bool}(undef,L÷2,nparticles)) : nothing
    ancestry = Vector{Int}[]
    uniform_logweight = -log(nparticles)
    samples = falses(2t, L÷2, nparticles)
    ess_history = zeros(2t)
    resampled_layers = Int[]
    if isnothing(prefix)
        start = 0
        states = [copy(state) for _ in 1:nparticles]
        counts = zeros(Int, 2, nparticles)
        record_free_energy = zeros(nparticles)
        weights = fill(inv(nparticles), nparticles)
        logweights = fill(uniform_logweight, nparticles)
        logZ = 0.0
        rng = MersenneTwister(seed)
    else
        start = prefix.t
        start < t || error("a shared filtering prefix requires a nonempty continuation")
        # The scan advances its sole prefix in place. A branch starting
        # with a copy insertion already creates private state matrices.
        inserts = !isnothing(transform_times) && start in transform_times
        states = continuing || inserts ? prefix.states : copy.(prefix.states)
        counts = copy(prefix.counts)
        record_free_energy = copy(prefix.record_free_energy)
        weights = copy(prefix.weights)
        logweights = copy(prefix.logweights)
        logZ = prefix.logZ
        rng = copy(prefix.rng)
        samples[1:2start,:,:] .= prefix.samples
        ess_history[1:2start] .= prefix.ess_history
    end
    if !isnothing(state_transform) && (isnothing(transform_times) || start in transform_times)
        states = [state_transform(start, state) for state in states]
        all(state -> size(state,1)==length(basis) && isapprox(norm(state),1;atol=1e-10),states) ||
            error("state_transform must preserve normalization and the physical basis")
    end
    isnothing(period_observer) || period_observer(start, states, copy(weights))
    for layer in 2start+1:2t
        parity = isodd(layer) ? 1 : 2
        strength = parity == 1 ? gamma_odd : gamma_even
        half_terminal = terminal_half_strength && layer == 2t
        layer_amplitudes = half_terminal ? _biased_amplitudes(tanh(atanh(strength)/2)) : amplitudes[parity]
        layer_field = half_terminal ? fields[parity]/2 : fields[parity]
        _biased_layer!(states, projector_maps, parity:2:L, layer_amplitudes, layer_field,
            rng, counts, record_free_energy, logweights, parity, samples, layer, workspace, fast_reductions)

        shift = maximum(logweights)
        @. weights = exp(logweights - shift)
        total = sum(weights)
        log_total = log(total)
        weights ./= total
        logZ += shift + log_total
        @. logweights = logweights - shift - log_total
        ess_history[layer] = inv(sum(abs2, weights))
        if (continuing || layer < 2t) && _biased_should_resample(ess_history[layer],nparticles,ess_threshold)
            parents = _biased_systematic_parents(rng, weights)
            states = _biased_descendants(states, parents)
            push!(ancestry, parents)
            counts = counts[:, parents]
            record_free_energy = record_free_energy[parents]
            fill!(logweights, uniform_logweight)
            fill!(weights, inv(nparticles))
            push!(resampled_layers, layer)
        end
        if iseven(layer)
            time = layer÷2
            if !isnothing(state_transform) && (isnothing(transform_times) || time in transform_times)
                states = [state_transform(time, state) for state in states]
                all(state -> size(state,1)==length(basis) && isapprox(norm(state),1;atol=1e-10),states) ||
                    error("state_transform must preserve normalization and the physical basis")
            end
            isnothing(period_observer) || period_observer(time, states, copy(weights))
        end
    end
    _biased_trace_records!(samples, resampled_layers, ancestry)
    isnothing(prefix) || prepend!(resampled_layers, prefix.resampled_layers)
    if continuing
        return (; t, states, counts, weights, record_free_energy, logweights, logZ, rng,
            samples, ess_history, resampled_layers)
    end
    return (; states, samples, weights, record_free_energy, terminal_half_strength,beta,
        A_odd=counts[1, :], A_even=counts[2, :], logZ,
        ess_history, resampled_layers, L, t, gamma_even, gamma_odd, seed,
        h_odd=fields[1], h_even=fields[2])
end

# In the fusion basis both Kraus operators are diagonal. Rotate one
# index at a time, using F = F' = inv(F) on the (000,010) pairs.
function _biased_rotate_rows!(rho, gate)
    s = 2 / (1 + sqrt(5.0))
    c = sqrt(s)
    @inbounds for j in axes(rho,2)
        @simd for k in eachindex(gate.zero)
            i, l = gate.zero[k], gate.one[k]
            x, y = rho[i,j], rho[l,j]
            rho[i,j] = c*x + s*y
            rho[l,j] = s*x - c*y
        end
    end
    return rho
end

function _biased_density_step!(rho, scratch, gate, factors)
    vv, vt, tt = factors
    _biased_rotate_rows!(rho, gate)
    transpose!(scratch, rho)
    _biased_rotate_rows!(scratch, gate)
    # The zero row after the F move is vacuum, the one row is tau.
    for (columns, v, t) in ((gate.zero,vv,vt), (gate.vacuum,vv,vt),
                            (gate.one,vt,tt), (gate.tau,vt,tt))
        @inbounds for j in columns
            for i in gate.zero
                scratch[i,j] *= v
            end
            for i in gate.vacuum
                scratch[i,j] *= v
            end
            for i in gate.one
                scratch[i,j] *= t
            end
            for i in gate.tau
                scratch[i,j] *= t
            end
        end
    end
    _biased_rotate_rows!(scratch, gate)
    transpose!(rho, scratch)
    _biased_rotate_rows!(rho, gate)
    z = real(tr(rho))
    z > 0 && isfinite(z) || error("invalid tilted trace")
    rho ./= z
    return log(z)
end

"""
    exact_biased_density(L, t, rho0; gamma_even, gamma_odd=gamma_even, beta=0, h=nothing)

Small-system ED benchmark for linear first moments only. The local update
uses quadratic work and storage in the physical dimension. Finite h overrides
beta at every event and permits gamma=1. The normalization is global ensemble
normalization, not a locally normalized tilted trajectory proposal.
"""
function exact_biased_density(L::Int, t::Int, rho0::AbstractMatrix;
    gamma_even::Real, gamma_odd::Real=gamma_even, beta::Real=0, h::Union{Nothing,Real}=nothing)
    L >= 4 && iseven(L) && t >= 0 || throw(ArgumentError("need even L>=4 and t>=0"))
    hs = _biased_fields(gamma_odd, gamma_even, beta, h)
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    basis = anyon_basis(model)
    d = length(basis)
    size(rho0) == (d, d) && ishermitian(rho0) && isapprox(real(tr(rho0)), 1; atol=1e-10) ||
        throw(ArgumentError("need normalized Hermitian rho0 in fusion-path basis"))
    minimum(eigvals(Hermitian(rho0))) >= -1e-12 || throw(ArgumentError("rho0 must be positive"))
    t == 0 && return (; rho=copy(rho0), logZ=0.0)
    gates = _biased_projectors(basis,L)
    factors = map((gamma_odd,gamma_even),hs) do gamma,field
        a,b = _biased_amplitudes(gamma)
        plus = exp(field-abs(field))
        minus = exp(-field-abs(field))
        (plus*a^2 + minus*b^2, (plus+minus)*a*b, plus*b^2 + minus*a^2)
    end
    rho = Matrix{promote_type(eltype(rho0),Float64)}(rho0)
    scratch = similar(rho)
    logZ = 0.0
    for _ in 1:t, layer in 1:2, site in layer:2:L
        logZ += abs(hs[layer]) + _biased_density_step!(rho, scratch, gates[site], factors[layer])
    end
    # Remove roundoff between the two triangular halves so the returned
    # matrix passes the same Hermiticity check when used as the next input.
    LinearAlgebra.hermitianpart!(rho)
    return (; rho, logZ)
end
