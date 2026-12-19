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

"""
    simulate_biased_born(L, t; gamma_even, gamma_odd=gamma_even, seed=1,
                         initial_state=nothing)

Unmodified Born sampling, full odd-then-even periods, all-zero fusion-path
initial state by default. Returns physical replay record, prefix scores and
logp (normalized Kraus probabilities). No bias is applied during evolution.
Final state is returned in memory for observable evaluation; no files are written.
"""
function simulate_biased_born(L::Int, t::Int; gamma_even::Real,
    gamma_odd::Real=gamma_even, seed::Integer=1, initial_state=nothing)
    L >= 4 && iseven(L) && t >= 0 || throw(ArgumentError("need even L>=4 and t>=0"))
    bias_field(1, gamma_even)
    bias_field(1, gamma_odd)
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    state = _biased_initial_state(anyon_basis(model), initial_state)
    rng = MersenneTwister(seed)
    samples = falses(2t, L÷2)
    logp = zeros(t+1)
    for step in 1:t
        logp[step+1] = logp[step]
        for (layer, gamma) in enumerate((gamma_odd, gamma_even))
            for (column, site) in enumerate(layer:2:L)
                plus = _biased_kraus(model, state, site, gamma, true)
                pp = sum(abs2, plus)
                0 <= pp <= 1+1e-12 || error("invalid Born probability")
                chosen_plus = rand(rng) < clamp(pp, 0, 1)
                branch = chosen_plus ? plus : _biased_kraus(model, state, site, gamma, false)
                probability = sum(abs2, branch)
                probability > 0 || error("sampled zero-probability branch")
                state = branch / sqrt(probability)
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

function _biased_smc_step!(rng, state, projected, plus, minus, amplitudes, field;
    log_probability=nothing)
    a, b = amplitudes
    _biased_kraus!(plus, state, projected, a, b)
    _biased_kraus!(minus, state, projected, b, a)
    norm_plus, norm_minus = norm(plus), norm(minus)
    choose_plus, logC = _biased_smc_choice(rng, norm_plus, norm_minus, field)
    branch, branch_norm = choose_plus ? (plus, norm_plus) : (minus, norm_minus)
    isnothing(log_probability) || (log_probability[] = 2log(branch_norm))
    state .= branch ./ branch_norm
    return (choose_plus ? 1 : -1), logC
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

# Specialize the inner loop on the actual state and workspace types. A
# reference insertion can change the state shape between periods.
function _biased_serial_layer!(states, projector_maps, sites, layer_amplitudes,
    layer_field, rng, counts, record_free_energy, logweights, parity,
    samples, layer, projected, plus, minus)
    log_probability = Ref(0.0)
    for (column, site) in enumerate(sites), particle in eachindex(states)
        state = states[particle]
        gate = projector_maps[site]
        @inbounds for r in axes(state,2), i in eachindex(gate.targets)
            projected[i,r] = gate.diagonal[i]*state[i,r] +
                gate.offdiagonal[i]*state[gate.targets[i],r]
        end
        outcome, logC = _biased_smc_step!(rng, state, projected, plus, minus,
            layer_amplitudes, layer_field; log_probability)
        record_free_energy[particle] -= log_probability[]
        counts[parity, particle] += outcome
        samples[layer, column, particle] = outcome == -1
        logweights[particle] += logC
    end
    return nothing
end

function _biased_parallel_layer!(states,maps,sites,amplitudes,field,rng,counts,costs,logweights,parity)
    n=length(states)
    # Same draw order as the serial site-then-particle loop.
    draws=Matrix{Float64}(undef,n,length(sites))
    for column in axes(draws,2),particle in axes(draws,1)
        draws[particle,column]=rand(rng)
    end
    bits=Matrix{Bool}(undef,length(sites),n)
    workers=Threads.nthreads()
    Threads.@threads :static for worker in 1:workers
        projected,plus,minus=(similar(first(states)) for _ in 1:3)
        logp=Ref(0.0)
        for particle in worker:workers:n
            state=states[particle]
            for (column,site) in enumerate(sites)
                gate=maps[site]
                @inbounds for r in axes(state,2),i in eachindex(gate.targets)
                    projected[i,r]=gate.diagonal[i]*state[i,r]+gate.offdiagonal[i]*state[gate.targets[i],r]
                end
                outcome,logC=_biased_smc_step!(draws[particle,column],state,projected,plus,minus,
                    amplitudes,field;log_probability=logp)
                costs[particle]-=logp[]
                logweights[particle]+=logC
                counts[parity,particle]+=outcome
                bits[column,particle]=outcome==-1
            end
        end
    end
    # Write packed bits serially to avoid races on shared BitArray words.
    return bits
end

"""
    simulate_biased_smc(L, t; gamma_even, gamma_odd=gamma_even, beta=0, h=nothing,
                        nparticles=1000, ess_threshold=0.5, seed=1, initial_state=nothing)

Estimate the tilted Born ensemble with a locally tilted proposal and the exact
per-event importance correction. `h` overrides beta for both layers, including
at gamma=1. The initial state and odd-then-even schedule match `simulate_biased_born`.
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
    parallel_particles::Bool=false)
    L >= 4 && iseven(L) && t >= 0 || throw(ArgumentError("need even L>=4 and t>=0"))
    nparticles > 0 || throw(ArgumentError("nparticles must be positive"))
    0 <= ess_threshold <= 1 || throw(ArgumentError("ess_threshold must be in [0,1]"))
    fields = _biased_fields(gamma_odd, gamma_even, beta, h)
    amplitudes = _biased_amplitudes.((gamma_odd, gamma_even))
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    basis = anyon_basis(model)
    state = if initial_state isa AbstractMatrix
        size(initial_state,1)==length(basis) && size(initial_state,2)>0 &&
            isfinite(norm(initial_state)) && norm(initial_state)>0 ||
            throw(ArgumentError("invalid joint initial state"))
        normalize(collect(1.0 .* initial_state))
    else
        _biased_initial_state(basis, initial_state)
    end
    projected, plus, minus = similar(state), similar(state), similar(state)
    # Cache the time-independent vacuum projector action for each site.
    projector_maps = map(1:L) do site
        targets = collect(eachindex(basis))
        diagonal, offdiagonal = zeros(length(basis)), zeros(length(basis))
        for i in eachindex(basis)
            result = FibonacciChain.measure_basismap(model, Inf, basis[i], site, true)
            diagonal[i] = result.w1
            if !iszero(result.w2)
                target = searchsortedfirst(basis, result.s2)
                targets[target], offdiagonal[target] = i, result.w2
            end
        end
        (; targets, diagonal, offdiagonal)
    end
    states = [copy(state) for _ in 1:nparticles]
    samples = falses(2t, L÷2, nparticles)
    counts = zeros(Int, 2, nparticles)
    record_free_energy = zeros(nparticles)
    weights = fill(inv(nparticles), nparticles)
    uniform_logweight = -log(nparticles)
    logweights = fill(uniform_logweight, nparticles)
    ess_history = zeros(2t)
    resampled_layers = Int[]
    logZ = 0.0
    rng = MersenneTwister(seed)

    if !isnothing(state_transform)
        states = [state_transform(0, state) for state in states]
        all(state -> size(state,1)==length(basis) && isapprox(norm(state),1;atol=1e-10),states) ||
            error("state_transform must preserve normalization and the physical basis")
        projected, plus, minus = (similar(first(states)) for _ in 1:3)
    end
    isnothing(period_observer) || period_observer(0, states, copy(weights))
    for layer in 1:2t
        parity = isodd(layer) ? 1 : 2
        strength = parity == 1 ? gamma_odd : gamma_even
        half_terminal = terminal_half_strength && layer == 2t
        layer_amplitudes = half_terminal ? _biased_amplitudes(tanh(atanh(strength)/2)) : amplitudes[parity]
        layer_field = half_terminal ? fields[parity]/2 : fields[parity]
        if parallel_particles
            samples[layer,:,:]=_biased_parallel_layer!(states,projector_maps,parity:2:L,
                layer_amplitudes,layer_field,rng,counts,record_free_energy,logweights,parity)
        else
            _biased_serial_layer!(states, projector_maps, parity:2:L, layer_amplitudes,
                layer_field, rng, counts, record_free_energy, logweights, parity,
                samples, layer, projected, plus, minus)
        end

        shift = maximum(logweights)
        @. weights = exp(logweights - shift)
        total = sum(weights)
        log_total = log(total)
        weights ./= total
        logZ += shift + log_total
        @. logweights = logweights - shift - log_total
        ess_history[layer] = inv(sum(abs2, weights))
        if layer < 2t && _biased_should_resample(ess_history[layer],nparticles,ess_threshold)
            parents = _biased_systematic_parents(rng, weights)
            states = [copy(states[parent]) for parent in parents]
            samples = samples[:, :, parents]
            counts = counts[:, parents]
            record_free_energy = record_free_energy[parents]
            fill!(logweights, uniform_logweight)
            fill!(weights, inv(nparticles))
            push!(resampled_layers, layer)
        end
        if iseven(layer)
            time = layer÷2
            if !isnothing(state_transform)
                states = [state_transform(time, state) for state in states]
                all(state -> size(state,1)==length(basis) && isapprox(norm(state),1;atol=1e-10),states) ||
                    error("state_transform must preserve normalization and the physical basis")
                projected, plus, minus = (similar(first(states)) for _ in 1:3)
            end
            isnothing(period_observer) || period_observer(time, states, copy(weights))
        end
    end
    return (; states, samples, weights, record_free_energy, terminal_half_strength,beta,
        A_odd=counts[1, :], A_even=counts[2, :], logZ,
        ess_history, resampled_layers, L, t, gamma_even, gamma_odd, seed,
        h_odd=fields[1], h_even=fields[2])
end

"""
    exact_biased_density(L, t, rho0; gamma_even, gamma_odd=gamma_even, beta=0, h=nothing)

Small-system ED benchmark for linear first moments only. Finite h overrides
beta at every event and permits gamma=1. The normalization is global ensemble
normalization, not a locally normalized tilted trajectory proposal.
"""
function exact_biased_density(L::Int, t::Int, rho0::AbstractMatrix;
    gamma_even::Real, gamma_odd::Real=gamma_even, beta::Real=0, h::Union{Nothing,Real}=nothing)
    L >= 4 && iseven(L) && t >= 0 || throw(ArgumentError("need even L>=4 and t>=0"))
    hs = _biased_fields(gamma_odd, gamma_even, beta, h)
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    d = length(anyon_basis(model))
    size(rho0) == (d, d) && ishermitian(rho0) && isapprox(real(tr(rho0)), 1; atol=1e-10) ||
        throw(ArgumentError("need normalized Hermitian rho0 in fusion-path basis"))
    minimum(eigvals(Hermitian(rho0))) >= -1e-12 || throw(ArgumentError("rho0 must be positive"))
    pairs = map(1:L) do site
        gamma = isodd(site) ? gamma_odd : gamma_even
        P = FibonacciChain.measure_matrix(model, Inf, site, true)
        a, b = _biased_amplitudes(gamma)
        (b*I+(a-b)*P, a*I+(b-a)*P)
    end
    rho = copy(rho0)
    logZ = 0.0
    for _ in 1:t, layer in 1:2, site in layer:2:L
        Mp, Mm = pairs[site]
        field = hs[layer]
        shift = abs(field)
        next = exp(field-shift)*(Mp*rho*Mp') + exp(-field-shift)*(Mm*rho*Mm')
        z = real(tr(next))
        z > 0 && isfinite(z) || error("invalid tilted trace")
        rho = next / z
        logZ += shift+log(z)
    end
    return (; rho, logZ)
end
