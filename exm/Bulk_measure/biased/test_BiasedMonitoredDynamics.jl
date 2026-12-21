using Test, FibonacciChain, LinearAlgebra
include("biased_monitored_dynamics.jl")

@testset "Biased Born ensemble" begin
    model = AnyonModel(FibonacciAnyon(), 4; pbc=true)
    d = length(anyon_basis(model))
    gamma, beta = 0.3, 0.5
    h = bias_field(beta, gamma)
    P = FibonacciChain.measure_matrix(model, Inf, 2, true)
    @test P*P ≈ P
    @test tr(P) ≈ 3  # vacuum fusion subspace at L=4
    a, b = sqrt((1+gamma)/2), sqrt((1-gamma)/2)
    Mp, Mm = b*I+(a-b)*P, a*I+(b-a)*P
    @test Mp ≈ FibonacciChain.measure_matrix(model, atanh(gamma), 2, true)
    @test Mm ≈ FibonacciChain.measure_matrix(model, atanh(gamma), 2, false)
    @test Mp'*Mp+Mm'*Mm ≈ I
    @test exp(h)*Mp'*Mp+exp(-h)*Mm'*Mm ≈ cosh(h)*I+gamma*sinh(h)*(2P-I)
    rho0 = Matrix{Float64}(I, d, d)/d
    zero_bias = exact_biased_density(4, 3, rho0; gamma_even=gamma)
    @test zero_bias.rho ≈ rho0
    @test abs(zero_bias.logZ) < 1e-12

    psi = [1.0; zeros(d-1)]
    target = exact_biased_density(4, 1, psi*psi'; gamma_even=gamma, beta)
    total = zeros(d, d)
    z = 0.0
    for record in 0:15
        state = copy(psi)
        A = 0
        # One full odd-then-even period; enumerate every record exactly.
        for (event, site) in enumerate((1, 3, 2, 4))
            plus = !iszero(record & (1 << (event-1)))
            state = _biased_kraus(model, state, site, gamma, plus)
            A += plus ? 1 : -1
        end
        total .+= exp(h*A) .* (state*state')
        z += exp(h*A)*sum(abs2, state)
    end
    @test target.rho ≈ total/z atol=1e-12
    @test target.logZ ≈ log(z) atol=1e-12

    x = simulate_biased_born(4, 2; gamma_even=gamma, seed=42)
    @test x.samples == simulate_biased_born(4, 2; gamma_even=gamma, seed=42).samples
    @test norm(x.state) ≈ 1
    @test x.A[end] == sum(s -> s ? -1 : 1, x.samples)
    @test x.B_even[end]+x.B_odd[end] ≈ atanh(gamma)*x.A[end]/2
    state = copy(psi)
    logp = 0.0
    for layer in 1:4, (column, site) in enumerate((isodd(layer) ? 1 : 2):2:4)
        state = _biased_kraus(model, state, site, gamma, !x.samples[layer, column])
        probability = sum(abs2, state)
        logp += log(probability)
        state ./= sqrt(probability)
    end
    @test state ≈ x.state
    @test logp ≈ x.logp[end]
    summary = tilted_mean([1., 2., 3.], zeros(3))
    @test summary.mean == 2
    @test summary.ess ≈ 3
    @test summary.logZ ≈ 0
    @test tilted_mean([1., 2.], [1000., 1000.]).mean == 1.5
    @test_throws ArgumentError bias_field(0, 1)
    @test_throws ArgumentError tilted_mean([1.], [-Inf])
end

@testset "Tilted SMC" begin
    L, t = 6, 4
    model = AnyonModel(FibonacciAnyon(), L; pbc=true)
    d = length(anyon_basis(model))
    psi = [1.0; zeros(d-1)]
    rho0 = psi * psi'
    P = FibonacciChain.measure_matrix(model, Inf, 2, true)
    gamma_odd, gamma_even = 0.5, 0.9
    n = 4096

    for (beta, threshold) in ((0.0, 0.5), (-1.0, 0.95), (1.0, 0.0))
        exact = exact_biased_density(L, t, rho0; gamma_odd, gamma_even, beta)
        result = simulate_biased_smc(L, t; gamma_odd, gamma_even, beta,
            nparticles=n, ess_threshold=threshold, seed=42)
        @test sum(result.weights) ≈ 1
        @test all(state -> isapprox(norm(state), 1; atol=1e-12), result.states)
        @test all(layer -> layer < 2t, result.resampled_layers)
        @test isempty(result.resampled_layers) == (beta >= 0)
        probabilities = [real(dot(state, P * state)) for state in result.states]
        @test dot(result.weights, probabilities) ≈ real(tr(P * exact.rho)) atol=0.02
        @test result.logZ ≈ exact.logZ atol=0.07

        # d_beta logZ is the mean signed record score, including resampled histories.
        delta = 1e-5
        logZ_hi = exact_biased_density(L, t, rho0; gamma_odd, gamma_even, beta=beta+delta).logZ
        logZ_lo = exact_biased_density(L, t, rho0; gamma_odd, gamma_even, beta=beta-delta).logZ
        scores = bias_field(1, gamma_odd) .* result.A_odd .+ bias_field(1, gamma_even) .* result.A_even
        @test dot(result.weights, scores) ≈ (logZ_hi-logZ_lo)/(2delta) atol=0.12
        if iszero(beta)
            @test abs(result.logZ) < 1e-12
            @test all(ess -> isapprox(ess, n; atol=1e-9), result.ess_history)
        end
    end

    # At gamma=0 the proposal changes the outcome counts, but all weights stay equal.
    stable = simulate_biased_smc(4, 2; gamma_even=0.0, h=1000.0, nparticles=16)
    @test stable.logZ ≈ 8*(1000-log(2)) atol=1e-10
    @test all(==(4), stable.A_odd) && all(==(4), stable.A_even)
    @test all(==(1/16), stable.weights)

    projective = (; gamma_even=1.0, gamma_odd=0.0, h=-0.3)
    exact = exact_biased_density(L, 2, rho0; projective...)
    result = simulate_biased_smc(L, 2; projective..., nparticles=n, seed=42)
    probabilities = [real(dot(state, P * state)) for state in result.states]
    @test dot(result.weights, probabilities) ≈ real(tr(P * exact.rho)) atol=0.02
    @test result.logZ ≈ exact.logZ atol=0.05
end

@testset "Fibonacci projector blocks and resampled genealogy" begin
    L = 8
    model = AnyonModel(FibonacciAnyon(),L;pbc=true)
    basis = anyon_basis(model)
    rng = MersenneTwister(921)
    state = normalize(randn(rng,ComplexF64,length(basis),3))
    for (site,gate) in enumerate(_biased_projectors(basis,L))
        P = FibonacciChain.measure_matrix(model,Inf,site,true)
        pv,pt = _biased_channel_weights(state,gate)
        @test pv ≈ sum(abs2,P*state) atol=1e-13
        @test pt ≈ sum(abs2,state-P*state) atol=1e-13
        for gamma in (0.0,0.8,1.0)
            a,b = _biased_amplitudes(gamma)
            @test _biased_apply!(copy(state),gate,a,b,1.0) ≈ b*state + (a-b)*(P*state) atol=1e-13
        end
    end
    # Rebuild every survivor's state and cost from its own complete record.
    x = simulate_biased_smc(L,4;gamma_even=0.8,beta=1.2,nparticles=12,seed=4,
        ess_threshold=1.0,initial_state=state,terminal_half_strength=true)
    @test length(x.resampled_layers) >= 2
    for particle in eachindex(x.states)
        psi = copy(state)
        cost = 0.0
        for layer in 1:8, (j,site) in enumerate((isodd(layer) ? 1 : 2):2:L)
            gamma = layer == 8 ? tanh(atanh(0.8)/2) : 0.8
            a,b = _biased_amplitudes(gamma)
            v,tau = x.samples[layer,j,particle] ? (b,a) : (a,b)
            P = FibonacciChain.measure_matrix(model,Inf,site,true)
            psi = tau*psi + (v-tau)*(P*psi)
            cost -= 2log(norm(psi))
            normalize!(psi)
        end
        @test psi ≈ x.states[particle] atol=1e-11
        @test cost ≈ x.record_free_energy[particle] atol=1e-11
    end
end

@testset "Local tilted density update agrees with dense complex Kraus products" begin
    L = 6
    model = AnyonModel(FibonacciAnyon(),L;pbc=true)
    d = length(anyon_basis(model))
    X = randn(MersenneTwister(57),ComplexF64,d,4)
    initial = X*X'
    initial ./= real(tr(initial))
    for (odd,even,h) in ((0.6,0.2,-0.45),(1.0,0.0,0.4),(0.0,0.9,30.0))
        rho = copy(initial)
        logZ = 0.0
        result = exact_biased_density(L,2,initial;gamma_odd=odd,gamma_even=even,h)
        @test initial == rho
        for _ in 1:2, parity in 1:2, site in parity:2:L
            a,b = _biased_amplitudes(parity==1 ? odd : even)
            P = FibonacciChain.measure_matrix(model,Inf,site,true)
            plus, minus = b*I+(a-b)*P, a*I+(b-a)*P
            rho = exp(h)*(plus*rho*plus') + exp(-h)*(minus*rho*minus')
            z = real(tr(rho))
            logZ += log(z)
            rho ./= z
        end
        @test result.rho ≈ rho atol=1e-12
        @test result.logZ ≈ logZ atol=1e-12
        @test ishermitian(result.rho)
        part = exact_biased_density(L,1,initial;gamma_odd=odd,gamma_even=even,h)
        rest = exact_biased_density(L,1,part.rho;gamma_odd=odd,gamma_even=even,h)
        @test result.rho ≈ rest.rho atol=1e-12
        @test result.logZ ≈ part.logZ + rest.logZ atol=1e-12
        @test real(tr(result.rho)) ≈ 1 atol=1e-12
        @test minimum(eigvals(Hermitian(result.rho))) >= -1e-12
    end
end

@testset "Systematic resampling reuses unselected buffers" begin
    for parents in ([1,1,1,1,1], [2,2,3,5,5], [1,2,3,3,3], [5,5,5,5,5])
        states = [fill(i,3,2) for i in eachindex(parents)]
        expected = copy.(states[parents])
        children = _biased_descendants(states, parents)
        @test children == expected
        @test allunique(objectid.(children))
        @test Set(objectid.(children)) == Set(objectid.(states))
    end
end

@testset "Contiguous fusion paths agree with the projector" begin
    L = 12
    model = AnyonModel(FibonacciAnyon(),L;pbc=true)
    basis = anyon_basis(model)
    state = normalize(randn(MersenneTwister(93),ComplexF64,length(basis),4))
    for site in (1,2,4,5,L)
        gate = _fib_path_blocks(basis,L,site)
        P = FibonacciChain.measure_matrix(model,Inf,site,true)
        expected = 0.3*state + 0.6*(P*state)
        @test _biased_apply!(copy(state),gate,0.9,0.3,1.0) ≈ expected atol=1e-13
    end
end

@testset "Optional contiguous channel sums" begin
    L = 12
    model = AnyonModel(FibonacciAnyon(),L;pbc=true)
    basis = anyon_basis(model)
    x = normalize(randn(MersenneTwister(16),ComplexF64,length(basis),4))
    for site in 1:L
        gate = _fib_path_blocks(basis,L,site)
        pv, pt = _biased_channel_weights(x,gate,true)
        P = FibonacciChain.measure_matrix(model,Inf,site,true)
        @test pv ≈ sum(abs2,P*x) atol=1e-13
        @test pt ≈ sum(abs2,x-P*x) atol=1e-13
    end
    kw = (;gamma_even=0.8,gamma_odd=0.5,seed=29)
    born = simulate_biased_born(L,8;kw...)
    fast = simulate_biased_born(L,8;kw...,fast_reductions=true)
    @test fast.samples == born.samples
    @test fast.logp ≈ born.logp atol=1e-11
    @test fast.state ≈ born.state atol=1e-12
    options = (;kw...,beta=0.7,nparticles=16,ess_threshold=0.99,initial_state=x)
    ref = simulate_biased_smc(L,4;options...)
    trial = simulate_biased_smc(L,4;options...,fast_reductions=true)
    @test trial.samples == ref.samples
    @test trial.resampled_layers == ref.resampled_layers
    @test trial.weights ≈ ref.weights atol=1e-12
    @test trial.logZ ≈ ref.logZ atol=1e-12
    @test trial.record_free_energy ≈ ref.record_free_energy atol=1e-11
end
