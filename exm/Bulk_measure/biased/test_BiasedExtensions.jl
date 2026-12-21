using Test, FibonacciChain, LinearAlgebra, Random, ITensors, ITensorMPS
isdefined(@__MODULE__,:simulate_biased_smc) || include("biased_monitored_dynamics.jl")
include("biased_corr_calculate.jl")
include("biased_lyapunov.jl")
include("biased_monitored_mps.jl")

@testset "Tilted reference insertions: exact enumeration" begin
    L=4;gamma=0.6;beta=0.5
    model=AnyonModel(FibonacciAnyon(),L;pbc=true)
    dim=length(anyon_basis(model));h=bias_field(beta,gamma)
    states=[(reshape([1.0;zeros(dim-1)],dim,1),0)]
    for time in 0:1
        if time==1
            states=[(norm(s)*reshape(add_reference_qubits(model,
                add_reference_qubits(model,vec(s)/norm(s),1),3),dim,:),A) for (s,A) in states]
        end
        for site in (1,3,2,4)
            P=FibonacciChain.measure_matrix(model,Inf,site,true)
            a,b=_biased_amplitudes(gamma)
            states=[((plus ? b*I+(a-b)*P : a*I+(b-a)*P)*s,A+(plus ? 1 : -1))
                for (s,A) in states for plus in (true,false)]
        end
    end
    z=0.0;mi=0.0
    for (s,A) in states
        prob=sum(abs2,s);prob>0 || continue
        psi=vec(s)/sqrt(prob)
        value=ee(reference_rdm(model,[1],psi))+ee(reference_rdm(model,[2],psi))-ee(reference_rdm(model,[1,2],psi))
        weight=exp(h*A)*prob
        z+=weight;mi+=weight*value
    end
    x=biased_reference_sample(4,0,17;gamma_even=gamma,beta,warmup=1,final_periods=1,
        nparticles=2000,ess_threshold=1.0)
    @test x.correlation ≈ mi/z atol=0.025
    @test x.logZ ≈ log(z) atol=0.035
    @test size(x.samples)==(4,2,2000)
    @test all(s->size(s)==(dim,4),x.states)
    @test !isempty(x.resampled_layers)
    @test !_biased_should_resample(6-2eps(6.0),6,1.0)
    @test _biased_should_resample(5.9,6,1.0)
end

@testset "Reference scan stores replay populations" begin
    mktempdir() do dir
        output=joinpath(dir,"scan")
        summary=run_biased_correlation_scan(4,0.6,0.5,1,1,[1,2],1:2,output;
            nparticles=8,ess_threshold=0.9,bootstrap_samples=0)
        @test size(summary.temporal)==(2,2)
        saved=load(joinpath(output,"dt0_population1.jld2"))
        @test size(saved["samples"])==(4,2,8)
        @test !haskey(saved,"states")
        @test saved["correlation"] ≈ dot(saved["weights"],saved["correlations"])
        @test saved["initial_state"]=="all_zero_fusion_path"
    end
end

@testset "Biased QR physical factors and terminal boundary" begin
    L=4;gamma=0.6
    p=simulate_biased_smc(L,3;gamma_even=gamma,beta=0.4,nparticles=3,
        terminal_half_strength=true,seed=19)
    spectra=biased_lyapunov_spectrum(p;n_states=2,frame_seed=7)
    stored=Dict("L"=>L,"gamma"=>gamma,"periods"=>p.t,"samples"=>p.samples,
        "weights"=>p.weights,"terminal_half_strength"=>true)
    restored=biased_lyapunov_spectrum(stored;n_states=2,frame_seed=7)
    @test restored.lyapunov_exponents == spectra.lyapunov_exponents
    # With a complete basis, sum of directional stretches is log|det K|.
    full=biased_lyapunov_spectrum(p;n_states=7,frame_seed=7)
    model=AnyonModel(FibonacciAnyon(),L;pbc=true)
    for particle in 1:3
        logdet=0.0
        for layer in 1:6, (col,site) in enumerate((isodd(layer) ? 1 : 2):2:L)
            strength=atanh(gamma)*(layer==6 ? 0.5 : 1)
            M=FibonacciChain.measure_matrix(model,strength,site,!p.samples[layer,col,particle])
            logdet+=logabsdet(M)[1]
        end
        @test sum(full.lyapunov_exponents[:,end,particle])*3 ≈ logdet atol=1e-10
    end
    @test spectra.average_lyapunov_exponents ≈ sum(p.weights[i].*spectra.lyapunov_exponents[:,:,i] for i in 1:3)
    sector=simulate_biased_lyapunov(4,2;sector=:trivial,n_states=2,
        gamma_even=gamma,beta=0.4,nparticles=3,seed=9)
    @test maximum(sector.sector_leakage)<1e-10
    @test sector.sampling_sector==:trivial
end

@testset "Threaded SMC preserves records and reference MI" begin
    options=(gamma_even=0.7,beta=0.5,warmup=1,final_periods=2,
        nparticles=13,ess_threshold=0.99)
    serial=biased_reference_sample(6,1,7;options...)
    threaded=biased_reference_sample(6,1,7;options...,parallel_particles=true)
    @test serial.samples==threaded.samples
    @test serial.weights==threaded.weights
    @test serial.record_free_energy==threaded.record_free_energy
    @test serial.logZ==threaded.logZ
    @test serial.correlation==threaded.correlation
end

@testset "MPS tilted SMC agrees with ED, including resampling" begin
    for charge in (false,true)
        initial=charge ? biased_reference_initial_state(4) : nothing
        exact=simulate_biased_smc(4,2;gamma_even=0.7,gamma_odd=0.4,beta=0.8,
            nparticles=6,ess_threshold=1.0,seed=31,initial_state=initial,terminal_half_strength=true)
        mps=simulate_biased_smc_mps(4,2;gamma_even=0.7,gamma_odd=0.4,beta=0.8,
            nparticles=6,ess_threshold=1.0,seed=31,reference_charge=charge,
            cutoff=0.0,maxdim=64,terminal_half_strength=true,final_observables=true)
        @test exact.samples==mps.samples
        @test exact.weights ≈ mps.weights atol=1e-10
        @test exact.record_free_energy ≈ mps.record_free_energy atol=1e-10
        @test exact.logZ ≈ mps.logZ atol=1e-10
        @test exact.resampled_layers==mps.resampled_layers
        @test mps.max_discarded_weight<1e-10
        model=AnyonModel(FibonacciAnyon(),4;pbc=true)
        if charge
            sr=[ee(reference_rdm(model,[1],vec(s))) for s in exact.states]
            @test sr ≈ mps.reference_entropy[end,:] atol=1e-10
        else
            @test maximum(abs,mps.reference_entropy)<1e-10
            for i in 1:6
                @test anyon_eelis(model,exact.states[i]) ≈ mps.final_observables[i].final_subsystem_entropy[:,1] atol=1e-9
            end
        end
        replay=simulate_biased_smc_mps(4,2;gamma_even=0.7,gamma_odd=0.4,beta=0.8,
            nparticles=1,samples=exact.samples[:,:,1],reference_charge=charge,
            cutoff=0.0,maxdim=64,terminal_half_strength=true,final_observables=false)
        @test replay.record_free_energy[1] ≈ exact.record_free_energy[1] atol=1e-10
        @test isnan(replay.logZ)
    end
end

@testset "Staggered local MPS probabilities and prefix replay" begin
    L, t = 6, 3
    args = (L, 0.9, 0.4, t)
    exact = simulate_staggered_ssb(args...; seed=31)
    mps = simulate_staggered_ssb_mps(args...; seed=31, cutoff=0.0, maxdim=32)
    @test mps.outcomes == exact.samples
    @test mps.sample_free_energy ≈ exact.sample_free_energy atol=1e-6
    @test mps.reference_entropy ≈ exact.reference_entropy atol=1e-10
    @test mps.final_subsystem_entropy ≈ exact.final_subsystem_entropy atol=1e-7
    @test mps.max_discarded_weight < 1e-10
    compressed = simulate_staggered_ssb_mps(args...; seed=31, maxdim=3)
    replay = simulate_staggered_ssb_mps(args...; seed=31, maxdim=3,
        outcomes=compressed.outcomes[1:2, :])
    @test replay.outcomes == compressed.outcomes
    @test replay.sample_free_energy ≈ compressed.sample_free_energy atol=1e-10
    @test replay.max_discarded_weight ≈ compressed.max_discarded_weight atol=1e-10
end

@testset "Fibonacci charge transfer including illegal fusion paths" begin
    L = 6
    sites = siteinds("Qubit", L)
    Y = topological_charge_mpo(sites; pbc=true)
    P = FibonacciChain.fibonacci_constraint_projector_mpo(sites; pbc=true)
    dense(op) = reshape(Array(foldr(*,op),prime.(sites)...,sites...),2^L,2^L)
    y = dense(Y)
    @test y ≈ transpose(y) atol=1e-13
    @test y*y ≈ dense(P) + y atol=1e-12
    # Include nonphysical components to distinguish P_fib from identity.
    rng = MersenneTwister(51)
    v = randn(rng,2^L)
    v ./= norm(v)
    psi = MPS(ITensor(reshape(v,ntuple(_ -> 2,L)),sites...), sites; cutoff=0.0)
    npsi = [v[x+1] * ((x >> (j-1)) & 1) for x in 0:2^L-1, j in 1:L]
    frame = (y + I / ((1+sqrt(5))/2)) * npsi / sqrt(5)
    @test Matrix(Symmetric(_fib_occupation(psi),:L)) ≈ frame' * frame atol=1e-12
end

@testset "Fibonacci array MPS, finite χ and prefix replay" begin
    args = (6, 0.9, 0.4, 3)
    exact = simulate_staggered_ssb(args...; seed=31)
    full = simulate_staggered_ssb_mps(args...; seed=31, cutoff=0.0, maxdim=32, backend=:array)
    @test full.outcomes == exact.samples
    @test full.sample_free_energy ≈ exact.sample_free_energy atol=1e-6
    @test full.reference_entropy ≈ exact.reference_entropy atol=1e-10
    @test full.occupation_correlation_tau ≈ exact.occupation_correlation_tau atol=1e-9
    small = (seed=31, maxdim=3)
    base = simulate_staggered_ssb_mps(args...; small...)
    fast = simulate_staggered_ssb_mps(args...; small..., backend=:array)
    replay = simulate_staggered_ssb_mps(args...; small..., backend=:array,
        outcomes=fast.outcomes[1:2,:])
    @test fast.max_discarded_weight > 1e-8
    @test abs(fast.reference_density_matrix[1,2]) > 1e-8
    for other in (base, replay)
        @test other.outcomes == fast.outcomes
        for key in (:reference_density_matrix, :S_half, :sample_free_energy, :I3,
                    :max_discarded_weight, :final_subsystem_entropy)
            @test getproperty(other,key) ≈ getproperty(fast,key) atol=1e-9
        end
    end
end

@testset "Fibonacci array SMC, genealogy and snapshots" begin
    opts = (gamma_even=0.7, gamma_odd=0.4, beta=0.8, ess_threshold=1.0,
            seed=31, terminal_half_strength=true)
    for charge in (false,true)
        initial = charge ? biased_reference_initial_state(4) : nothing
        exact = simulate_biased_smc(4,2; opts..., nparticles=6, initial_state=initial)
        snapshots = []
        observe(t,states,w) = push!(snapshots, (t,states,w))
        fast = simulate_biased_smc_mps(4,2; opts..., nparticles=6, reference_charge=charge,
            cutoff=0.0, maxdim=64, backend=:array, period_observer=observe)
        @test fast.samples == exact.samples
        @test !isempty(fast.resampled_layers)
        @test fast.resampled_layers == exact.resampled_layers
        @test fast.logZ ≈ exact.logZ atol=1e-10
        @test fast.weights ≈ exact.weights atol=1e-10
        @test fast.record_free_energy ≈ exact.record_free_energy atol=1e-10
        @test length(snapshots) == 3
        @test all(x -> x[2] isa Vector{MPS}, snapshots)
        @test fast.states isa Vector{MPS}
        @test all(s -> isapprox(norm(s),1;atol=1e-12), fast.states)
        if !charge
            @test all(isnan,fast.S_half[:,2,:])
        end
        replay = simulate_biased_smc_mps(4,2; opts..., nparticles=1, samples=fast.samples[:,:,1],
            reference_charge=charge, cutoff=0.0, maxdim=64, backend=:array, final_observables=false)
        @test isnan(replay.logZ)
        @test replay.record_free_energy[1] ≈ fast.record_free_energy[1] atol=1e-10
    end
end

@testset "Fibonacci neighbor blocks at zero, weak and projective strength" begin
    L = 6
    model = AnyonModel(FibonacciAnyon(),L; pbc=true, measure_operator=:Antiferro)
    sites = siteinds("Qubit",L)
    s = sites[1:3]
    rng = MersenneTwister(27)
    v = randn(rng,8)
    block = reshape(v,1,2,2,2,1)
    for strength in (0.0,0.8,Inf), sign in (true,false)
        gate = FibonacciChain.measurement_operator_mps(model,sites,2,strength,sign)
        M = reshape(Array(gate,prime.(s)...,s...),8,8)
        g = _fib_blocks(model,sites,strength,sign)
        @test vec(_fib_bulk(block,g)) ≈ M*v atol=1e-14
        strength > 0 && @test !iszero(M[3,1]) # 000 -> 010 changes bit parity
    end
end

@testset "Shared SMC prefixes preserve records and terminal resampling" begin
    mktempdir() do dir
        for (warmup, final_periods, threshold) in ((3,0,1.0), (3,2,1.0), (0,0,0.0), (0,2,0.8))
            path = joinpath(dir,"w$(warmup)_f$(final_periods)")
            run_biased_correlation_scan(6,0.8,1.0,warmup,final_periods,[1,2,5],1:2,path;
                nparticles=13,ess_threshold=threshold,bootstrap_samples=0,parallel_particles=true)
            for seed in 1:2, dt in (0,1,2,5)
                direct = biased_reference_sample(6,dt,seed;gamma_even=0.8,beta=1.0,
                    warmup,final_periods,nparticles=13,ess_threshold=threshold)
                saved = load(joinpath(path,"dt$(dt)_population$(seed).jld2"))
                @test !haskey(saved,"states")
                for key in (:samples,:weights,:resampled_layers,:record_free_energy,
                            :A_odd,:A_even,:logZ,:ess_history,:reference_entropies,
                            :correlations,:correlation)
                    @test saved[string(key)] == getproperty(direct,key)
                end
                if warmup == 3
                    @test (6 in direct.resampled_layers) == (dt + final_periods > 0)
                end
            end
        end
    end
end

@testset "Contiguous channel sums in shared temporal probes" begin
    mktempdir() do dir
        path = joinpath(dir,"scan")
        run_biased_correlation_scan(12,0.8,0.5,2,2,[1,3],1:2,path;
            nparticles=9,ess_threshold=0.95,fast_reductions=true,
            parallel_particles=true,bootstrap_samples=0)
        for seed in 1:2, dt in (0,1,3)
            x = biased_reference_sample(12,dt,seed;gamma_even=0.8,beta=0.5,
                warmup=2,final_periods=2,nparticles=9,ess_threshold=0.95,fast_reductions=true)
            d = load(joinpath(path,"dt$(dt)_population$(seed).jld2"))
            @test d["fast_reductions"]
            @test d["samples"] == x.samples
            @test d["weights"] == x.weights
            @test d["correlation"] == x.correlation
        end
    end
end
