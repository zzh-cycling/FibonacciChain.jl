using FibonacciChain
using Test
using LinearAlgebra
using BitBasis
using Arpack
using Random
using LsqFit

@testset "measure_basismap" begin
    N = 3
    ϕ = (1 + √5) / 2
    T = BitStr{N,Int}
    state = T(0b000)
    idx = 2
    pbc = false
    τ = 0.0
    cstτ = (exp(τ)+1)/2√(exp(2τ)+1)
    sign = false
    basis0 = [T(0b000), T(0b001), T(0b010), T(0b100), T(0b101)]
    model = AnyonModel(FibonacciAnyon(), N, pbc = pbc)

    output = measure_basismap.(Ref(model), τ, basis0, idx, sign) # s=0
    @test length(output) == length(basis0)
    @test output[1] == (s1 = T(bit"000"), s2 = T(bit"010"), w1 = cstτ, w2 = 0.0)
    @test output[2] == (s1 = T(bit"001"), s2 = T(bit"001"), w1 = cstτ, w2 = 0.0)
    @test output[3] == (s1 = T(bit"010"), s2 = T(bit"000"), w1 = cstτ, w2 = 0.0)
    @test output[4] == (s1 = T(bit"100"), s2 = T(bit"100"), w1 = cstτ, w2 = 0.0)
    @test output[5] == (s1 = T(bit"101"), s2 = T(bit"101"), w1 = cstτ, w2 = 0.0)

    sign = false
    output2 = measure_basismap.(Ref(model), τ, basis0, idx, sign) # s=0
    @test output2 == output

    τ = 1.0
    sign = false
    cstτ = (exp(τ)+1)/2√(exp(2τ)+1)
    coef = (exp(τ)-1)/2√(exp(2τ)+1)
    output = measure_basismap.(Ref(model), τ, basis0, idx, sign) # s=0
    @test length(output) == length(basis0)
    @test output[1] == (
        s1 = T(bit"000"),
        s2 = T(bit"010"),
        w1 = cstτ+coef*(1-2ϕ^(-1)),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[2] == (s1 = T(bit"001"), s2 = T(bit"001"), w1 = cstτ+coef, w2 = 0.0)
    @test output[3] == (
        s1 = T(bit"010"),
        s2 = T(bit"000"),
        w1 = cstτ+coef*(2ϕ^(-1)-1),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[4] == (s1 = T(bit"100"), s2 = T(bit"100"), w1 = cstτ+coef, w2 = 0.0)
    @test output[5] == (s1 = T(bit"101"), s2 = T(bit"101"), w1 = cstτ-coef, w2 = 0.0)

    sign = true
    coef = (1-exp(τ))/2√(exp(2τ)+1)
    output = measure_basismap.(Ref(model), τ, basis0, idx, sign) # s=1
    @test length(output) == length(basis0)
    @test output[1] == (
        s1 = T(bit"000"),
        s2 = T(bit"010"),
        w1 = cstτ+coef*(1-2ϕ^(-1)),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[2] == (s1 = T(bit"001"), s2 = T(bit"001"), w1 = cstτ+coef, w2 = 0.0)
    @test output[3] == (
        s1 = T(bit"010"),
        s2 = T(bit"000"),
        w1 = cstτ+coef*(2ϕ^(-1)-1),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[4] == (s1 = T(bit"100"), s2 = T(bit"100"), w1 = cstτ+coef, w2 = 0.0)
    @test output[5] == (s1 = T(bit"101"), s2 = T(bit"101"), w1 = cstτ-coef, w2 = 0.0)

    τ = 1e3
    sign = false
    cstτ = 1/2
    coef = 1/2
    output = measure_basismap.(Ref(model), τ, basis0, idx, sign) # s=0
    @test length(output) == length(basis0)
    @test output[1] == (
        s1 = T(bit"000"),
        s2 = T(bit"010"),
        w1 = cstτ+coef*(1-2ϕ^(-1)),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[2] == (s1 = T(bit"001"), s2 = T(bit"001"), w1 = cstτ+coef, w2 = 0.0)
    @test output[3] == (
        s1 = T(bit"010"),
        s2 = T(bit"000"),
        w1 = cstτ+coef*(2ϕ^(-1)-1),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[4] == (s1 = T(bit"100"), s2 = T(bit"100"), w1 = cstτ+coef, w2 = 0.0)
    @test output[5] == (s1 = T(bit"101"), s2 = T(bit"101"), w1 = cstτ-coef, w2 = 0.0)

    idx = 1
    model = AnyonModel(FibonacciAnyon(), N) # pbc is true by default
    output = measure_basismap.(Ref(model), τ, basis0[1:4], idx, sign) # pbc is true by default, s=0
    @test length(output) == length(basis0[1:4])
    @test output[1] == (
        s1 = T(bit"000"),
        s2 = T(bit"100"),
        w1 = cstτ+coef*(1-2ϕ^(-1)),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[2] == (s1 = T(bit"001"), s2 = T(bit"001"), w1 = cstτ+coef, w2 = 0.0)
    @test output[3] == (s1 = T(bit"010"), s2 = T(bit"010"), w1 = cstτ+coef, w2 = 0.0)
    @test output[4] == (
        s1 = T(bit"100"),
        s2 = T(bit"000"),
        w1 = cstτ+coef*(2ϕ^(-1)-1),
        w2 = -2*coef*ϕ^(-3/2),
    )

    idx = 3
    output = measure_basismap.(Ref(model), τ, basis0[1:4], idx, sign) # pbc is true by default, s=0
    @test length(output) == length(basis0[1:4])
    @test output[1] == (
        s1 = T(bit"000"),
        s2 = T(bit"001"),
        w1 = cstτ+coef*(1-2ϕ^(-1)),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[2] == (
        s1 = T(bit"001"),
        s2 = T(bit"000"),
        w1 = cstτ+coef*(2ϕ^(-1)-1),
        w2 = -2*coef*ϕ^(-3/2),
    )
    @test output[3] == (s1 = T(bit"010"), s2 = T(bit"010"), w1 = cstτ+coef, w2 = 0.0)
    @test output[4] == (s1 = T(bit"100"), s2 = T(bit"100"), w1 = cstτ+coef, w2 = 0.0)

    model = AnyonModel(FibonacciAnyon(), N, pbc = true, measure_operator = :reset)
    output = measure_basismap.(Ref(model), 1000.0, basis0, idx, sign)
    @test length(output) == length(basis0)
    @test output[1] == (s1 = T(bit"000"), s2 = T(bit"000"), w1 = 1.0, w2 = 0.0)
    @test output[2] == (s1 = T(bit"001"), s2 = T(bit"001"), w1 = 0.0, w2 = 0.0)
    @test output[3] == (s1 = T(bit"010"), s2 = T(bit"010"), w1 = 1.0, w2 = 0.0)
    @test output[4] == (s1 = T(bit"100"), s2 = T(bit"100"), w1 = 1.0, w2 = 0.0)
    @test output[5] == (s1 = T(bit"101"), s2 = T(bit"101"), w1 = 0.0, w2 = 0.0) # Noting such basis didn't show in Fibonacci basis
end

@testset "measure_matrix" begin
    N = 3
    ϕ = (1 + √5) / 2
    model = AnyonModel(FibonacciAnyon(), N, pbc = false)

    τ = 1.0
    idx = 2
    cstτ = (exp(1)+1)/2√(exp(2)+1)
    coef = (exp(1)-1)/2√(exp(2)+1)
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0 0.0;
        0.0 cstτ+coef 0.0 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0 0.0;
        0.0 0.0 0.0 cstτ+coef 0.0;
        0.0 0.0 0.0 0.0 cstτ-coef
    ]
    Mpobc = FibonacciChain.measure_matrix(model, τ, idx, false) # s=0
    @test Mpobc == expected_matrix

    coef = (1-exp(1))/2√(exp(2)+1)
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0 0.0;
        0.0 cstτ+coef 0.0 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0 0.0;
        0.0 0.0 0.0 cstτ+coef 0.0;
        0.0 0.0 0.0 0.0 cstτ-coef
    ]
    Mmobc = FibonacciChain.measure_matrix(model, τ, idx, true) # s=1
    @test Mmobc == expected_matrix
    @test Mpobc^2+Mmobc^2 ≈ I(5)


    model = AnyonModel(FibonacciAnyon(), N) # pbc is true by default
    coef = (exp(1)-1)/2√(exp(2)+1)
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0;
        0.0 cstτ+coef 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0;
        0.0 0.0 0.0 cstτ+coef
    ]
    Mppbc = FibonacciChain.measure_matrix(model, τ, idx, false) # pbc, s=0
    @test Mppbc == expected_matrix
    coef = (1-exp(1))/2√(exp(2)+1)
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0;
        0.0 cstτ+coef 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0;
        0.0 0.0 0.0 cstτ+coef
    ]
    Mmpbc = FibonacciChain.measure_matrix(model, τ, idx, true) # pbc, s=1
    @test Mmpbc == expected_matrix
    @test Mppbc^2+Mmpbc^2 ≈ I(4)

    # Test with a different τ
    τ = 0.0
    cstτ = 1/√2
    coef = 0.0
    model = AnyonModel(FibonacciAnyon(), N, pbc = false)
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0 0.0;
        0.0 cstτ+coef 0.0 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0 0.0;
        0.0 0.0 0.0 cstτ+coef 0.0;
        0.0 0.0 0.0 0.0 cstτ-coef
    ]
    Mpobc = FibonacciChain.measure_matrix(model, τ, idx, false) # s=0
    @test Mpobc == expected_matrix
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0 0.0;
        0.0 cstτ+coef 0.0 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0 0.0;
        0.0 0.0 0.0 cstτ+coef 0.0;
        0.0 0.0 0.0 0.0 cstτ-coef
    ]
    Mmobc = FibonacciChain.measure_matrix(model, τ, idx, true) # s=1
    @test Mmobc == expected_matrix
    @test Mpobc^2+Mmobc^2 ≈ I(5)

    model = AnyonModel(FibonacciAnyon(), N) # pbc is true by default
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0;
        0.0 cstτ+coef 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0;
        0.0 0.0 0.0 cstτ+coef
    ]
    Mppbc = FibonacciChain.measure_matrix(model, τ, idx, false) # pbc, s=0
    @test Mppbc == expected_matrix
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 -2*coef*ϕ^(-3/2) 0.0;
        0.0 cstτ+coef 0.0 0.0;
        -2*coef*ϕ^(-3/2) 0.0 cstτ+coef*(2ϕ^(-1)-1) 0.0;
        0.0 0.0 0.0 cstτ+coef
    ]
    Mmpbc = FibonacciChain.measure_matrix(model, τ, idx, true) # pbc, s=1
    @test Mmpbc == expected_matrix
    @test Mppbc^2+Mmpbc^2 ≈ I(4)

    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :reset)
    Mppbc = FibonacciChain.measure_matrix(model, 1000.0, idx, false)
    @test diag(Mppbc) ≈ [1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0]
    Mmpbc = FibonacciChain.measure_matrix(model, 1000.0, idx, true) # pbc
    @test diag(Mmpbc) ≈ [0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]
    # false = 0 → +1 eigenvalue, 1+ Id ⊕ Z ⊕ Id; true = 1 → -1 eigenvalue, 1 - Id ⊕ Z ⊕ Id
end

@testset "measure_matrix" begin
    # Test with a different idx， must be pbc.
    N = 3
    ϕ = (1 + √5) / 2
    τ = 1.0
    cstτ = (exp(1)+1)/2√(exp(2)+1)
    coef = (exp(1)-1)/2√(exp(2)+1)
    idx = 1


    model = AnyonModel(FibonacciAnyon(), N) # pbc is true by default
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 0.0 -2*coef*ϕ^(-3/2);
        0.0 cstτ+coef 0.0 0.0;
        0.0 0.0 cstτ+coef 0.0;
        -2*coef*ϕ^(-3/2) 0.0 0.0 cstτ+coef*(2ϕ^(-1)-1)
    ]
    Mppbc = FibonacciChain.measure_matrix(model, τ, idx, false) # pbc, s=0
    @test Mppbc == expected_matrix
    coef = (1-exp(1))/2√(exp(2)+1)
    expected_matrix = [
        cstτ+coef*(1-2ϕ^(-1)) 0.0 0.0 -2*coef*ϕ^(-3/2);
        0.0 cstτ+coef 0.0 0.0;
        0.0 0.0 cstτ+coef 0.0;
        -2*coef*ϕ^(-3/2) 0.0 0.0 cstτ+coef*(2ϕ^(-1)-1)
    ]
    Mmpbc = FibonacciChain.measure_matrix(model, τ, idx, true) # pbc, s=1
    @test Mmpbc == expected_matrix
    @test Mppbc^2+Mmpbc^2 ≈ I(4)
end

@testset "measuremap" begin
    N = 3
    model = AnyonModel(FibonacciAnyon(), N)
    τ = 1.0
    idx = 2
    sign = false # s=0
    cstτ = (exp(1)+1)/2√(exp(2)+1)
    coef = (exp(1)-1)/2√(exp(2)+1)
    ϕ = (1 + √5) / 2

    state = fill(1.0, 4)
    output = measuremap(model, τ, state, idx, sign)
    @test output == [
        cstτ+coef*(1-2ϕ^(-1))-2*coef*ϕ^(-3/2),
        cstτ+coef,
        cstτ+coef*(2ϕ^(-1)-1)-2*coef*ϕ^(-3/2),
        cstτ+coef,
    ]

    sign = true # s=1
    coef = (1-exp(1))/2√(exp(2)+1)
    output = measuremap(model, τ, state, idx, sign)
    @test output == [
        cstτ+coef*(1-2ϕ^(-1))-2*coef*ϕ^(-3/2),
        cstτ+coef,
        cstτ+coef*(2ϕ^(-1)-1)-2*coef*ϕ^(-3/2),
        cstτ+coef,
    ]

    # Test with a different state
    state = collect(1.0:4)
    output = measuremap(model, τ, state, idx, sign)
    @test output == [
        cstτ+coef*(1-2ϕ^(-1))-6*coef*ϕ^(-3/2),
        2(cstτ+coef),
        3(cstτ+coef*(2ϕ^(-1)-1))-2*coef*ϕ^(-3/2),
        4(cstτ+coef),
    ]

    # Try with obc
    model = AnyonModel(FibonacciAnyon(), N, pbc = false)
    state = collect(1.0:5)
    output = measuremap(model, τ, state, idx, sign)
    @test output == [
        cstτ+coef*(1-2ϕ^(-1))-6*coef*ϕ^(-3/2),
        2(cstτ+coef),
        3(cstτ+coef*(2ϕ^(-1)-1))-2*coef*ϕ^(-3/2),
        4(cstτ+coef),
        5(cstτ-coef),
    ]
end

@testset "laddermeasuremap" begin
    N = 3
    model = AnyonModel(FibonacciAnyon(), N)
    τ = 1.0
    idx = 2


    sign = true
    state = fill(1.0, 16)
    output = laddermeasuremap(model, τ, state, idx, sign)
    onechain_st = measuremap(model, τ, fill(1.0, 4), idx, sign)
    @test output ≈ kron(onechain_st, onechain_st)

    sign = true # s=1
    output = laddermeasuremap(model, τ, state, idx, sign)
    onechain_st = measuremap(model, τ, fill(1.0, 4), idx, sign)
    @test output ≈ kron(onechain_st, onechain_st)
end

@testset "measurement_enumeration" begin
    N=6
    model = AnyonModel(FibonacciAnyon(), N)
    energy, states = eigen(anyon_ham(model))
    antiGS = states[:, 1]

    τ = 0.0
    measurement_sites, measure_operator =
        FibonacciChain._obtain_measurement_config(model, 2)

    final_states, trajectories, probabilities =
        measurement_enumeration(model, τ, antiGS, measurement_sites)

    num_final_states = length(final_states)
    @test num_final_states == 2^length(measurement_sites)

    total_prob = sum(probabilities)
    @test isapprox(total_prob, 1.0, atol = 1e-6)

    @test sum(map(x->-x*log(x)/3, probabilities)) ≈ log(2) # Shannon entropy non-measurement state
end

@testset "_stochastic_measurement_layer" begin
    model = AnyonModel(FibonacciAnyon(), 6)
    τ = 1000.0
    state = zeros(length(anyon_basis(model)));
    state[1] = 1.0
    rng = MersenneTwister(42)
    measure_outcome = FibonacciChain._stochastic_measurement_layer(model, τ, state, rng = rng)
    @test measure_outcome.sample == [1, 0, 1]
    @test measure_outcome.free_energy ≈ 1.9248473002384137 atol=1e-6
end

@testset "_apply_measurement_layer" begin
    model = AnyonModel(FibonacciAnyon(), 6)
    τ = 1000.0
    state = zeros(length(anyon_basis(model)));
    state[1] = 1.0
    sample = BitVector(zeros(3))
    measure_outcome =
        FibonacciChain._apply_measurement_layer(model, τ, state, sample, layer_idx = 1)
    @test measure_outcome.free_energy ≈ 2.887270950357621 atol=1e-6
end

@testset "_born_measure" begin
    model = AnyonModel(FibonacciAnyon(), 6)
    t = 10
    measure_config =
        MeasureConfig(τ = 1000.0, t₂ = t, rng = MersenneTwister(42), mode = :Born)
    state = zeros(length(anyon_basis(model)));
    state[1] = 1.0

    measure_outcome = FibonacciChain._born_measure(model, state, measure_config)
    @test size(measure_outcome.samples) == (20, 3)
    @test measure_outcome.free_energys[end] ≈ 1.5009765892377303 atol=1e-6
end

@testset "_sample_measure" begin
    N = 6
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, measure_operator = :X)
    t = 10
    measure_config =
        MeasureConfig(τ = 1000.0, t₂ = t, rng = MersenneTwister(42), mode = :sample)
    state = zeros(length(anyon_basis(model)));
    state[1] = 1.0
    samples = BitMatrix(zeros(2t, N))

    measure_outcome = FibonacciChain._sample_measure(model, state, samples, measure_config)
    @test measure_outcome.state[[1, 64]] ≈ 1/√2 .* ones(2)
    @test measure_outcome.free_energys[end] ≈ 5log(2) atol=1e-6
end

@testset "boundary_evolution, bulk_evolution" begin
    N = 10
    τ = 1e3
    model = AnyonModel(FibonacciAnyon(), N)
    energy, states = Arpack.eigs(anyon_ham(model), nev = 1, which = :SR)
    antiGS = states[:, 1]
    measure_config = MeasureConfig(
        τ = τ,
        t₂ = 1,
        rng = MersenneTwister(42),
        mode = :Born,
        enable_τ_eff = false,
    )

    measure_outcome = boundary_evolution(model, antiGS, measure_config)
    sample_measured_state, sample, sample_free_energy =
        measure_outcome.state, measure_outcome.sample, measure_outcome.free_energy

    measure_config_boundary_generate =
        MeasureConfig(τ = τ, t₂ = 1, mode = :sample, enable_τ_eff = false)
    measure_outcome_boundary =
        boundary_evolution(model, antiGS, measure_config_boundary_generate, sample)

    @test measure_outcome_boundary.state ≈ sample_measured_state
    @test measure_outcome_boundary.free_energy ≈ sample_free_energy atol=1e-6

    st = zeros(length(anyon_basis(model)))
    st[1] = 1.0

    measure_config_bulk_evolution =
        MeasureConfig(τ = τ, t₂ = N, rng = MersenneTwister(42), mode = :Born)
    measure_outcome3 = bulk_evolution(model, st, measure_config_bulk_evolution)
    sample_measured_states, sample_bulk, sample_free_energy =
        measure_outcome3.state, measure_outcome3.samples, measure_outcome3.free_energys

    measure_config_bulk_generate = MeasureConfig(τ = τ, t₂ = N, mode = :sample)
    measure_outcome4 = bulk_evolution(model, st, measure_config_bulk_generate, sample_bulk)
    state, Fs = measure_outcome4.state, measure_outcome4.free_energys
    @test state ≈ sample_measured_states
end

@testset "boundary_Born" begin
    N=6
    model = AnyonModel(FibonacciAnyon(), N)
    energy, states = Arpack.eigs(anyon_ham(model), nev = 1, which = :SR)
    antiGS = states[:, 1]
    τ = 3.802

    measure_config = MeasureConfig(
        t₂ = 1,
        τ = τ,
        rng = MersenneTwister(100),
        mode = :Born,
        enable_τ_eff = false,
    )
    # all samples are Matrix now
    measure_outcome = boundary_evolution(model, antiGS, measure_config)
    measured_state, sample, sample_free_energy =
        measure_outcome.state, measure_outcome.sample, measure_outcome.free_energy

    @test BitVector(ones(3)) == sample
    @test sample_free_energy ≈ 0.38031571763999733 atol=1e-6
end

@testset "boundary_post_selection" begin
    N = 10
    τ = 1e3
    measure_config = MeasureConfig(τ = τ, t₂ = 1, mode = :sample, enable_τ_eff = false)
    model = AnyonModel(FibonacciAnyon(), N)

    energy, states = Arpack.eigs(anyon_ham(model), nev = 1, which = :SR)
    antiGS = states[:, 1]
    sample = BitVector(zeros(div(N, 2)))
    measure_outcome = boundary_evolution(model, antiGS, measure_config, sample) # layer_idx default to 1

    @test measure_outcome.free_energy / 5 ≈ 1.1136495433981064 atol = 1e-7
end

@testset "bulk_Born" begin
    L = 10
    t = 2L
    measure_config =
        MeasureConfig(τ = 1000.0, t₂ = t, rng = MersenneTwister(2), mode = :Born)
    model = AnyonModel(FibonacciAnyon(), L)

    st=zeros(length(anyon_basis(model)))
    st[1] = 1.0

    measure_outcome = bulk_evolution(model, st, measure_config)
    samples, sample_free_energy = measure_outcome.samples, measure_outcome.free_energys
    @test size(samples) == (2t, 5)
    @test measure_outcome.entanglement_entropys[1] ≈ 0.6895721925700435 atol = 1e-4
    @test measure_outcome.entanglement_entropys[end] > 0.7
    @test sample_free_energy[end] ≈ 3.371812546192422 atol=1e-6
end

@testset "bulk_post_selection" begin
    L = 10
    τ = 0.1
    D = 15L
    model = AnyonModel(FibonacciAnyon(), L)
    measure_config = MeasureConfig(τ = τ, t₂ = div(D, 2), mode = :sample)
    st=zeros(length(anyon_basis(model)))
    st[1] = 1.0
    average_EElis=zeros(L-1)

    EE_tlis = zeros(D)
    samples = BitMatrix(zeros(Int8, D, div(L, 2)))
    measure_outcome = bulk_evolution(model, st, measure_config, samples)
    samples, sample_free_energy = measure_outcome.samples, measure_outcome.free_energys
    state_t = measure_outcome.state
    EE = anyon_eelis(model, state_t)[5]
    @test samples[end, :] == fill(0, div(L, 2))
    @test EE ≈ 0.8098675501545762 atol = 1e-4
end

# Helper function to verify the distortion is working correctly
function verify_distortion(
    γ::Float64,
    original_traj::Vector{Int64},
    distorted_traj::Vector{Int64},
)
    """
    Calculate the conditional probability P(s̃|s) for verification.
    """
    conditional_prob = 1.0
    for j = 1:length(original_traj)
        s_j = original_traj[j]
        s_tilde_j = distorted_traj[j]
        conditional_prob *= (1 + γ * s_tilde_j * s_j) / 2
    end
    return conditional_prob
end

@testset "bayes_distort" begin
    γ = 0.0
    original_traj = [1, 0, 1, 0]
    probabilities = [0.25, 0.25, 0.25, 0.25]

    distorted_trajectories, distorted_probabilities =
        FibonacciChain.bayes_distort(γ, original_traj, probabilities)

    @test length(distorted_trajectories) == 2^4
    @test length(distorted_probabilities) == 2^4

    @test distorted_probabilities == 1/16 .* ones(16)

    γ = 1.0
    original_traj = [1, 0, 1, 0]

    probabilities = [0.25, 0.25, 0.25, 0.25]

    distorted_trajectories, distorted_probabilities =
        FibonacciChain.bayes_distort(γ, original_traj, probabilities)

    @test length(distorted_trajectories) == 2^4
    @test length(distorted_probabilities) == 2^4

    inds = findfirst(x -> x == [1, 1, 1, 1], distorted_trajectories)
    @test distorted_probabilities[inds] == (3/4)^2*(1/4)^2
end

function fitCCEntEntScal(
    SvN_list::Vector{Float64};
    err::Vector{Float64} = 0.0SvN_list,
    mincut::Int = 1,
    pbc::Bool = false,
)

    # log of chord length / 6 for open boundary
    logChord(l, L) = @. log(sin(π * l / L))/6

    L = length(SvN_list) + 1

    # fit scaling
    lm(x, p) = @. p[1] * x + p[2]
    xdata = logChord([1:(L-1);], L); #log.(sin.(π .* [1:L-1;] ./L))./6
    fit = curve_fit(lm, xdata[mincut:(L-mincut)], SvN_list[mincut:(L-mincut)], [0.5, 0.0])
    fitparam = fit.param
    cent = fitparam[1]
    cent_err = stderror(fit)[1]
    if pbc
        cent /= 2.0
        cent_err /= 2.0
    end
    println("cent ± cent_err is $(cent) ± $(cent_err)")

    return (cent, cent_err)
end

@testset "central_charge" begin
    N = 16
    τ = atanh(0.8) # critical point for IsingX
    model = AnyonModel(FibonacciAnyon(), N;)

    st = zeros(length(anyon_basis(model)))
    st[1] = 1.0
    t = 6N
    samples = BitMatrix(zeros(Int8, 2t, div(N, 2)))
    measure_config = MeasureConfig(τ = τ, t₂ = t, mode = :sample)

    measure_outcome = bulk_evolution(model, st, measure_config, samples)
    F = measure_outcome.free_energys
    final_st = measure_outcome.state
    EE = anyon_eelis(model, final_st)
    @test fitCCEntEntScal(EE, mincut = 2, pbc = true)[1][1] ≈ 0.8 atol=1e-1

    samples = BitMatrix(ones(Int8, 5N, div(N, 2)))
    measure_config = MeasureConfig(τ = τ, t₂ = div(5N, 2), mode = :sample,
        enforce_fibonacci_constraint = true)
    ψ0, sites = initial_mps(N)
    measure_outcome_mps = bulk_evolution(model, sites, ψ0, measure_config, samples)
    F = measure_outcome_mps.free_energys
    final_mps = measure_outcome_mps.state
    EE_mps = anyon_eelis(model, final_mps)
    c = fitCCEntEntScal(EE_mps, mincut = 4, pbc = true)[1]
    @test c ≈ 0.7 atol=1e-1
end

@testset "transfer matrix" begin
    N = 12
    τ = atanh(0.95) 
    model = AnyonModel(FibonacciAnyon(), N;)
    sample = BitMatrix(ones(Int8, 2, div(N, 2)))
    T = transfer_matrix(model, τ, sample)
    energy, states = eigen(T)
    @test -log(energy[end]) ≈ 4.1178289917939805 atol = 1e-6
    # Obtained from transfer matrix applied
end

@testset "post-selection glide momentum" begin
    L = 8
    τ = atanh(0.8)
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)
    ϕ = (1 + √5) / 2

    tci = postselection_glide_spectrum(model, τ, true; n_states = 4)
    @test tci.commutator_residual < 1e-12
    @test tci.glide_relation_residual < 1e-12
    @test maximum(tci.eigenvector_residuals) < 1e-12
    @test maximum(tci.momentum_quantization_residuals) < 1e-12
    @test tci.momentum_indices == [0, div(L, 2), 0, div(L, 2)]
    @test tci.topological_charges ≈ [ϕ, -inv(ϕ), -inv(ϕ), ϕ] atol = 1e-10

    potts = postselection_glide_spectrum(model, τ, false; n_states = 6)
    @test potts.commutator_residual < 1e-12
    @test potts.glide_relation_residual < 1e-12
    @test maximum(potts.eigenvector_residuals) < 1e-12
    @test maximum(potts.momentum_quantization_residuals) < 1e-12
end

@testset "lyapunov_spectrum" begin
    L = 8
    τ = atanh(0.95)
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)

    # Reference: direct diagonalization of a single-period transfer matrix
    sample_ref = BitMatrix(ones(Int8, 2, div(L, 2)))
    T = transfer_matrix(model, τ, sample_ref)
    energy = eigen(T).values
    sorted_energy = sort(energy, by = abs, rev = true)
    spectrum_ref = -log.(real.(sorted_energy[1:10]))

    # Multi-period sample: subspace iteration should converge to the same spectrum, should equals the post selection scenerio
    D = 100
    sample_long = BitMatrix(ones(Int8, D, div(L, 2)))
    spectrum_sub = lyapunov_spectrum(
        model, τ, sample_long; n_states = 10
    )
    # spectrum_sub is a ComplexF64 matrix of shape (10, 32)
    @test size(spectrum_sub) == (10, div(D,2))
    # eigvals does not guarantee ordering; sort both by magnitude before comparing
    @test spectrum_sub[:, end] ≈ spectrum_ref atol = 1e-2
end

@testset "batched Lyapunov frame propagation" begin
    L = 6
    τ = atanh(0.8)
    model = AnyonModel(SpinHalf(), L; model_type = :OBF, λ = 0.5, pbc = true)
    rng = MersenneTwister(91)
    states = randn(rng, length(anyon_basis(model)), 4)

    for layer in (1, 7, 14)
        measurement_sites, measure_model, strength =
            FibonacciChain._obtain_measurement_config(model, layer, τ)
        layer_sample = BitVector(rand(rng, Bool, length(measurement_sites)))
        expected = hcat([
            FibonacciChain._apply_measurement_layer(
                model,
                τ,
                states[:, column],
                layer_sample;
                layer_idx = layer,
                normalized = false,
            ).state for column = 1:size(states, 2)
        ]...)

        actual, _ = FibonacciChain._apply_measurement_frame_layer!(
            similar(states),
            copy(states),
            anyon_basis(measure_model),
            measure_model,
            strength,
            measurement_sites,
            layer_sample,
        )
        @test actual ≈ expected atol = 1e-13
    end
end

@testset "transfer_matrix_dynamics" begin
    L = 8
    τ = atanh(0.95)
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)

    # Reference: direct diagonalization of a single-period transfer matrix
    sample_ref = BitMatrix(ones(Int8, 2, div(L, 2)))
    T = transfer_matrix(model, τ, sample_ref)
    energy = eigen(T).values
    sorted_energy = sort(energy, by = abs, rev = true)
    spectrum_ref = real(sorted_energy[1:10])

    # Multi-period uniform sample: T_cum(step) = T^step
    sample_long = BitMatrix(ones(Int8, 64, div(L, 2)))
    spectrum_ed = real.(transfer_matrix_dynamics(
        model, τ, sample_long; n_spectrums = 10
    ))
    @test size(spectrum_ed) == (10, 32)

    # Step 1 should match the bare spectrum
    @test spectrum_ed[:, 1] ≈ spectrum_ref atol = 1e-10

    # Step 2 should match T^2 spectrum (eigenvalues squared)
    @test spectrum_ed[:, 2] ≈ spectrum_ref.^2 atol = 1e-8

    # Since |λ| < 1, the dominant eigenvalue should decrease with step
    dominant = abs.(spectrum_ed[1, :])
    @test all(diff(dominant) .< 0)

    # Single-period sample
    spectrum_short = transfer_matrix_dynamics(
        model, τ, sample_ref; n_spectrums = 10
    )
    @test size(spectrum_short) == (10, 1)
    @test spectrum_short[:, 1] ≈ spectrum_ref atol = 1e-10
end

@testset "lyapunov_spectrum_topological_sector" begin
    L = 8
    τ = atanh(0.95)
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)

    # Reference: eigenvalues of the single-period transfer matrix restricted to
    # a topological sector (Y eigenvalue ϕ for y=1, -1/ϕ for y=τ)
    ϕ = (1 + √5) / 2
    Y = topological_charge_operator(model)
    y_eigs = eigen(Symmetric(Y))

    sample_ref = BitMatrix(ones(Int8, 2, div(L, 2)))
    T = transfer_matrix(model, τ, sample_ref)

    n_states = 5
    # Finite-time exponents converge like ~1/periods; 800 periods give < 1e-2 error
    D = 1600
    sample_long = BitMatrix(ones(Int8, D, div(L, 2)))

    for (sector, y_value) in ((:trivial, ϕ), (:tau, -inv(ϕ)))
        V = y_eigs.vectors[:, abs.(y_eigs.values .- y_value) .< 1e-8]
        sector_dim = size(V, 2)
        spectrum_ref = sort(log.(abs.(eigvals(V' * T * V))), rev = true)

        # Repeating the same period forever: Lyapunov exponents converge to
        # log|eigenvalues| of the sector-restricted transfer matrix
        spectrum = lyapunov_spectrum_topological_sector(
            model, τ, sample_long;
            sector = sector,
            n_states = n_states,
            track_momentum = true,
        )

        @test spectrum.sector_dimension == sector_dim
        @test size(spectrum.lyapunov_exponents) == (n_states, div(D, 2))
        @test spectrum.free_energy_spectrum == -spectrum.lyapunov_exponents
        @test maximum(spectrum.sector_leakage) < 1e-9
        @test size(spectrum.momentum_weights) == (L, n_states, div(D, 2))
        @test all(isapprox.(
            sum(spectrum.momentum_weights; dims = 1),
            1.0;
            atol = 1e-10,
        ))
        @test sort(spectrum.lyapunov_exponents[:, end], rev = true) ≈
              spectrum_ref[1:n_states] atol = 1e-2
    end

    # Topological sectors require periodic boundaries
    model_obc = AnyonModel(FibonacciAnyon(), L; pbc = false)
    @test_throws ErrorException lyapunov_spectrum_topological_sector(model_obc, τ, sample_ref)
end

@testset "Fibonacci rank offsets for vectors and frames" begin
    rng = MersenneTwister(323)
    for L in (3,4,7,8), pbc in (true,false)
        model = AnyonModel(FibonacciAnyon(),L;pbc)
        basis = anyon_basis(model)
        frame = randn(rng,ComplexF64,length(basis),3)
        dest = similar(frame)
        for site in (pbc ? (1:L) : (2:L-1)), τ in (0.0,0.7,Inf), sign in (true,false)
            # Dense construction finds partners by binary search, independent of rank offsets.
            M = FibonacciChain.measure_matrix(model,τ,site,sign)
            v = frame[:,1]
            @test measuremap(model,τ,v,site,sign) ≈ M*v atol=1e-13
            @test FibonacciChain.measuremap!(fill!(similar(v),NaN),model,τ,v,site,sign,basis) ≈
                M*v atol=1e-13
            @test FibonacciChain._measuremap_frame_impl!(dest,basis,model,τ,frame,site,sign) ≈
                M*frame atol=1e-13
        end
    end
end

@testset "ED Born, fixed replay, terminal strength and encoded entropy" begin
    for L in (6,8), half in (false,true)
        model = AnyonModel(FibonacciAnyon(),L;pbc=true)
        v = normalize(randn(MersenneTwister(42),ComplexF64,length(anyon_basis(model))))
        initial = copy(v)
        rng = MersenneTwister(47)
        config = MeasureConfig(τ=0.7,t₂=3,mode=:Born,rng=rng,enable_τ_eff=half,track_y_expectation=true)
        born = bulk_evolution(model,v,config)
        @test v == initial
        expected_rng = MersenneTwister(47)
        psi = copy(initial)
        linear = copy(initial)
        for layer in 1:6
            τ = half && layer == 6 ? 0.35 : 0.7
            cost = 0.0
            for (col,site) in enumerate((isodd(layer) ? 2 : 1):2:L)
                first = FibonacciChain.measure_matrix(model,τ,site,false)*psi
                bit = rand(expected_rng) >= sum(abs2,first)
                @test born.samples[layer,col] == bit
                gate = FibonacciChain.measure_matrix(model,τ,site,bit)
                psi = gate*psi
                linear = gate*linear
                cost -= log(sum(abs2,psi))
                normalize!(psi)
            end
            @test born.free_energys[layer] ≈ cost atol=1e-6
            if iseven(layer)
                @test born.entanglement_entropys[layer÷2] ≈
                    ee(anyon_rdm(model,collect(1:L÷2),psi)) atol=1e-6
            end
        end
        @test rand(rng) == rand(expected_rng)
        @test born.state ≈ psi atol=1e-12
        replay = MeasureConfig(τ=0.7,t₂=3,mode=:sample,enable_τ_eff=half,track_y_expectation=true)
        fixed = bulk_evolution(model,v,replay,born.samples)
        @test fixed.state ≈ born.state atol=1e-12
        @test fixed.y_expectation_values ≈ born.y_expectation_values atol=1e-6
        raw = bulk_evolution(model,v,replay,born.samples,false)
        @test raw.state ≈ linear atol=1e-14
        @test all(iszero,raw.free_energys)
        @test v == initial
    end
end
