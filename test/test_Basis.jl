using FibonacciChain
using Test
using BitBasis
using LinearAlgebra
using Random

@testset "antimap" begin
    ϕ = (1+√5)/2
    @test FibonacciChain.antimap(bit"000", 2) == (bit"000", bit"010", -ϕ^(-1), -ϕ^(-3/2))
    @test FibonacciChain.antimap(bit"010", 2) == (bit"010", bit"000", -ϕ^(-2), -ϕ^(-3/2))
end

@testset "count_subBitStr" begin
    @test FibonacciChain.count_subBitStr(bit"00000") == 0
    @test FibonacciChain.count_subBitStr(bit"10000") == 0
    @test FibonacciChain.count_subBitStr(bit"10100") == 1
    @test FibonacciChain.count_subBitStr(bit"00100") == 0
    @test FibonacciChain.count_subBitStr(bit"10101") == 2
    @test FibonacciChain.count_subBitStr(bit"00101") == 1
    @test FibonacciChain.count_subBitStr(bit"010101") == 2 # Such config will be added additionally in PBC
end

@testset "actingHamobc" begin
    ϕ = (1+√5)/2
    T = BitStr{3}
    model = AnyonModel(FibonacciAnyon(), 3, pbc = false)
    output1 = FibonacciChain.actingHam(model, bit"000")
    expected1 = Dict(T(bit"000") => -ϕ^(-1), T(bit"010") => -ϕ^(-3/2))
    @test all(output1[k] ≈ v for (k, v) in expected1) &&
          length(output1) == length(expected1)

    output2 = FibonacciChain.actingHam(model, bit"010")
    expected2 = Dict(T(bit"000") => -ϕ^(-3/2), T(bit"010") => -ϕ^(-2))
    @test all(output2[k] ≈ v for (k, v) in expected2) &&
          length(output2) == length(expected2)

    output3 = FibonacciChain.actingHam(model, bit"001")
    expected3 = Dict(T(bit"001") => 0.0)
    @test all(output3[k] ≈ v for (k, v) in expected3) &&
          length(output3) == length(expected3)

    output4 = FibonacciChain.actingHam(model, bit"100")
    expected4 = Dict(T(bit"100") => 0.0)
    @test all(output4[k] ≈ v for (k, v) in expected4) &&
          length(output4) == length(expected4)

    output = FibonacciChain.actingHam(model, bit"101")
    expected = Dict(T(bit"101") => -1.0)
    @test all(output[k] ≈ v for (k, v) in expected) && length(output) == length(expected)
end

@testset "Fsymmetry_coef" begin
    ϕ = (1+√5)/2

    N = 2
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    T = BitStr{N}
    output1 = FibonacciChain.Fsymmetry_coef(model, T(bit"00"), T(bit"00"))
    @test output1 ≈ 1/ϕ^2
    output2 = FibonacciChain.Fsymmetry_coef(model, T(bit"01"), T(bit"00"))
    output3 = FibonacciChain.Fsymmetry_coef(model, T(bit"10"), T(bit"00"))
    @test output2 ≈ output3 ≈ 1/√ϕ
    output4 = FibonacciChain.Fsymmetry_coef(model, T(bit"01"), T(bit"01"))
    @test output4 ≈ 0

    N = 3
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    T = BitStr{N}
    output1 = FibonacciChain.Fsymmetry_coef(model, T(bit"000"), T(bit"010"))
    @test output1 ≈ -ϕ^(-3/2)
    output2 = FibonacciChain.Fsymmetry_coef(model, T(bit"010"), T(bit"000"))
    @test output2 ≈ -ϕ^(-3/2)
    output3 = FibonacciChain.Fsymmetry_coef(model, T(bit"000"), T(bit"000"))
    @test output3 ≈ -ϕ^(-3)
end

@testset "topological_symmetry_basismap" begin
    N = 4
    T = BitStr{N}
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    ϕ = (1+√5)/2
    @test FibonacciChain.topological_symmetry_basismap(model, T(bit"0000")) ≈
          [ϕ^(-4), ϕ^(-5/2), ϕ^(-5/2), ϕ^(-5/2), ϕ^(-1), ϕ^(-5/2), ϕ^(-1)]
    @test FibonacciChain.topological_symmetry_basismap(model, T(bit"0100")) ≈
          [ϕ^(-5/2), ϕ^(-1), -ϕ^(-2), 0, 0, -ϕ^(-2), ϕ^(-3/2)]
    @test FibonacciChain.topological_symmetry_basismap(model, T(bit"1010")) ≈
          [ϕ^(-1), ϕ^(-3/2), 0, ϕ^(-3/2), ϕ^(-2), 0, 0]
end


@testset "topological_charge_operator" begin
    ϕ = (1+√5)/2
    N = 2
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    Y = FibonacciChain.topological_charge_operator(model)
    @test Y ≈ Y'
    vals = eigvals(Y)
    # Eigenvalues of the topological charge operator are S_{τQ}/S_{1Q}:
    # ϕ (total charge 1 sector, 1 state) and -ϕ⁻¹ (total charge τ sector, 2 states).
    @test vals ≈ sort(vcat(fill(ϕ, 1), fill(-ϕ^(-1), 2)))

    N = 4
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    Y = FibonacciChain.topological_charge_operator(model)
    @test Y ≈ Y'
    vals = eigvals(Y)
    # Eigenvalues of the topological charge operator are S_{τQ}/S_{1Q}:
    # ϕ (total charge 1 sector, 2 states) and -ϕ⁻¹ (total charge τ sector, 5 states).
    @test vals ≈ sort(vcat(fill(ϕ, 2), fill(-ϕ^(-1), 5)))
end

@testset "actingHampbc" begin
    ϕ = (1+√5)/2
    T = BitStr{3}
    model = AnyonModel(FibonacciAnyon(), 3, pbc = true)
    output1 = FibonacciChain.actingHam(model, bit"000")
    expected1 = Dict(
        T(bit"000") => -3ϕ^(-1),
        T(bit"100") => -ϕ^(-3/2),
        T(bit"010") => -ϕ^(-3/2),
        T(bit"001") => -ϕ^(-3/2),
    )
    @test all(output1[k] ≈ v for (k, v) in expected1) &&
          length(output1) == length(expected1)

    output2 = FibonacciChain.actingHam(model, bit"010")
    expected2 = Dict(T(bit"000") => -ϕ^(-3/2), T(bit"010") => -ϕ^(-2))
    @test all(output2[k] ≈ v for (k, v) in expected2) &&
          length(output2) == length(expected2)

    output3 = FibonacciChain.actingHam(model, bit"001")
    expected3 = Dict(T(bit"000") => -ϕ^(-3/2), T(bit"001") => -ϕ^(-2))
    @test all(output3[k] ≈ v for (k, v) in expected3) &&
          length(output3) == length(expected3)

    output4 = FibonacciChain.actingHam(model, bit"100")
    expected4 = Dict(T(bit"000") => -ϕ^(-3/2), T(bit"100") => -ϕ^(-2))
    @test all(output4[k] ≈ v for (k, v) in expected4) &&
          length(output4) == length(expected4)

    T10 = BitStr{10}
    output = FibonacciChain.actingHam(AnyonModel(FibonacciAnyon(), 10), bit"1000010000")
    expected = Dict(
        T10(bit"1000010000") => -(4ϕ^(-1)+2ϕ^(-2)),
        T10(bit"0000010000") => -ϕ^(-3/2),
        T10(bit"1010010000") => -ϕ^(-3/2),
        T10(bit"1000010010") => -ϕ^(-3/2),
        T10(bit"1000010100") => -ϕ^(-3/2),
        T10(bit"1000000000") => -ϕ^(-3/2),
        T10(bit"1001010000") => -ϕ^(-3/2),
    )
    @test all(output[k] ≈ v for (k, v) in expected) && length(output) == length(expected)
end

@testset "basis.jl" begin
    # Test the Fibonacci basis creation
    fib_basis = anyon_basis(AnyonModel(FibonacciAnyon(), 5, pbc = true))
    @test length(fib_basis) == 11
    fib_basis = anyon_basis(AnyonModel(FibonacciAnyon(), 5, pbc = false))
    @test length(fib_basis) == 13
    # Test the Fibonacci Hamiltonian
    fib_ham = anyon_ham(AnyonModel(FibonacciAnyon(), 5, pbc = true))
    @test size(fib_ham) == (11, 11)
    @test ishermitian(fib_ham)

    @test anyon_ham(AnyonModel(FibonacciAnyon(), 3, pbc = false)) ≈ [
        -0.6180339887498948 0.0 -0.48586827175664565 0.0 0.0;
        0.0 0.0 0.0 0.0 0.0;
        -0.48586827175664565 0.0 -0.3819660112501051 0.0 0.0;
        0.0 0.0 0.0 0.0 0.0;
        0.0 0.0 0.0 0.0 -1.0
    ]
    @test anyon_ham(AnyonModel(FibonacciAnyon(), 3, pbc = true)) ≈ [
        -1.8541019662496843 -0.48586827175664565 -0.48586827175664565 -0.48586827175664565;
        -0.48586827175664565 -0.3819660112501051 0.0 0.0;
        -0.48586827175664565 0.0 -0.3819660112501051 0.0;
        -0.48586827175664565 0.0 0.0 -0.3819660112501051
    ]
end

@testset "process_join" begin
    # [[000 ₍₂₎, 001 ₍₂₎, 010 ₍₂₎, 100 ₍₂₎, 101 ₍₂₎], [000 ₍₂₎, 001 ₍₂₎, 010 ₍₂₎, 100 ₍₂₎, 101 ₍₂₎]]
    lis1 = BitStr{2}[0, 1, 2]
    lis2 = BitStr{3}[0, 1, 2, 4, 5]
    res = FibonacciChain.process_join(lis1, lis2)
    @test res == [join(l1, l2) for l1 in lis1 for l2 in lis2]

    # joint_basis
    res = FibonacciChain.joint_basis(FibonacciAnyon(), [2, 3])
    @test res == [join(l1, l2) for l1 in lis1 for l2 in lis2]

    lis1 = anyon_basis(AnyonModel(FibonacciAnyon(), 1, pbc = false))
    lis2 = anyon_basis(AnyonModel(FibonacciAnyon(), 2, pbc = false))
    res = FibonacciChain.joint_basis(FibonacciAnyon(), [1, 2])
    # Ensureing the order is 2*1, not 1*2
    # kron(st1*st2') is in order 1*2, while reshape(st1*st2',9) is in order 2*1
    @test res == vec([join(l1, l2) for l1 in lis1 for l2 in lis2])
    @test res != [join(l2, l1) for l1 in lis1, l2 in lis2]


    # Test disjoint system joint_basis
    res = FibonacciChain.joint_basis(FibonacciAnyon(), FibonacciAnyon(), [1], [2])
    @test res == [
        join(l1, l2) for l1 in anyon_basis(AnyonModel(FibonacciAnyon(), 1, pbc = false)) for
        l2 in anyon_basis(AnyonModel(FibonacciAnyon(), 2, pbc = false))
    ]
    res = FibonacciChain.joint_basis(SpinHalf(), SpinHalf(), [1], [2])
    @test res == vec([
        join(l1, l2) for l1 in anyon_basis(AnyonModel(SpinHalf(), 1; model_type=:Ising, pbc = false)) for
        l2 in anyon_basis(AnyonModel(SpinHalf(), 2; model_type=:Ising, pbc = false))
    ])
    res = FibonacciChain.joint_basis(SpinHalf(), FibonacciAnyon(), [1], [2])
    @test res == vec([
        join(l1, l2) for l1 in anyon_basis(AnyonModel(SpinHalf(), 1; model_type=:Ising, pbc = false)) for
        l2 in anyon_basis(AnyonModel(FibonacciAnyon(), 2, pbc = false))
    ])
    res = FibonacciChain.joint_basis(FibonacciAnyon(), SpinHalf(), [1], [2])

    # move_subsystem
    res = FibonacciChain.move_subsystem(BitStr{5,Int}, bit"111", [1, 2, 5])
    @test res == BitStr{5}(bit"11001")

    # takeenviron
    bs, mask = BitStr{5}(0b11001), BitStr{5}(0b10001)
    env = FibonacciChain.takeenviron(bs, mask)
    sys = FibonacciChain.takesystem(bs, mask)
    @test env == BitStr{5}(0b01000)
    @test sys == BitStr{5}(0b10001)
end

@testset "connected components" begin
    v = [1, 2, 4, 5, 7]
    @test FibonacciChain.connected_components(v) == [[1, 2], [4, 5], [7]]
    @test FibonacciChain.connected_components([1, 2, 3, 7, 8, 9]) == [[1, 2, 3], [7, 8, 9]]
end

@testset "anyon_rdm" begin
    N = 3
    model = AnyonModel(FibonacciAnyon(), N)
    st = ones(length(anyon_basis(model)));
    st /= norm(st)  # Normalize the state
    # The empty subsystem
    rdm = anyon_rdm(model, Int64[], st)
    @test rdm ≈ ones(Float64, 1, 1)

    # The total system
    rdm = anyon_rdm(model, collect(1:N), st)
    @test rdm ≈ st*st'

    rdm = anyon_rdm(model, [1], st)
    @test rdm ≈ [0.75 0.25; 0.25 0.25]
end

@testset "anyon_rdm_Ising" begin
    N = 3
    st = zeros(2^N);
    st[1]=1;
    st[end]=1;
    st /= norm(st)  # Normalize the state
    model = AnyonModel(SpinHalf(), N; model_type=:Ising)
    rdm = anyon_rdm(model, Int[], st)
    @test rdm ≈ ones(Float64, 1, 1)

    rdm = anyon_rdm(model, collect(1:N), st)
    @test rdm ≈ st*st'

    rdm = anyon_rdm(model, [1], st)
    @test rdm ≈ 0.5*I(2)
end

@testset "anyon_rdm_matrix" begin
    N = 4
    model = AnyonModel(FibonacciAnyon(), N)
    st = zeros(length(anyon_basis(model)));
    st[5]=1;
    st[end]=1;
    st /= norm(st)  # Normalize the state

    rdm = anyon_rdm(model, collect(1:2), st*st')
    @test rdm ≈ diagm([0.0, 0.5, 0.5])
    rdm = anyon_rdm(model, collect(1:N), st*st')
    @test rdm ≈ st*st'

    model2 = AnyonModel(SpinHalf(), N; model_type=:Ising)
    st = zeros(2^N);
    st[1]=1;
    st[end]=1;
    st /= norm(st)  # Normalize the state

    rdm = anyon_rdm(model2, [1, 2], st*st') ≈ diagm([0.5, 0.0, 0.0, 0.5])

    st = zeros(2^2);
    st[1]=1;
    st[end]=1;
    st /= norm(st)  # Normalize the state
    rdm = anyon_rdm(AnyonModel(SpinHalf(), 2; model_type=:Ising), [1], st*st') ≈ 0.5 * I(2)
end

@testset "anyon_basis_K" begin
    N = 8
    model = AnyonModel(FibonacciAnyon(), N)
    k = 0
    fib_basis_k = anyon_basis(model, k)[1]
    @test length(fib_basis_k) == 8  # Check the length of the basis
    @test [i.buf for i in fib_basis_k] == [0, 1, 5, 9, 17, 21, 37, 85]
end

@testset "anyon_ham_K" begin
    N = 8
    model = AnyonModel(FibonacciAnyon(), N)
    k = 0
    fib_ham_k = anyon_ham(model, k)
    H = anyon_ham(model)
    @test size(fib_ham_k) == (8, 8)  # Check the size of the Hamiltonian matrix
    @test ishermitian(fib_ham_k)  # Check if the Hamiltonian is Hermitian
    @test eigvals(H)[1] ≈ eigvals(fib_ham_k)[1]  # Check if the ground state energy matches
end

@testset "mapst_sec2tot, anyon_rdm_sec" begin
    N = 8
    k = 0
    model = AnyonModel(FibonacciAnyon(), N)
    fib_ham_k = anyon_ham(model, k)
    H = anyon_ham(model)

    sec_gs = eigvecs(fib_ham_k)[:, 1]
    gs = eigvecs(H)[:, 1]
    mapped_st = FibonacciChain.mapst_sec2tot(model, sec_gs, k)
    @test isapprox(abs.(mapped_st), abs.(gs), atol = 1e-9) # Check if the mapped state matches the ground state

    rdm_sec = anyon_rdm_sec(model, collect(1:div(N, 2)), sec_gs, k)
    rdm = anyon_rdm(model, collect(1:div(N, 2)), gs)
    @test rdm_sec ≈ rdm  # Check if the reduced density matrix matches
end

@testset "disjoint_rdm" begin
    N1 = 4
    N2 = 4
    model1 = AnyonModel(FibonacciAnyon(), N1)
    model2 = AnyonModel(FibonacciAnyon(), N2)
    state = zeros(length(anyon_basis(model1)) * length(anyon_basis(model2)));
    state[1] = 1;
    state[end] = 1
    state = state ./ norm(state)  # Normalize the state
    subsystemsA = [1, 2]
    subsystemsB = [1, 2]

    rdm_result = disjoint_rdm(model1, model2, subsystemsA, subsystemsB, state)
    @test size(rdm_result) == (9, 9)  # Check the size of the reduced density matrix
    @test rdm_result[1, 1] ≈ rdm_result[end, end] ≈ 0.5

    # Test for one subsystem is empty
    rdm_result_empty1 = disjoint_rdm(model1, model2, Int64[], subsystemsB, state)
    @test diag(rdm_result_empty1) ≈ [0.5, 0.0, 0.5]

    rdm_result_empty2 = disjoint_rdm(model1, model2, subsystemsA, Int64[], state)
    @test diag(rdm_result_empty2) ≈ [0.5, 0.0, 0.5]
end

@testset "disjoint_rdm_Ising" begin
    N1 = 4
    N2 = 4
    model1 = AnyonModel(SpinHalf(), N1; model_type=:Ising)
    model2 = AnyonModel(SpinHalf(), N2; model_type=:Ising)
    state = zeros(length(anyon_basis(model1)) * length(anyon_basis(model2)));
    state[1] = 1;
    state[end] = 1
    state = state ./ norm(state)  # Normalize the state
    subsystemsA = [1, 2]
    subsystemsB = [1, 2]

    rdm_result = disjoint_rdm(model1, model2, subsystemsA, subsystemsB, state)
    @test size(rdm_result) == (16, 16)  # Check the size of the reduced density matrix
    @test rdm_result[1, 1] ≈ rdm_result[end, end] ≈ 0.5

    rdm_result_empty1 = disjoint_rdm(model1, model2, Int64[], subsystemsB, state)
    @test all(diag(rdm_result_empty1) ≈ [0.5, 0.0, 0.0, 0.5])

    rdm_result_empty2 = disjoint_rdm(model1, model2, subsystemsA, Int64[], state)
    @test all(diag(rdm_result_empty2) ≈ [0.5, 0.0, 0.0, 0.5])

end

@testset "disjoint_rdm_mixed" begin
    N1 = 4
    N2 = 4
    model1 = AnyonModel(FibonacciAnyon(), N1)
    model2 = AnyonModel(SpinHalf(), N2; model_type=:Ising)
    state = zeros(length(anyon_basis(model1)) * length(anyon_basis(model2)));
    state[1] = 1;
    state[end] = 1
    state = state ./ norm(state)  # Normalize the state
    subsystemsA = [1, 2]
    subsystemsB = [1, 2]

    rdm_result = disjoint_rdm(model1, model2, subsystemsA, subsystemsB, state)
    @test size(rdm_result) == (12, 12)  # Check the size of the reduced density matrix
    @test rdm_result[1, 1] ≈ rdm_result[end, end] ≈ 0.5

    # Test for one subsystem is empty
    rdm_result_empty1 = disjoint_rdm(model1, model2, Int64[], subsystemsB, state)
    @test diag(rdm_result_empty1) ≈ [0.5, 0.0, 0.0, 0.5]

    rdm_result_empty2 = disjoint_rdm(model1, model2, subsystemsA, Int64[], state)
    @test diag(rdm_result_empty2) ≈ [0.5, 0.0, 0.5]

    # One is empty, the other is total
    rdm_result_empty_total1 =
        disjoint_rdm(model1, model2, Int64[], collect(1:N2), state, pbcB = model2.pbc) # add pbcB no difference here since pbc 2^N basis is no difference with obc
    rdm_result_empty_total2 =
        disjoint_rdm(model1, model2, collect(1:N1), Int64[], state, pbcA = model1.pbc) # only difference for Fibonacci model
    @test rdm_result_empty_total1[1, 1] ≈ rdm_result_empty_total1[16, 16] ≈ 0.5
    @test rdm_result_empty_total2[1, 1] ≈ rdm_result_empty_total2[7, 7] ≈ 0.5
end

@testset "disjoint_rdm and ref qubit" begin
    L=6
    model = AnyonModel(SpinHalf(), L; model_type=:Ising, pbc = true, measure_operator = :X)
    t₂ = 10
    sample = BitMatrix(ones(Int, 2t₂, L))
    τ = log(1 + √2)
    config = MeasureConfig(τ = τ, t₂ = t₂, rng = MersenneTwister(1234), mode = :sample)

    initial_state = zeros(length(anyon_basis(model)))
    initial_state[1] = 1.0
    mo = bulk_evolution(model, initial_state, config, sample)
    final_state = mo.state

    ref_model = AnyonModel(SpinHalf(), 2; model_type=:Ising, pbc = false, measure_operator = :X)
    ref_config = MeasureConfig(
        τ = τ,
        t₂ = 8,
        t₁ = 5,
        x₁ = 1,
        x₂ = 1,
        rng = MersenneTwister(1234),
        mode = :sample,
    )
    ref_mo = reference_evolution(model, mo.state, ref_config, sample)
    st, samples, sample_free_energy = ref_mo.state, ref_mo.samples, ref_mo.free_energys
    ρ1 = disjoint_rdm(ref_model, model, Int64[], collect(1:div(L, 2)), st)
    ρ2 = disjoint_rdm(ref_model, model, Int64[], collect(1:L), st)
    ρ2r = anyon_rdm(model, collect(1:div(L, 2)), ρ2)
    S1 = ee(ρ1)
    S2 = ee(ρ2r)
    @test S1 ≈ S2
end

@testset "factorized Fibonacci topological charge" begin
    rng = MersenneTwister(42)
    for pbc in (false, true), L in (1, 2, 3, 4, 8, 9, 12)
        model = AnyonModel(FibonacciAnyon(), L; pbc)
        dense = topological_charge_operator(model)
        Y = topological_charge_map(model)
        n = size(dense, 1)
        x = randn(rng, Float32, n)
        states = randn(rng, ComplexF64, n, 3)
        @test size(Y) == size(dense)
        @test size(Y, 2) == n
        @test eltype(Y) == Float64
        @test Y * x ≈ dense * x
        @test Y * view(states, :, 1) ≈ dense * view(states, :, 1)
        @test Y * states ≈ dense * states
        @test size(Y * states[:, 1:0]) == (n, 0)
        @test_throws DimensionMismatch Y * zeros(n + 1)
        @test_throws DimensionMismatch Y * zeros(n + 1, 0)
    end
end

@testset "periodic Fibonacci sector dimensions" begin
    ϕ = (1 + √5) / 2
    for L in 2:10
        model = AnyonModel(FibonacciAnyon(), L; pbc = true)
        spectrum = eigvals(Symmetric(topological_charge_operator(model)))
        @test topological_sector_dimension(model, :trivial) == count(y -> y ≈ ϕ, spectrum)
        @test topological_sector_dimension(model, :tau) == count(y -> y ≈ -inv(ϕ), spectrum)
    end
    model = AnyonModel(FibonacciAnyon(), 8; pbc = false)
    @test_throws ArgumentError topological_sector_dimension(model, :tau)
end

@testset "Sorted Fibonacci paths match explicit bit constraints" begin
    for L in 1:12, pbc in (false,true)
        expected = [x for x in 0:(1<<L)-1 if iszero(x & (x>>1)) &&
            (!pbc || L == 1 || iszero((x>>(L-1)) & x))]
        @test Int.(anyon_basis(AnyonModel(FibonacciAnyon(), L; pbc))) == expected
    end
end
