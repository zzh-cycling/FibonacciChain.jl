using FibonacciChain
using Test
using BitBasis
using LinearAlgebra
using Random

@testset "build_extended_basis" begin
    N = 3
    k_total = 2
    T = BitStr{N+k_total,Int}
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    basis = anyon_basis(model)
    extended_basis = FibonacciChain.build_extended_basis(k_total, basis)

    @test length(extended_basis) == 4 * length(basis)
    @test extended_basis == T.([0, 1, 2, 4, 8, 9, 10, 12, 16, 17, 18, 20, 24, 25, 26, 28])

    k_total = 1
    T = BitStr{N+k_total,Int}
    extended_basis = FibonacciChain.build_extended_basis(k_total, basis)

    @test length(extended_basis) == 2 * length(basis)
    @test extended_basis == T.([0, 1, 2, 4, 8, 9, 10, 12])

    k_total = 0
    extended_basis = FibonacciChain.build_extended_basis(k_total, basis)
    @test length(extended_basis) == length(basis)
    @test extended_basis == basis

    # Test for Ising basis
    model_Ising = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true)
    basis_ising = anyon_basis(model_Ising)
    extended_basis_ising = FibonacciChain.build_extended_basis(0, basis_ising)
    @testset extended_basis_ising == basis_ising

    extended_basis_ising1 = FibonacciChain.build_extended_basis(1, basis_ising)
    @test extended_basis_ising1 == anyon_basis(AnyonModel(SpinHalf(), N+1; model_type=:Ising, pbc = true))

    extended_basis_ising2 = FibonacciChain.build_extended_basis(2, basis_ising)
    @test extended_basis_ising2 == anyon_basis(AnyonModel(SpinHalf(), N+2; model_type=:Ising, pbc = true))
end

@testset "reference_measure_basismap" begin
    # Now main system is Fibonacci anyon
    N = 3
    τ = 1.0
    sign = false
    k_old = 1
    T = BitStr{N,Int}
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    basislis = anyon_basis(model)
    l = length(basislis)
    output11 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        T,
        τ,
        basislis,
        1,
        sign,
        k_old = 0,
    )
    output12 = FibonacciChain.measure_basismap.(Ref(model), τ, basislis, 1, sign)
    output21 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        T,
        τ,
        basislis,
        2,
        sign,
        k_old = 0,
    )
    output22 = FibonacciChain.measure_basismap.(Ref(model), τ, basislis, 2, sign)
    output31 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        T,
        τ,
        basislis,
        3,
        sign,
        k_old = 0,
    )
    output32 = FibonacciChain.measure_basismap.(Ref(model), τ, basislis, 3, sign)
    @test all([all(output11[i] == output12[i]) for i = 1:l])
    @test all([all(output21[i] == output22[i]) for i = 1:l])
    @test all([all(output31[i] == output32[i]) for i = 1:l])

    extended_basis = FibonacciChain.build_extended_basis(1, basislis)
    output13 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+1,Int},
        τ,
        extended_basis,
        1,
        sign,
        k_old = 1,
    )
    output23 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+1,Int},
        τ,
        extended_basis,
        2,
        sign,
        k_old = 1,
    )
    output33 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+1,Int},
        τ,
        extended_basis,
        3,
        sign,
        k_old = 1,
    )

    @test all([all([all(output13[i+j*l] == output12[i]) for i = 1:l]) for j = 0:1])
    @test all([all([all(output23[i+j*l] == output22[i]) for i = 1:l]) for j = 0:1])
    @test all([all([all(output33[i+j*l] == output32[i]) for i = 1:l]) for j = 0:1])

    extended_basis2 = FibonacciChain.build_extended_basis(2, basislis)
    output14 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+2,Int},
        τ,
        extended_basis2,
        1,
        sign,
        k_old = 2,
    )
    output24 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+2,Int},
        τ,
        extended_basis2,
        2,
        sign,
        k_old = 2,
    )
    output34 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+2,Int},
        τ,
        extended_basis2,
        3,
        sign,
        k_old = 2,
    )

    @test all([all([all(output14[i+j*l] == output12[i]) for i = 1:l]) for j = 0:3])
    @test all([all([all(output24[i+j*l] == output22[i]) for i = 1:l]) for j = 0:3])
    @test all([all([all(output34[i+j*l] == output32[i]) for i = 1:l]) for j = 0:3])
end

@testset "reference_measure_basismap_Ising" begin
    # Now main system is Ising anyon
    N = 3
    τ = 1000.0
    sign = false
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :X)
    k_old = 1
    T = BitStr{N,Int}
    basislis = anyon_basis(model)
    l = length(basislis)

    output11 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        T,
        τ,
        basislis,
        1,
        sign,
        k_old = 0,
    )
    output12 = FibonacciChain.measure_basismap.(Ref(model), τ, basislis, 1, sign)
    output21 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        T,
        τ,
        basislis,
        2,
        sign,
        k_old = 0,
    )
    output22 = FibonacciChain.measure_basismap.(Ref(model), τ, basislis, 2, sign)
    output31 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        T,
        τ,
        basislis,
        3,
        sign,
        k_old = 0,
    )
    output32 = FibonacciChain.measure_basismap.(Ref(model), τ, basislis, 3, sign)
    @test all([all(output11[i] == output12[i]) for i = 1:l])
    @test all([all(output21[i] == output22[i]) for i = 1:l])
    @test all([all(output31[i] == output32[i]) for i = 1:l])

    extended_basis = FibonacciChain.build_extended_basis(1, basislis)
    output13 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+1},
        τ,
        extended_basis,
        1,
        sign,
        k_old = 1,
    )
    output23 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+1},
        τ,
        extended_basis,
        2,
        sign,
        k_old = 1,
    )
    output33 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+1},
        τ,
        extended_basis,
        3,
        sign,
        k_old = 1,
    )

    @test all([all([all(output13[i+j*l] == output12[i]) for i = 1:l]) for j = 0:1])
    @test all([all([all(output23[i+j*l] == output22[i]) for i = 1:l]) for j = 0:1])
    @test all([all([all(output33[i+j*l] == output32[i]) for i = 1:l]) for j = 0:1])

    extended_basis2 = FibonacciChain.build_extended_basis(2, basislis)
    output14 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+2,Int},
        τ,
        extended_basis2,
        1,
        sign,
        k_old = 2,
    )
    output24 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+2,Int},
        τ,
        extended_basis2,
        2,
        sign,
        k_old = 2,
    )
    output34 = FibonacciChain.reference_measure_basismap.(
        Ref(model),
        T,
        BitStr{N+2,Int},
        τ,
        extended_basis2,
        3,
        sign,
        k_old = 2,
    )

    @test all([all([all(output14[i+j*l] == output12[i]) for i = 1:l]) for j = 0:3])
    @test all([all([all(output24[i+j*l] == output22[i]) for i = 1:l]) for j = 0:3])
    @test all([all([all(output34[i+j*l] == output32[i]) for i = 1:l]) for j = 0:3])

    # Test the IsingZZ
    model_ZZ = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :ZZ)
    output12zz = FibonacciChain.measure_basismap.(Ref(model_ZZ), τ, basislis, 1, sign)
    output22zz = FibonacciChain.measure_basismap.(Ref(model_ZZ), τ, basislis, 2, sign)
    output32zz = FibonacciChain.measure_basismap.(Ref(model_ZZ), τ, basislis, 3, sign)

    extended_basis = FibonacciChain.build_extended_basis(1, basislis)
    output13zz = FibonacciChain.reference_measure_basismap.(
        Ref(model_ZZ),
        T,
        BitStr{N+1},
        τ,
        extended_basis,
        1,
        sign,
        k_old = 1,
    )
    output23zz = FibonacciChain.reference_measure_basismap.(
        Ref(model_ZZ),
        T,
        BitStr{N+1},
        τ,
        extended_basis,
        2,
        sign,
        k_old = 1,
    )
    output33zz = FibonacciChain.reference_measure_basismap.(
        Ref(model_ZZ),
        T,
        BitStr{N+1},
        τ,
        extended_basis,
        3,
        sign,
        k_old = 1,
    )

    @test all([all([all(output13zz[i+j*l] == output12zz[i]) for i = 1:l]) for j = 0:1])
    @test all([all([all(output23zz[i+j*l] == output22zz[i]) for i = 1:l]) for j = 0:1])
    @test all([all([all(output33zz[i+j*l] == output32zz[i]) for i = 1:l]) for j = 0:1])
end

@testset "reference_measuremap" begin
    N = 3
    τ = 1000.0
    sign = false
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    k_old = 1
    st = ones(4)/2;
    ϕ = (1 + √5) / 2

    add_st = FibonacciChain.add_reference_qubits_reset(model, st, 1)[3]

    ext_basis = FibonacciChain.build_extended_basis(1, anyon_basis(model))
    output13 = FibonacciChain.reference_measuremap(
        model,
        τ,
        add_st,
        1,
        sign,
        k_old = 1,
        extended_basis = ext_basis,
    )
    output23 = FibonacciChain.reference_measuremap(
        model,
        τ,
        add_st,
        2,
        sign,
        k_old = 1,
        extended_basis = ext_basis,
    )
    output33 = FibonacciChain.reference_measuremap(
        model,
        τ,
        add_st,
        3,
        sign,
        k_old = 1,
        extended_basis = ext_basis,
    )
    @test output13 == 0.5*[(1-ϕ^(-1)), 1, 1, -ϕ^(-3/2), -ϕ^(-3/2), 0, 0, ϕ^(-1)]
    @test output23 == 0.5*[(1-ϕ^(-1) - ϕ^(-3/2)), 1, ϕ^(-1)-ϕ^(-3/2), 0, 0, 0, 0, 1]
    @test output33 == 0.5*[(1-ϕ^(-1) - ϕ^(-3/2)), ϕ^(-1)-ϕ^(-3/2), 1, 0, 0, 0, 0, 1]

    output13 = FibonacciChain.reference_measuremap(
        model,
        τ,
        st,
        1,
        false,
        k_old = 0,
        extended_basis = anyon_basis(model),
    )
    output23 = FibonacciChain.reference_measuremap(
        model,
        τ,
        st,
        2,
        false,
        k_old = 0,
        extended_basis = anyon_basis(model),
    )
    output33 = FibonacciChain.reference_measuremap(
        model,
        τ,
        st,
        3,
        true,
        k_old = 0,
        extended_basis = anyon_basis(model),
    )
    @test output13 == measuremap(model, τ, st, 1, false)
    @test output23 == measuremap(model, τ, st, 2, false)
    @test output33 == measuremap(model, τ, st, 3, true)
end

@testset "reference_measuremap_Ising" begin
    N = 3
    τ = 1000.0
    sign = false
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :X)
    k_old = 1
    T = BitStr{N,Int}
    st = zeros(2^N);
    st[1] = 1
    add_st = FibonacciChain.add_reference_qubits_reset(model, st, 1)[3]

    ext_basis = FibonacciChain.build_extended_basis(1, anyon_basis(model))
    output13 = FibonacciChain.reference_measuremap(
        model,
        τ,
        add_st,
        1,
        sign,
        k_old = 1,
        extended_basis = ext_basis,
    )
    output23 = FibonacciChain.reference_measuremap(
        model,
        τ,
        add_st,
        2,
        sign,
        k_old = 1,
        extended_basis = ext_basis,
    )

    model2 = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :ZZ)
    output33 = FibonacciChain.reference_measuremap(
        model2,
        τ,
        add_st,
        3,
        sign,
        k_old = 1,
        extended_basis = ext_basis,
    )
    @test output13[[1, 5, 9, 13]] ≈ 1/2√2*ones(4)
    @test output23[[1, 3, 13, 15]] ≈ 1/2√2*ones(4)
    @test output33[[1]] ≈ [1/√2]
end

@testset "concat_bell_pair" begin
    N = 3
    st = ones(4)/2;
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    basis_F = anyon_basis(model)
    ext_basis = FibonacciChain.build_extended_basis(1, basis_F)
    bell_st =
        FibonacciChain.concat_bell_pair(N, st, basis_F, ext_basis, site_idx = 1, k_old = 0)
    @test bell_st[[1, 2, 3, 8]] == 1/2*ones(4)
end

@testset "add_reference_qubits" begin
    N = 3
    st = ones(4)/2;
    # Test add_reference_qubit reset to 0
    add_model = AnyonModel(FibonacciAnyon(), N+1, pbc = true)
    add_st = FibonacciChain.add_reference_qubits_reset(add_model, ones(7) ./ √7, 1)[3]
    @test add_st[[collect(1:5)..., 13, 14]] ≈ 0.37796447300922725*ones(7)


    add_stp = FibonacciChain.add_reference_qubits_reset(add_model, add_st, 1)[3]
    @test add_stp[[collect(1:5)..., 20, 21]] ≈ 0.37796447300922725*ones(7)

    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    add_st1 = FibonacciChain.add_reference_qubits_reset(model, st, 1)[3]
    add_st2 = FibonacciChain.add_reference_qubits_reset(model, st, 2)[3]
    add_st3 = FibonacciChain.add_reference_qubits_reset(model, st, 3)[3]
    @test add_st1 ≈ [0.5, 0.5, 0.5, 0.0, 0.0, 0.0, 0.0, 0.5]
    @test add_st2 ≈ [0.5, 0.5, 0.0, 0.5, 0.0, 0.0, 0.5, 0.0]
    @test add_st3 ≈ [0.5, 0.0, 0.5, 0.5, 0.0, 0.5, 0.0, 0.0]

    model2 = AnyonModel(FibonacciAnyon(), N, pbc = true)
    add2_st1 = FibonacciChain.add_reference_qubits_reset(model2, add_st1, 1)[3]
    add2_st2 = FibonacciChain.add_reference_qubits_reset(model2, add_st2, 2)[3]
    add2_st3 = FibonacciChain.add_reference_qubits_reset(model2, add_st3, 3)[3]

    @test add2_st1[[1, 2, 3, 12]] == [0.5, 0.5, 0.5, 0.5]
    @test add2_st2[[1, 2, 4, 11]] == [0.5, 0.5, 0.5, 0.5]
    @test add2_st3[[1, 3, 4, 10]] == [0.5, 0.5, 0.5, 0.5]
end

@testset "add_reference_qubits_Ising" begin
    # Test for Ising basis
    N = 3
    st_ising = zeros(2^N);
    st_ising[1] = 1/√2;
    st_ising[end] = 1/√2; # set the GHZ state.
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :Z)
    add_st_ising1 = FibonacciChain.add_reference_qubits_reset(model, st_ising, 1)[3]
    add_st_ising2 = FibonacciChain.add_reference_qubits_reset(model, st_ising, 2)[3]
    add_st_ising3 = FibonacciChain.add_reference_qubits_reset(model, st_ising, 3)[3]
    @test add_st_ising1[[1, 13]] == [1/√2, 1/√2]
    @test add_st_ising2[[1, 11]] == [1/√2, 1/√2]
    @test add_st_ising3[[1, 10]] == [1/√2, 1/√2]

    st_ising = zeros(2^N);
    st_ising[1] = 1/√2;
    st_ising[end] = 1/√2; # set the last two qubits to be in the Bell state
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :X)
    add_st_ising1 = FibonacciChain.add_reference_qubits_reset(model, st_ising, 1)[3]
    add_st_ising2 = FibonacciChain.add_reference_qubits_reset(model, st_ising, 2)[3]
    add_st_ising3 = FibonacciChain.add_reference_qubits_reset(model, st_ising, 3)[3]
    @test add_st_ising1[[1, 4, 13, 16]] == 1/2*ones(4)
    @test add_st_ising2[[1, 6, 11, 16]] == 1/2*ones(4)
    @test add_st_ising3[[1, 7, 10, 16]] == 1/2*ones(4)
end

@testset "add_reference_qubits_Ising_copy" begin
    # Test for Ising basis
    N = 3
    st_ising = zeros(2^N);
    st_ising[1] = 1/√2;
    st_ising[end] = 1/√2; # set the GHZ state.
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :Z)
    add_st_ising1 = FibonacciChain.add_reference_qubits(model, st_ising, 1) # For copy way to entangle, the result is irrelevant to measurement outcome.
    add_st_ising2 = FibonacciChain.add_reference_qubits(model, st_ising, 2)
    add_st_ising3 = FibonacciChain.add_reference_qubits(model, st_ising, 3)
    @test add_st_ising1 == add_st_ising2 == add_st_ising3
    @test add_st_ising1[[1, 16]] ≈ [1/√2, 1/√2]

    st_ising = ones(2^N);
    st_ising /= norm(st_ising); # set to be plus state
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :X)
    add_st_ising1 = FibonacciChain.add_reference_qubits(model, st_ising, 1)
    add_st_ising2 = FibonacciChain.add_reference_qubits(model, st_ising, 2)
    add_st_ising3 = FibonacciChain.add_reference_qubits(model, st_ising, 3)
    @test add_st_ising1[[collect(1:4)..., collect(13:16)...]] ≈ 1/(2√2)*ones(8)
    @test add_st_ising2[[1, 2, 5, 6, 11, 12, 15, 16]] ≈ 1/(2√2)*ones(8)
    @test add_st_ising3[[collect(1:2:7)..., collect(10:2:16)...]] ≈ 1/(2√2)*ones(8)
end

@testset "reference_boundary_evolution" begin
    model = AnyonModel(FibonacciAnyon(), 4, pbc = true)
    τ = 1000.0
    st = zeros(length(anyon_basis(model)));
    st[1] = 1

    # First post_selection all zero
    add_st = FibonacciChain.add_reference_qubits(model, st, 1) # still all 00000
    config = MeasureConfig(τ = τ, t₂ = 1, mode = :sample)
    sample = BitVector(zeros(Int, length(2:2:4)))
    boundary_evo = reference_boundary_evolution(model, add_st, config, sample)
    output1, free_energy = boundary_evo.state, boundary_evo.free_energy
    @test length(output1) == 2*length(anyon_basis(model))
    @test free_energy ≈ 1.9248473002384139 atol = 1e-7

    model_Ising = AnyonModel(SpinHalf(), 4; model_type=:Ising, pbc = true, measure_operator = :X)
    st = zeros(length(anyon_basis(model_Ising)));
    st[1] = 1

    add_st = FibonacciChain.add_reference_qubits(model_Ising, st, 1)
    sample = BitVector(zeros(Int, length(1:4)))
    boundary_evo_Ising = reference_boundary_evolution(model_Ising, add_st, config, sample)
    output1, free_energy = boundary_evo_Ising.state, boundary_evo_Ising.free_energy
    @test output1[1:16] == 1/4 .* ones(16) # |0++++⟩
    @test free_energy ≈ 2.7725887222397816 atol = 1e-7 # log(16) = 4log(2)

    model_Ising = AnyonModel(SpinHalf(), 2; model_type=:Ising, pbc = true, measure_operator = :ZZ)
    st = zeros(length(anyon_basis(model_Ising)));
    st[1] = 1

    add_st = FibonacciChain.add_reference_qubits(model_Ising, st, 1)
    sample = BitVector(zeros(Int, length(1:2)))
    boundary_evo_Ising =
        reference_boundary_evolution(model_Ising, add_st, config, sample, layer_idx = 2) # Need to note here must be layer_idx=2 for ZZ measurement, otherwise always measure X
    output1, free_energy = boundary_evo_Ising.state, boundary_evo_Ising.free_energy
    @test output1 == add_st # |000⟩
end

@testset "reference_apply_measurement_layer" begin
    N = 6
    τ = 1000.0
    sign = false
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    k_old = 1
    st = zeros(18);
    st[1] = 1
    add_st = FibonacciChain.add_reference_qubits(model, st, 1)
    sample = BitVector(zeros(Int, length(2:2:N)))

    basis_F = anyon_basis(model)
    ext_basis = FibonacciChain.build_extended_basis(1, basis_F)

    measure_outcome = FibonacciChain._reference_apply_measurement_layer(
        model,
        τ,
        add_st,
        sample,
        1,
        extended_basis = ext_basis,
    )
    output1, free_energy = measure_outcome.state, measure_outcome.free_energy
    @test length(output1) == 2*length(basis_F)
    @test free_energy ≈ 2.8872709503576206
end

@testset "reference_stochastic_measurement_layer" begin
    N = 6
    τ = 1000.0
    sign = false
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :X)
    k_old = 1
    st = zeros(2^N);
    st[1] = 1
    add_st = FibonacciChain.add_reference_qubits(model, st, 1)

    basis_F = anyon_basis(model)
    ext_basis = FibonacciChain.build_extended_basis(1, basis_F)
    measure_outcome = FibonacciChain._reference_stochastic_measurement_layer(
        model,
        τ,
        add_st,
        MersenneTwister(100),
        1,
        extended_basis = ext_basis,
    )
    output1, sample_layer = measure_outcome.state, measure_outcome.sample
    @test length(output1) == 2*length(basis_F)
    @test sample_layer == [1, 1, 1, 0, 0, 1]
end


@testset "reference_bulk_evolution" begin
    N = 8
    τ = 1000.0
    sign = true
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    k_old = 1
    st = zeros(length(anyon_basis(model)));
    st[1] = 1
    add_st = FibonacciChain.add_reference_qubits_reset(model, st, 1)[3]
    sample = BitMatrix(zeros(Int, (4, length(2:2:N)))) # Four layer sample, 2 peroid evolution

    config = MeasureConfig(τ = τ, t₂ = 2, mode = :sample)
    mo = reference_bulk_evolution(model, add_st, config, sample)
    output1, samples, free_energy = mo.state, mo.samples, mo.free_energys
    @test samples == zeros(Int, (4, length(2:2:N)))

    config = MeasureConfig(τ = τ, t₂ = 2, rng = MersenneTwister(100), mode = :Born)
    mo_born = reference_bulk_evolution(model, add_st, config)
    output1, samples, free_energy = mo_born.state, mo_born.samples, mo_born.free_energys
    @test samples == [1 1 1 1; 0 1 0 1; 0 0 0 0; 0 0 1 0]
    @test free_energy ≈
          [2.617994480798357, 2.563763819200177, 1.415477184509482, 2.8031245965479576]
end

@testset "_reference_born_measure" begin
    model = AnyonModel(FibonacciAnyon(), 6)
    t = 10
    measure_config =
        MeasureConfig(τ = 1000.0, t₂ = t, rng = MersenneTwister(42), mode = :Born)
    state = zeros(length(anyon_basis(model)));
    state[1] = 1.0

    add_st = add_reference_qubits(model, state, 1)
    ext_basis = FibonacciChain.build_extended_basis(1, anyon_basis(model))
    mo = FibonacciChain._reference_born_measure(
        model,
        add_st,
        measure_config,
        extended_basis = ext_basis,
    )
    samples, free_energys = mo.samples, mo.free_energys
    @test size(samples) == (20, 3)
    @test free_energys[1] ≈ 1.9248473002384137 atol=1e-6
end

@testset "_reference_sample_measure" begin
    N = 6
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, measure_operator = :X)
    t = 10
    measure_config =
        MeasureConfig(τ = 1000.0, t₂ = t, rng = MersenneTwister(42), mode = :sample)
    state = zeros(length(anyon_basis(model)));
    state[1] = 1.0
    samples = BitMatrix(zeros(2t, N))
    add_st = add_reference_qubits(model, state, 1)

    ext_basis = FibonacciChain.build_extended_basis(1, anyon_basis(model))
    measure_outcome = FibonacciChain._reference_sample_measure(
        model,
        add_st,
        samples,
        measure_config,
        extended_basis = ext_basis,
    )
    @test measure_outcome.state[[1, 64]] ≈ 1/√2 .* ones(2)
    @test measure_outcome.free_energys[end] ≈ 5log(2) atol=1e-6
end

@testset "reference_rdm" begin
    N = 3
    st = ones(4)/2;
    site = 1

    # Add a ref qubit to site 1 with reset 0
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    add_site1 = FibonacciChain.add_reference_qubits_reset(model, st, site)[3]

    rdm = reference_rdm(model, [1], add_site1)
    @test rdm == [0.75 0.0; 0.0 0.25]

    # Trace the first ref qubit with the Ising model
    model_Ising = AnyonModel(SpinHalf(), 4; model_type=:Ising, pbc = true, measure_operator = :X)
    full_st = zeros(2^(N+1));
    inds = [1, 3, 5, 10]
    full_st[inds] .= 0.5
    @test anyon_rdm(model_Ising, [1], full_st) == rdm

    # Add another ref qubit to site 1 with reset 0, the 1st rdm should be the same as above, but the 2nd rdm should be |0><0|
    model = AnyonModel(FibonacciAnyon(), N, pbc = true)
    add_st2 = FibonacciChain.add_reference_qubits_reset(model, add_site1, site)[3]
    rdm2 = reference_rdm(model, [1], add_st2)
    rdm3 = reference_rdm(model, [2], add_st2)
    @test rdm ≈ rdm2
    @test rdm3 ≈ [1.0 0.0; 0.0 0.0]
    rdm4 = reference_rdm(model, [1, 2], add_st2)
    @test diag(rdm4) ≈ [0.75, 0.0, 0.25, 0.0]

    # add a ref qubit to a Bell state, the entanglement entropy should not change
    N=4
    model = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :Z)
    st = zeros(2^N);
    st[1] = 1;
    st[end] = 1;
    st ./= norm(st)
    @test ee(anyon_rdm(model, collect(1:div(N, 2)), st)) ≈ log(2)
    add_st = FibonacciChain.add_reference_qubits_reset(model, st, 1)[3]
    rdm = reference_rdm(model, collect(1:2), add_st, traceref = false)
    @test ee(rdm) ≈ log(2)
    # Only for GHZ state, the entanglement entropy is not changed after adding reference qubits, if is W state, Haar Random state, NO.
end

@testset "reference_rdm_IsingZ" begin
    N = 3
    st = ones(2^N);
    st /= norm(st)  # Normalize the state
    site = 1
    model_Ising = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :X)
    add_site1 = FibonacciChain.add_reference_qubits_reset(model_Ising, st, site)[3]

    # Trace out ref of bell pair, the rdm should be maximally mixed
    rdm = reference_rdm(model_Ising, [1], add_site1)
    @test rdm ≈ [0.5 0.0; 0.0 0.5]

    # Trace to get the system, the rdm should be pure Bell state in X basis
    rdm_system = reference_rdm(model_Ising, [2, 3], add_site1, traceref = false)
    @test rdm_system ≈ ones(4, 4)/4

    add_st2 = FibonacciChain.add_reference_qubits_reset(model_Ising, add_site1, site)[3]
    rdm2 = reference_rdm(model_Ising, [1], add_st2)
    rdm3 = reference_rdm(model_Ising, [2], add_st2)
    @test rdm ≈ rdm2
    @test rdm3 ≈ [1.0 0.0; 0.0 0.0]

    rdm4 = reference_rdm(model_Ising, [1, 2], add_st2)
    @test diag(rdm4) ≈ [0.4999999999999999, 0.0, 0.4999999999999999, 0.0]
end

@testset "reference_rdm_IsingX" begin
    N = 3
    st = zeros(2^N);
    st[1] = 1;
    st[end] = 1;
    st ./= norm(st)  # Bell state
    site = 1
    model_IsingX = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :X)
    add_site1 = FibonacciChain.add_reference_qubits_reset(model_IsingX, st, site)[3]

    # Trace out ref of bell pair, the rdm should be maximally mixed, no matter IsingX or IsingZ
    rdm = reference_rdm(model_IsingX, [1], add_site1)
    @test rdm ≈ [0.5 0.0; 0.0 0.5]

    # Trace to get the system, the rdm should be pure Bell state
    rdm_system = reference_rdm(model_IsingX, [2, 3], add_site1, traceref = false)
    @test rdm_system ≈ [0.5 0.0 0.0 0.5; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0; 0.5 0.0 0.0 0.5]

    # add_st2 = FibonacciChain.add_reference_qubits(model, add_site1, site, entangle_way = :reset)[3]
    # rdm2 = reference_rdm(model, [1], add_st2)
    # rdm3 = reference_rdm(model, [2], add_st2)
    # @test rdm ≈ rdm2 
    # @test rdm3 ≈ [0.5 0.5; 0.5 0.5]

    # rdm4 = reference_rdm(model, [1, 2], add_st2)
    # @test rdm4 ≈ [0.24999999999999994 0.24999999999999994 0.0 0.0; 0.24999999999999994 0.24999999999999994 0.0 0.0; 0.0 0.0 0.24999999999999994 0.24999999999999994; 0.0 0.0 0.24999999999999994 0.24999999999999994]
end

@testset "spatial_corr_matrix and reference rdm" begin
    # The spatial correlation should be the same after adding reference qubits
    N=6
    model_IsingZ = AnyonModel(SpinHalf(), N; model_type=:Ising, pbc = true, measure_operator = :Z)
    mes = zeros(length(anyon_basis(model_IsingZ)));
    mes[1] = 1/√2
    mes[end] = 1/√2
    sclis = [spatial_correlation(model_IsingZ, mes, i, j) for i = 1:N for j = 1:N if j!=i]
    @test sclis ≈ log(2) * ones(length(sclis))  # GHZ state

    add_mes = FibonacciChain.add_reference_qubits_reset(model_IsingZ, mes, 1)[3]

    add_mes2 = FibonacciChain.add_reference_qubits_reset(model_IsingZ, add_mes, 1)[3]
    ρ1=reference_rdm(model_IsingZ, [1], add_mes2)
    ρ2=reference_rdm(model_IsingZ, [2], add_mes2)
    ρ12=reference_rdm(model_IsingZ, [1, 2], add_mes2)
    I = ee(ρ1) + ee(ρ2) - ee(ρ12)
    # Two qubit each form a bell pair, while together is pure state
    @test I ≈ 0.0 atol=1e-12

    H=anyon_ham(model_IsingZ)
    energy, states = eigen(H)
    GS = states[:, 1]
    add_GS1 = add_reference_qubits(model_IsingZ, GS, 1)
    add_GS2 = add_reference_qubits(model_IsingZ, add_GS1, 1)
    ρ1=reference_rdm(model_IsingZ, [1], add_GS2)
    ρ2=reference_rdm(model_IsingZ, [2], add_GS2)
    ρ12=reference_rdm(model_IsingZ, [1, 2], add_GS2)
    I = ee(ρ1) + ee(ρ2) - ee(ρ12)
    @test I ≈ log(2) atol=1e-12

    model_Fibo = AnyonModel(FibonacciAnyon(), N, pbc = true)
    H_Fibo=anyon_ham(model_Fibo)
    energy_Fibo, states_Fibo = eigen(H_Fibo)
    GS_Fibo = states_Fibo[:, 1]
    add_GS1_Fibo = add_reference_qubits(model_Fibo, GS_Fibo, 1)
    add_GS2_Fibo = add_reference_qubits(model_Fibo, add_GS1_Fibo, 1)
    ρ1_Fibo=reference_rdm(model_Fibo, [1], add_GS2_Fibo)
    ρ2_Fibo=reference_rdm(model_Fibo, [2], add_GS2_Fibo)
    ρ12_Fibo=reference_rdm(model_Fibo, [1, 2], add_GS2_Fibo)
    I_Fibo = ee(ρ1_Fibo) + ee(ρ2_Fibo) - ee(ρ12_Fibo)
    @test I_Fibo ≈ 0.5895144857350505 atol=1e-12

    # Test for copy way to entangle reference qubits to GHZ state, in contrast, the reset way above give I = 0, so :reset maybe fail. ref to next testset
    add_mes_copy = add_reference_qubits(model_IsingZ, mes, 1)
    # Counting for system, need to add traceref = false, add a ref qubit of Z eigenst does not change the spatial correlation
    ρ = reference_rdm(model_IsingZ, collect(1:N), add_mes_copy, traceref = false)
    sclis_ref = [spatial_correlation(model_IsingZ, ρ, i, j) for i = 1:N for j = 1:N if j!=i]

    @test sclis_ref ≈ sclis

    plus_st = ones(length(anyon_basis(model_IsingZ)));
    minus_st = zeros(length(anyon_basis(model_IsingZ)));

    for i in eachindex(minus_st)
        num_1 = count_ones(anyon_basis(model_IsingZ)[i])
        if iseven(num_1)
            minus_st[i] = 1
        else
            minus_st[i] = -1
        end
    end

    mes = plus_st + minus_st
    mes /= norm(mes)
    sc = spatial_correlation(model_IsingZ, mes, 2, 4)

    add_mes_copy = FibonacciChain.add_reference_qubits(model_IsingZ, mes, 1)
    # Counting for system, need to add traceref = false, add a ref qubit of X eigenst seems change the spatial correlation
    ρ = reference_rdm(model_IsingZ, collect(1:N), add_mes_copy, traceref = false)
    sc_ref = spatial_correlation(model_IsingZ, ρ, 2, 4)
    @test sc_ref ≈ sc
end

@testset "Reference Qubit Correlations" begin
    # ==========================================================
    # Test 4: Reference qubit protocol preserves correlations
    # ==========================================================
    # Adding a reference qubit via :copy should not change the 
    # spatial correlations in the original system
    N_ref = 4
    model_ref = AnyonModel(SpinHalf(), N_ref; model_type=:Ising, pbc = true, measure_operator = :Z)
    test_state = zeros(2^N_ref)
    test_state[1] = 1/√2
    test_state[end] = 1/√2  # GHZ state

    # Correlation before adding reference qubit
    I_before = spatial_correlation(model_ref, test_state, 1, 2)

    # Add reference qubit via :copy
    state_with_ref = add_reference_qubits(model_ref, test_state, 1)
    ρ_system = reference_rdm(model_ref, collect(1:N_ref), state_with_ref, traceref = false)
    I_after = spatial_correlation(model_ref, ρ_system, 1, 2)

    @test I_before ≈ I_after atol=1e-10
    @test I_before ≈ log(2) atol=1e-10

    # ==========================================================
    # Test 5: Bell pair with reference - Temporal correlation
    # ==========================================================
    # When adding two reference qubits to a Bell state at the same site,
    # the two reference qubits form a Bell pair themselves
    # Mutual information I(ref1:ref2) = 2log(2)
    N_temp = 4
    model_temp = AnyonModel(SpinHalf(), N_temp; model_type=:Ising, pbc = true, measure_operator = :Z)
    bell_st = zeros(2^N_temp)
    bell_st[1] = 1/√2
    bell_st[end] = 1/√2  # GHZ state

    # Add first reference qubit at site 1
    st_ref1 = add_reference_qubits(model_temp, bell_st, 1)
    # Add second reference qubit at same site
    st_ref2 = add_reference_qubits(model_temp, st_ref1, 1)

    ρ1 = reference_rdm(model_temp, [1], st_ref2)
    ρ2 = reference_rdm(model_temp, [2], st_ref2)
    ρ12 = reference_rdm(model_temp, [1, 2], st_ref2)
    I_refs = ee(ρ1) + ee(ρ2) - ee(ρ12)

    @test I_refs ≈ log(2) atol=1e-10

    # ==========================================================
    # Test 6: Product state with reference - Zero temporal correlation  
    # ==========================================================
    # For a product state, reference qubits at the same site should
    # have zero mutual information (no temporal correlation)
    N_prod2 = 4
    model_prod2 = AnyonModel(SpinHalf(), N_prod2; model_type=:Ising, pbc = true, measure_operator = :X)
    prod_st = zeros(2^N_prod2)
    prod_st[1] = 1.0  # |0000⟩ in Z basis = product state in X basis

    # Add two reference qubits via :copy at site 1
    st_prod_ref1 = add_reference_qubits(model_prod2, prod_st, 1)
    st_prod_ref2 = add_reference_qubits(model_prod2, st_prod_ref1, 1)

    ρ1_prod = reference_rdm(model_prod2, [1], st_prod_ref2)
    ρ2_prod = reference_rdm(model_prod2, [2], st_prod_ref2)
    ρ12_prod = reference_rdm(model_prod2, [1, 2], st_prod_ref2)
    I_refs_prod = ee(ρ1_prod) + ee(ρ2_prod) - ee(ρ12_prod)

    # The second reference should be in |0⟩ state (pure), so I = 0
    @test abs(I_refs_prod) < 1e-10

    # ==========================================================
    # Test 8: Maximally mixed state - Zero correlations  
    # ==========================================================
    # A maximally mixed state has I(i:j) = 0 for all pairs
    N_mix = 12
    model_mix = AnyonModel(SpinHalf(), N_mix; model_type=:Ising, pbc = true, measure_operator = :Z)
    # Create maximally mixed pure state approximation via density matrix
    # We test that a random superposition has bounded correlations
    Random.seed!(42)
    mixed_approx = randn(ComplexF64, 2^N_mix)
    mixed_approx /= norm(mixed_approx)

    # For a Haar-random state, the expected correlation is small but not exactly 0
    # Test that the calculation completes without error
    I_rand = spatial_correlation(model_mix, mixed_approx, 1, 2)
    @test I_rand ≈ 0.001089674525010187 atol=1e-2
end

function compute_post_selection_Ising(
    L::Int64,
    τ::Float64,
    t::Int64 = 5L,
    δt::Int = 2;
    sign::Bool = false,
)
    model = AnyonModel(SpinHalf(), L; model_type=:Ising, pbc = true, measure_operator = :X)
    sample = sign ? BitMatrix(ones(Int, 2t, L)) : BitMatrix(zeros(Int, 2t, L))

    initial_state = ones(length(anyon_basis(model)))
    initial_state /= norm(initial_state) # initial state is all |++++⟩ state

    # Here should use τ to evolve at time slice inserting reference qubit, instead of τ_eff
    config = MeasureConfig(τ = τ, t₂ = t, mode = :sample, enable_τ_eff = false)
    mo = bulk_evolution(model, initial_state, config, sample)

    ref_sample =
        sign ? BitMatrix(ones(Int, 2*(t+δt+t), L)) : BitMatrix(zeros(Int, 2*(t+δt+t), L))

    if δt == 0
        ref_config = MeasureConfig(τ = τ, t₂ = t, t₁ = t, mode = :sample, x₂ = L÷2+1) # It doesn't need config set here, it will be overwrite in reference_evolution  # seems need to
    else
        ref_config =
            MeasureConfig(τ = τ, t₂ = t+δt, t₁ = t, mode = :sample, x₂ = L÷2+1, x₁ = L÷2+1)
    end

    ref_mo = reference_evolution(model, mo.state, ref_config, ref_sample) # to compute temporal correlation, add ref qubit at site L/2+1

    return ref_mo.state
end

function compute_Born_Ising(
    L::Int64,
    τ::Float64,
    t::Int64 = 5L,
    δt::Int = 2;
    sign::Bool = false,
)
    model = AnyonModel(SpinHalf(), L; model_type=:Ising, pbc = true, measure_operator = :X)
    sample = sign ? BitMatrix(ones(Int, 2t, L)) : BitMatrix(zeros(Int, 2t, L))

    initial_state = ones(length(anyon_basis(model)))
    initial_state /= norm(initial_state) # initial state is all |++++⟩ state

    config = MeasureConfig(τ = τ, t₂ = t, mode = :sample, enable_τ_eff = false)
    mo = bulk_evolution(model, initial_state, config, sample)

    ref_sample =
        sign ? BitMatrix(ones(Int, 2*(t+δt+t), L)) : BitMatrix(zeros(Int, 2*(t+δt+t), L))

    if δt == 0
        ref_config = MeasureConfig(
            τ = τ,
            t₂ = t,
            t₁ = t,
            rng = MersenneTwister(100),
            mode = :Born,
            x₂ = L÷2+1,
        )
    else
        ref_config = MeasureConfig(
            τ = τ,
            t₂ = t+δt,
            t₁ = t,
            rng = MersenneTwister(100),
            mode = :Born,
            x₂ = L÷2+1,
            x₁ = L÷2+1,
        )
    end

    ref_mo = reference_evolution(model, mo.state, ref_config, ref_sample)
    sample_layer, sample_free_energy = ref_mo.samples, ref_mo.free_energys  # to compute temporal correlation, add ref qubit at site L/2+1

    return ref_mo.state, sample_layer, sample_free_energy
end

@testset "reference_evolution" begin
    L = 8
    γ = 1/√2
    τ = atanh(γ)
    t = 5L
    t_star = log(1+√2)/π
    model = AnyonModel(SpinHalf(), L; model_type=:Ising, pbc = true, measure_operator = :X)
    ref2st = compute_post_selection_Ising(L, τ, t, 0, sign = true)
    spatial_corr, _ = ref_correlation(model, ref2st, spatial = true)
    ref2st = compute_post_selection_Ising(L, τ, t, round(Int, t_star*L), sign = true)
    _, temporal_corr1 = ref_correlation(model, ref2st, temporal = true)
    ref2st = compute_post_selection_Ising(L, τ, t, round(Int, t_star*L)+1, sign = true)
    _, temporal_corr2 = ref_correlation(model, ref2st, temporal = true)
    @test temporal_corr1/spatial_corr ≈ 1.0264131502558 atol = 1e-10
    @test temporal_corr2/spatial_corr ≈ 0.9204522939558988 atol = 1e-10 # such value must lies between 1 and 0.9, because this is the theoretical spacetime symmetric point.

    ref2st, sample_layer, sample_free_energy = compute_Born_Ising(L, τ, t, 0, sign = true)
    spatial_corr, _ = ref_correlation(model, ref2st, spatial = true)
    ref2st, sample_layer, sample_free_energy = compute_Born_Ising(L, τ, t, 4, sign = true)
    _, temporal_corr = ref_correlation(model, ref2st, temporal = true)
    @test temporal_corr/spatial_corr ≈ 0.032083643572095644 atol = 1e-10
end

@testset "Staggered SSB reference entropy" begin
    include(joinpath(@__DIR__, "../exm/Bulk_measure/staggered/staggered_ssb.jl"))
    model = AnyonModel(FibonacciAnyon(), 4; pbc = true)
    dimension = length(anyon_basis(model))
    initial_state = zeros(dimension)
    initial_state[1] = 1
    ϕ = (1 + √5) / 2
    P₁ = (topological_charge_operator(model) + inv(ϕ) * I) / (ϕ + inv(ϕ))
    initial_joint = vcat(P₁ * initial_state, (I - P₁) * initial_state)
    λ_even, λ_odd = 0.7, 0.2

    for sign in (true, false)
        result = simulate_staggered_ssb(4, λ_even, λ_odd, 3; mode = :sample, sign, return_state = true)
        generator_even = sum(FibonacciChain.measure_matrix(model, 1000.0, i, sign) for i in 2:2:4)
        generator_odd = sum(FibonacciChain.measure_matrix(model, 1000.0, i, sign) for i in 1:2:4)
        period = exp(-λ_even * generator_even) * exp(-λ_odd * generator_odd)
        expected = kron(Matrix{Float64}(I, 2, 2), period^3) * initial_joint
        expected ./= norm(expected)
        @test result.state ≈ expected atol = 1e-12
        @test result.samples == fill(sign, 6, 2)
        @test result.measurement_sites_even == [2, 4]
        @test result.measurement_sites_odd == [1, 3]
        @test result.sector_probabilities[1, :] ≈ [norm(P₁ * initial_state)^2, norm((I - P₁) * initial_state)^2]
        even_only = simulate_staggered_ssb(4, λ_even, 0.0, 3; mode = :sample, sign, return_state = true)
        expected_even = kron(Matrix{Float64}(I, 2, 2), exp(-3λ_even * generator_even)) * initial_joint
        expected_even ./= norm(expected_even)
        @test even_only.state ≈ expected_even atol = 1e-12
    end

    born = simulate_staggered_ssb(4, λ_even, λ_odd, 8; seed = 123, return_state = true)
    replay = simulate_staggered_ssb(4, λ_even, λ_odd, 8; mode = :sample,
        samples = born.samples, compute_final_observables = false, return_state = true)
    @test born.state ≈ replay.state atol = 1e-12
    @test born.reference_entropy ≈ replay.reference_entropy atol = 1e-12
    @test !hasproperty(replay, :final_subsystem_entropy)
    @test hasproperty(born, :final_subsystem_entropy)
    state = initial_joint / norm(initial_joint)
    configs = map((λ_odd, λ_even)) do λ
        MeasureConfig(τ = λ, mode = :sample, t₂ = born.t, enable_τ_eff = false)
    end
    for layer in axes(born.samples, 1)
        outcome = reference_boundary_evolution(model, state, configs[mod1(layer, 2)],
            .!born.samples[layer, :]; layer_idx = layer+1)
        state = outcome.state
        @test born.sample_free_energy[layer] ≈ outcome.free_energy atol = 1e-7
        if iseven(layer)
            time = layer ÷ 2 + 1
            ρ = reference_rdm(model, [1], state)
            ρ ./= tr(ρ)
            @test born.sector_probabilities[time, :] ≈ diag(ρ) atol = 1e-12
            @test born.reference_entropy[time] ≈ ee(ρ) atol = 1e-12
        end
    end
    @test born.times == collect(0:8)
    @test size(born.samples) == (16, 2)
    @test length(born.sample_free_energy) == 16
    @test all(abs.(sum(born.sector_probabilities; dims = 2) .- 1) .< 1e-12)
    zero_strength = simulate_staggered_ssb(4, 0.0, 0.0, 5; seed = 2)
    @test zero_strength.reference_entropy ≈ fill(first(zero_strength.reference_entropy), 6) atol = 1e-12
    @test born.layer_order == "odd_then_even"
    projective = simulate_staggered_ssb(4, Inf, 0.0, 4; mode = :sample, return_state = true)
    generator = [FibonacciChain.measure_matrix(model, 1000.0, i, true) for i in 2:2:4]
    expected = initial_joint
    for P in generator
        expected = kron(Matrix{Float64}(I, 2, 2), I - P) * expected
    end
    expected ./= norm(expected)
    @test projective.state ≈ expected atol = 1e-12
    @test projective.reference_entropy[2:end] ≈ fill(projective.reference_entropy[2], 4) atol = 1e-12
    @test projective.γ_even == 1 && projective.γ_odd == 0
    mixed = simulate_staggered_ssb(4, Inf, atanh(0.8), 8; seed = 123, return_state = true)
    mixed_replay = simulate_staggered_ssb(4, Inf, atanh(0.8), 8; mode = :sample,
        samples = mixed.samples, return_state = true)
    @test mixed.state ≈ mixed_replay.state atol = 1e-12
    @test all(isfinite, mixed.reference_entropy)
    roundoff = simulate_staggered_ssb(12, Inf, atanh(0.8), 48; seed = 316)
    @test minimum(roundoff.reference_entropy) >= -1e-14
    @test maximum(abs.(sum(roundoff.sector_probabilities; dims = 2) .- 1)) < 1e-14
    @test_throws ArgumentError simulate_staggered_ssb(5, λ_even, λ_odd, 8)
    @test_throws ArgumentError simulate_staggered_ssb(4, λ_even, -0.1, 8)
end

@testset "Staggered two-reference correlations" begin
    L, λ_even, λ_odd = 4, 0.7, 0.2
    warmup, separation, final_periods, seed = 2, 1, 2, 23
    born = staggered_reference_sample(L, λ_even, λ_odd, separation, seed; warmup, final_periods)
    replay = staggered_reference_sample(L, λ_even, λ_odd, separation, seed;
        warmup, final_periods, record = born)
    @test born.state ≈ replay.state atol = 1e-12
    @test born.correlation ≈ replay.correlation atol = 1e-12
    @test born.samples == replay.samples
    @test size(born.samples) == (2(warmup + separation + final_periods), L÷2)
    @test (born.x1, born.x2) == (L÷2+1, L÷2+1)
    warmup_data = staggered_reference_warmup(L, λ_even, λ_odd, warmup, seed)
    shared = staggered_reference_sample(L, λ_even, λ_odd, separation, seed;
        warmup, final_periods, warmup_data)
    @test shared.state == born.state
    @test shared.samples == born.samples
    @test shared.sample_free_energy == born.sample_free_energy

    model = AnyonModel(FibonacciAnyon(), L; pbc = true)
    state = zeros(length(anyon_basis(model)))
    state[1] = 1
    total = warmup + separation + final_periods
    for time in 0:total
        time == warmup && (state = add_reference_qubits(model, state, L÷2+1))
        time == warmup + separation && (state = add_reference_qubits(model, state, L÷2+1))
        time == total && break
        for layer in 1:2
            index = 2time + layer
            strength = layer == 1 ? λ_odd : λ_even
            config = MeasureConfig(τ = strength, mode = :sample, t₂ = total, enable_τ_eff = false)
            outcome = reference_boundary_evolution(model, state, config,
                .!born.samples[index, :]; layer_idx = layer == 1 ? 2 : 1)
            state = outcome.state
        end
    end
    @test born.state ≈ state atol = 1e-12
    s1, s2, s12 = [ee(reference_rdm(model, refs, state)) for refs in ([1], [2], [1, 2])]
    @test born.correlation ≈ s1 + s2 - s12 atol = 1e-12
    @test born.reference_entropies ≈ [s1, s2, s12] atol = 1e-12

    basis = anyon_basis(model)
    ψ = randn(MersenneTwister(17), ComplexF64, length(basis), 2)
    bits = [Bool(path[L-1]) for path in basis]
    pair = _copy_reference_bit(ψ, bits)
    @test vec(pair) == add_reference_qubits(model, vec(ψ), 2)
    expected = [ee(reference_rdm(model, refs, vec(pair))) for refs in ([1], [2], [1, 2])]
    @test collect(_reference_pair_entropies(pair)) ≈ expected atol = 1e-12

    spatial = staggered_reference_sample(L, λ_even, λ_odd, 0, seed; warmup, final_periods)
    @test (spatial.x1, spatial.x2) == (1, L÷2+1)
    @test spatial.correlation >= -1e-12
end

@testset "Staggered cached measurement maps" begin
    L = 6
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)
    basis = anyon_basis(model)
    cache = StaggeredGateCache(L)
    states = randn(MersenneTwister(7), length(basis), 5)
    actual, expected = similar(states), similar(states)
    for site in 1:L, strength in (0.0, 0.7, 1000.0), sign in (false, true)
        gate = _staggered_gate_map(cache, basis, model, site, strength, sign)
        FibonacciChain._measuremap_frame_impl!(expected, basis, model, strength, states, site, sign)
        @test _apply_staggered_gate!(actual, states, gate) == expected
        @test _staggered_gate_map(cache, basis, model, site, strength, sign) === gate
    end
    @test_throws ArgumentError simulate_staggered_ssb(8, 0.7, 0.2, 1; gate_cache = cache)
end

@testset "Staggered modulation by three" begin
    L, t = 6, 3
    λ_layers = (0.0, 0.31, 0.78)
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)
    dimension = length(anyon_basis(model))
    initial = simulate_staggered_ssb(L, λ_layers, 0;
        return_state = true, compute_final_observables = false)
    blocks = reshape(initial.state, :, 2)
    states_by_period = Vector{Float64}[]
    observer = (step, state) -> push!(states_by_period, copy(state))
    born = simulate_staggered_ssb(L, λ_layers, t;
        seed = 33, return_state = true, period_observer = observer)
    @test length(states_by_period) == t+1 && states_by_period[1] == initial.state
    @test born.measurement_sites_by_layer == ([1, 4], [2, 5], [3, 6])
    @test born.λ_layers == λ_layers && born.γ_layers == tanh.(λ_layers)
    @test born.times == collect(0:t) && size(born.samples) == (3t, L÷3)
    replay = simulate_staggered_ssb(L, λ_layers, t; mode = :sample,
        samples = born.samples, return_state = true, compute_final_observables = false)
    @test born.state ≈ replay.state atol = 1e-12
    @test born.reference_entropy ≈ replay.reference_entropy atol = 1e-12

    function period_matrix(record)
        product = Matrix{Float64}(I, dimension, dimension)
        for layer in 1:3, (column, site) in enumerate(layer:3:L)
            kraus = FibonacciChain.measure_matrix(model, λ_layers[layer], site, !record[layer, column])
            product = kraus * product
        end
        return product
    end

    record = born.samples[1:3, :]
    T = translation_matrix(model)
    fixed = period_matrix(trues(3, L÷3))
    @test T^3 * fixed ≈ fixed * T^3 atol = 1e-12
    @test norm(T * fixed - fixed * T) > 1e-4
    @test T^3 * period_matrix(record) * T'^3 ≈ period_matrix(circshift(record, (0, 1))) atol = 1e-12

    seed = 53
    frame = Matrix(qr(randn(MersenneTwister(seed), dimension, 4)).Q)[:, 1:4]
    spectrum = staggered_lyapunov_spectrum(born; n_states = 4, seed)
    for step in 1:t
        product = period_matrix(born.samples[3(step-1)+1:3step, :])
        blocks = product * blocks
        w = vec(sum(abs2, blocks; dims = 1))
        @test states_by_period[step+1] ≈ vec(blocks) ./ norm(blocks) atol = 1e-12
        @test born.sector_probabilities[step+1, :] ≈ w ./ sum(w) atol = 1e-12
        factor = qr(product * frame)
        @test spectrum.local_log_stretches[:, step] ≈ log.(abs.(diag(factor.R))) atol = 1e-12
        frame = Matrix(factor.Q)[:, 1:4]
    end
    @test born.state ≈ vec(blocks) ./ norm(blocks) atol = 1e-12

    for (sector, y) in ((:trivial, (1+sqrt(5.0))/2), (:tau, (1-sqrt(5.0))/2))
        trajectory, sector_spectrum = simulate_staggered_sector_lyapunov(
            L, λ_layers, t; sector, n_states = 3, trajectory_seed = 55)
        @test size(trajectory.samples) == (3t, L÷3)
        @test trajectory.y_expectation_values ≈ fill(y, t) atol = 1e-12
        @test maximum(sector_spectrum.sector_leakage) < 1e-12
    end
    odd = simulate_staggered_ssb(9, (Inf, 0.4, 0.2), 2; seed = 33)
    @test all(isfinite, odd.reference_entropy)
    @test size(odd.occupation_correlation_tau) == (9, 9)
    @test_throws ArgumentError simulate_staggered_ssb(8, λ_layers, t)
    @test_throws DimensionMismatch simulate_staggered_ssb(L, λ_layers, t;
        mode = :sample, samples = falses(2t, L÷2))
end

@testset "Staggered projected occupation correlations" begin
    model = AnyonModel(FibonacciAnyon(), 4; pbc = true)
    basis = anyon_basis(model)
    dimension = length(basis)
    Y = topological_charge_operator(model)
    ϕ = (1 + √5) / 2
    P₁ = (Y + inv(ϕ) * I) / (ϕ + inv(ϕ))
    Pτ = I - P₁
    sites = [4, 1, 3]
    occupations = [Diagonal([Float64(path[5-site]) for path in basis]) for site in sites]
    rng = MersenneTwister(723)

    for reference_dimension in (1, 2), sector in (:tau, :one)
        state = randn(rng, ComplexF64, dimension * reference_dimension)
        branches = reshape(state, dimension, reference_dimension)
        density_matrix = branches * branches' / sum(abs2, state)
        operators = [sector == :tau ? Pτ * n * P₁ : P₁ * n * Pτ for n in occupations]
        expected = [tr(density_matrix * Oᵢ * Oⱼ') for Oᵢ in operators, Oⱼ in operators]
        result = staggered_projected_occupation_correlation(4, state; sites, sector, Y)
        @test result.correlation ≈ expected atol = 1e-12
        @test result.weight_tau ≈ real(tr(density_matrix * Pτ)) atol = 1e-12
        @test result.sites == sites && result.sector == sector
        @test result.correlation ≈ result.correlation' atol = 1e-12
        @test minimum(eigvals(Hermitian(result.correlation))) >= -1e-12
        scaled = staggered_projected_occupation_correlation(4, (2 + im) * state; sites, sector, Y)
        @test scaled.correlation ≈ result.correlation atol = 1e-12
        if reference_dimension == 2
            rotation = Matrix(qr(randn(rng, ComplexF64, 2, 2)).Q)
            rotated = staggered_projected_occupation_correlation(4, vec(branches * rotation); sites, sector, Y)
            @test rotated.correlation ≈ result.correlation atol = 1e-12
        end
    end

    trajectory = simulate_staggered_ssb(4, Inf, atanh(0.9), 3; seed = 123, return_state = true)
    result = staggered_projected_occupation_correlation(trajectory; sites)
    branches = reshape(trajectory.state, dimension, 2)
    physical = staggered_projected_occupation_correlation(4, vec(sum(branches; dims = 2)); sites)
    @test result.correlation ≈ physical.correlation atol = 1e-12
    @test result.weight_tau ≈ trajectory.sector_probabilities[end, 2] atol = 1e-12
    @test_throws ArgumentError staggered_projected_occupation_correlation(4, zeros(dimension))
    @test_throws ArgumentError staggered_projected_occupation_correlation(trajectory; sites = [1, 1])
    @test_throws ArgumentError staggered_projected_occupation_correlation(trajectory; sector = :all)
    @test_throws DimensionMismatch staggered_projected_occupation_correlation(4, ones(dimension + 1))
end

@testset "Staggered Lyapunov QR estimates" begin
    L = 4
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)
    dimension = length(anyon_basis(model))
    record = BitMatrix(rand(MersenneTwister(44), Bool, 6, L÷2))
    λ_even, λ_odd = 0.7, 0.2
    seed = 19
    result = staggered_lyapunov_spectrum(L, λ_even, λ_odd, record; n_states = dimension, seed)

    # Dense whole-period QR checks the order, record convention, normalization
    # and accumulated stretches independently of the local-factor stabilization.
    frame = Matrix(qr(randn(MersenneTwister(seed), dimension, dimension)).Q)
    expected = zeros(dimension, 3)
    for step in 1:3
        for (layer, λ) in enumerate((λ_odd, λ_even))
            sites = layer == 1 ? (1:2:L) : (2:2:L)
            for (column, site) in enumerate(sites)
                suppressed = FibonacciChain.measure_matrix(model, 1000.0, site, record[2(step-1)+layer, column])
                frame = exp(-λ * suppressed) * frame / sqrt(1 + exp(-2λ))
            end
        end
        factor = qr(frame)
        expected[:, step] = log.(abs.(diag(factor.R)))
        frame = Matrix(factor.Q)
    end
    @test result.local_log_stretches ≈ expected atol = 1e-12
    @test result.lyapunov_exponents ≈ cumsum(expected; dims = 2) ./ reshape(1:3, 1, :) atol = 1e-12
    @test result.final_frame' * result.final_frame ≈ I atol = 1e-12
    @test result.numerical_rank == fill(dimension, 3)
    @test result.free_energy_spectrum == -result.lyapunov_exponents

    # Multiple QR blocks within a period must preserve the ordered stretches.
    finite_record = BitMatrix(rand(MersenneTwister(85), Bool, 40, 3))
    for sector in (:all, :trivial, :tau)
        kwargs = (; sector, n_states = 4, seed)
        dense_qr = staggered_lyapunov_spectrum(6, 1.8, 1.1, finite_record;
            kwargs..., qr_block_strength = 0)
        block_qr = staggered_lyapunov_spectrum(6, 1.8, 1.1, finite_record; kwargs...)
        @test block_qr.local_log_stretches ≈ dense_qr.local_log_stretches atol = 1e-10
        @test block_qr.lyapunov_exponents ≈ dense_qr.lyapunov_exponents atol = 1e-11
        @test block_qr.final_frame' * block_qr.final_frame ≈ I atol = 1e-12
    end

    # A period can be numerically singular although every finite Kraus map is
    # invertible. λ=100 also exercises the native projective sentinel boundary.
    suppressed_rank = sum(rank(FibonacciChain.measure_matrix(model, 1000.0, site, true)) for site in 1:L)
    for λ in (0.0, 8.0, 100.0)
        finite = staggered_lyapunov_spectrum(L, λ, λ, trues(4, L÷2); n_states = dimension)
        logdet = -λ * suppressed_rank - L * dimension * log1p(exp(-2λ)) / 2
        @test all(isfinite, finite.lyapunov_exponents)
        @test finite.numerical_rank == fill(dimension, 2)
        @test vec(sum(finite.local_log_stretches; dims = 1)) ≈ fill(logdet, 2) atol = 1e-10
    end

    for sign in (true, false)
        samples = BitMatrix(fill(sign, 12, L÷2))
        transfer = Matrix{Float64}(I, dimension, dimension)
        for site in 2:2:L
            transfer = FibonacciChain.measure_matrix(model, 1000.0, site, !sign) * transfer
        end
        retained = rank(transfer)
        projected = staggered_lyapunov_spectrum(L, Inf, 0.0, samples; n_states = dimension)
        @test projected.method == "running_QR_per_projective_layer_and_finite_substep"
        initial_frame = Matrix(qr(randn(MersenneTwister(0), dimension, dimension)).Q)
        first_qr = qr(transfer * initial_frame[:, 1:retained])
        @test projected.local_log_stretches[1:retained, 1] ≈
            log.(abs.(diag(first_qr.R))) .- L * log(2) / 4 atol = 1e-12
        @test projected.numerical_rank == fill(retained, 6)
        @test all(isfinite, projected.lyapunov_exponents[1:retained, :])
        @test all(==(-Inf), projected.lyapunov_exponents[retained+1:end, :])
        @test !any(isnan, projected.local_log_stretches)
        @test projected.local_log_stretches[1:retained, 2:end] ≈ fill(-L * log(2) / 4, retained, 5) atol = 1e-12
        @test transfer * projected.final_frame ≈ projected.final_frame atol = 1e-12
        other_tolerance = staggered_lyapunov_spectrum(
            L, Inf, 0.0, samples; n_states = dimension, rank_rtol = 10eps(Float64),
        )
        @test other_tolerance.numerical_rank == projected.numerical_rank
    end

    impossible_record = trues(6, L÷2)
    impossible_record[4, :] .= false
    zero_product = staggered_lyapunov_spectrum(L, Inf, 0.0, impossible_record; n_states = dimension)
    @test zero_product.numerical_rank == [3, 0, 0]
    @test all(==(-Inf), zero_product.lyapunov_exponents[:, 2:end])
    @test size(zero_product.final_frame) == (dimension, 0)

    # Check sector log-volumes against the determinant of the restricted map.
    ϕ = (1 + √5) / 2
    charges = eigen(Symmetric(topological_charge_operator(model)))
    for sector in (:trivial, :tau)
        y = sector == :trivial ? ϕ : -inv(ϕ)
        U = charges.vectors[:, abs.(charges.values .- y) .< 1e-10]
        transfer = Matrix{Float64}(I, dimension, dimension)
        for (layer, λ) in enumerate((λ_odd, λ_even))
            for (column, site) in enumerate(layer == 1 ? (1:2:L) : (2:2:L))
                transfer = FibonacciChain.measure_matrix(model, λ, site, !record[layer, column]) * transfer
            end
        end
        restricted = staggered_lyapunov_spectrum(
            L, λ_even, λ_odd, record[1:2, :]; n_states = size(U, 2), sector,
        )
        @test sum(restricted.local_log_stretches) ≈ logabsdet(U' * transfer * U)[1] atol = 1e-12
        @test maximum(restricted.sector_leakage) < 1e-12
        @test restricted.final_frame' * restricted.final_frame ≈ I atol = 1e-12
    end

    trajectory = simulate_staggered_ssb(L, Inf, atanh(0.9), 8; seed = 123)
    replay = staggered_lyapunov_spectrum(trajectory; n_states = dimension)
    @test !any(isnan, replay.lyapunov_exponents)
    @test all(diff(replay.numerical_rank) .<= 0)
    @test replay.numerical_rank[end] == size(replay.final_frame, 2)
    # QR between commuting projectors amplifies nullspace roundoff in these
    # records. The complete even layer has exact rank Lucas(number of τ outcomes).
    lucas = [2, 1, 3, 4, 7, 11, 18]
    for seed in (327, 1163)
        trajectory = simulate_staggered_ssb(12, Inf, atanh(0.9), 48; seed)
        spectrum = staggered_lyapunov_spectrum(trajectory; n_states = 5, seed = 10_000_000 + seed)
        τ_counts = vec(sum(trajectory.samples[2:2:end, :]; dims = 2))
        capacity = accumulate(min, lucas[τ_counts .+ 1])
        @test all(spectrum.numerical_rank .<= min.(5, capacity))
        @test !any(isnan, spectrum.lyapunov_exponents)
        model12 = AnyonModel(FibonacciAnyon(), 12; pbc = true)
        basis12 = anyon_basis(model12)
        for (column, site) in enumerate(2:2:12)
            projected_frame = similar(spectrum.final_frame)
            FibonacciChain._measuremap_frame_impl!(
                projected_frame, basis12, model12, 1000.0, spectrum.final_frame,
                site, !trajectory.samples[end, column],
            )
            @test projected_frame ≈ spectrum.final_frame atol = 1e-12
        end
    end
    empty = staggered_lyapunov_spectrum(L, Inf, 0.0, falses(0, L÷2); n_states = dimension)
    @test size(empty.lyapunov_exponents) == (dimension, 0)
    @test isempty(empty.numerical_rank)
    for invalid in (-0.1, -Inf, NaN)
        @test_throws ArgumentError staggered_lyapunov_spectrum(L, invalid, 0.0, record)
    end
    @test_throws ArgumentError staggered_lyapunov_spectrum(L, 0.0, 0.0, record; rank_rtol = 0)
    @test_throws ArgumentError staggered_lyapunov_spectrum(L, 0.0, 0.0, record; n_states = dimension + 1)
    @test_throws DimensionMismatch staggered_lyapunov_spectrum(L, 0.0, 0.0, falses(2, 1))
    @test_throws ArgumentError staggered_lyapunov_spectrum(L, 0.0, 0.0, falses(3, L÷2))
end

@testset "Staggered sector-resolved Born spectra" begin
    L = 4
    λ_even, λ_odd = 0.7, 0.2
    model = AnyonModel(FibonacciAnyon(), L; pbc = true)
    dimension = length(anyon_basis(model))
    Y = topological_charge_operator(model)
    charges = eigen(Symmetric(Y))
    all_tau = zeros(dimension)
    all_tau[1] = 1
    ϕ = (1 + √5) / 2

    for sector in (:trivial, :tau)
        y = sector == :trivial ? ϕ : -inv(ϕ)
        y_other = sector == :trivial ? -inv(ϕ) : ϕ
        initial = (Y * all_tau .- y_other .* all_tau) ./ (y - y_other)
        initial ./= norm(initial)
        U = charges.vectors[:, abs.(charges.values .- y) .< 1e-10]
        trajectory, spectrum = simulate_staggered_sector_lyapunov(
            L, λ_even, λ_odd, 3;
            sector, n_states = size(U, 2), trajectory_seed = 123, seed = 19,
        )

        @test real(dot(initial, Y * initial)) ≈ y atol = 1e-12
        @test trajectory.sector == sector
        @test trajectory.y_eigenvalue == y
        @test size(trajectory.samples) == (6, L÷2)
        @test length(trajectory.sample_free_energy) == 6
        @test maximum(abs.(trajectory.y_expectation_values .- y)) < 1e-12
        @test real(dot(trajectory.state, Y * trajectory.state)) ≈ y atol = 1e-12
        @test spectrum.sector == sector
        @test spectrum.sector_dimension == size(U, 2)
        @test size(spectrum.lyapunov_exponents) == (size(U, 2), 3)
        @test all(isfinite, spectrum.lyapunov_exponents)
        @test maximum(spectrum.sector_leakage) < 1e-12
        @test norm(Y * spectrum.final_frame - y * spectrum.final_frame) < 1e-12

        expected = copy(initial)
        for step in 1:3, layer in 1:2
            λ = layer == 1 ? λ_odd : λ_even
            sites = layer == 1 ? (1:2:L) : (2:2:L)
            for (column, site) in enumerate(sites)
                suppressed = FibonacciChain.measure_matrix(
                    model, 1000.0, site, trajectory.samples[2(step-1)+layer, column],
                )
                expected = exp(-λ * suppressed) * expected / sqrt(1 + exp(-2λ))
            end
        end
        expected ./= norm(expected)
        @test trajectory.state ≈ expected atol = 1e-12
    end

    @test_throws ArgumentError simulate_staggered_sector_lyapunov(L, λ_even, λ_odd, 0)
    @test_throws ArgumentError simulate_staggered_sector_lyapunov(
        L, λ_even, λ_odd, 1; sector = :all,
    )
end

@testset "Shared temporal reference paths and Fibonacci bipartition ranks" begin
    for (L, strengths) in ((8,(0.3,0.8)), (9,(0.1,0.0,0.65)))
        cache = StaggeredGateCache(L)
        times = [1,2,5]
        _staggered_reference_series(L, strengths, times, 41; warmup=2, final_periods=3,
            gate_cache=cache) do result
            single = staggered_reference_sample(L, strengths, result.separation, 41;
                warmup=2, final_periods=3)
            @test single.samples == result.samples
            @test single.state == result.state
            @test single.sample_free_energy == result.sample_free_energy
            @test single.correlation == result.correlation
        end
        model = AnyonModel(FibonacciAnyon(),L;pbc=true)
        basis = anyon_basis(model)
        blocks = randn(MersenneTwister(32),length(basis),2)
        weights = vec(sum(abs2,blocks;dims=1))
        profile = _staggered_entropies!(zeros(L-1,2),basis,blocks,weights,L)
        for r in 1:2
            @test profile[:,r] ≈ anyon_eelis(model,normalize(blocks[:,r])) atol=1e-12
        end
    end
end

@testset "Staggered scan reuses private pair buffers across separations" begin
    include(joinpath(@__DIR__, "../exm/Bulk_measure/staggered/staggered_corr_calculate.jl"))
    mktempdir() do dir
        # A zero-strength layer skips all swaps. With L/2 odd the final
        # pair alternates between the two buffers on successive periods.
        for tail in (0,3)
            path = joinpath(dir,string(tail))
            run_staggered_correlation_scan(10,0.0,0.7,2,tail,[1,2,5],1:2,path;
                bootstrap_samples=0)
            for seed in 1:2, dt in (0,1,2,5)
                direct = staggered_reference_sample(10,0.0,0.7,dt,seed;
                    warmup=2,final_periods=tail)
                saved = JLD2.load(joinpath(path,"dt$(dt)_seed$(seed).jld2"))
                @test !haskey(saved,"state")
                for key in (:samples,:sample_free_energy,:reference_entropies,:correlation)
                    @test saved[string(key)] == getproperty(direct,key)
                end
            end
        end
    end
end

@testset "Reference frames match independent physical maps" begin
    rng = MersenneTwister(532)
    L = 6
    models = (AnyonModel(FibonacciAnyon(),L;pbc=true),
        AnyonModel(FibonacciAnyon(),L;pbc=false),
        AnyonModel(SpinHalf(),L;model_type=:Ising,measure_operator=:X),
        AnyonModel(SpinHalf(),L;model_type=:Ising,measure_operator=:ZZ))
    for model in models, k in (0,1,3)
        basis = anyon_basis(model)
        ext = FibonacciChain.build_extended_basis(k,basis)
        state = normalize(randn(rng,ComplexF64,length(ext)))
        original = copy(state)
        frame = reshape(state,length(basis),:)
        for site in (model.pbc ? (1,3,L) : (2,L-1)), sign in (false,true), τ in (0.0,0.7,Inf)
            expected = FibonacciChain.measure_matrix(model,τ,site,sign)*frame
            dest = fill(ComplexF64(NaN),length(state))
            FibonacciChain.reference_measuremap!(dest,model,BitStr{L,Int},BitStr{k,Int},
                τ,state,site,sign;extended_basis=ext)
            @test dest ≈ vec(expected) atol=1e-13
        end
        @test state == original
        @test add_reference_qubits(model,state,2;k_new=0) ≈ state atol=1e-14
        if k == 3
            ref = AnyonModel(SpinHalf(),k;model_type=:Ising,pbc=false)
            for subset in ([1],[3],[1,3],[2,3],[1,2,3])
                expected = FibonacciChain.disjoint_rdm(ref,model,subset,Int[],state)
                @test reference_rdm(model,subset,state) ≈ expected atol=1e-13
            end
        end
    end
end

@testset "Reference Born and replay share a normalized joint frame" begin
    for model in (AnyonModel(FibonacciAnyon(),8;pbc=true),
                  AnyonModel(SpinHalf(),6;model_type=:Ising,pbc=true))
        rng = MersenneTwister(77)
        state = normalize(randn(rng,ComplexF64,4length(anyon_basis(model))))
        original = copy(state)
        for half in (false,true)
            options = (;τ=0.9,t₂=4,enable_τ_eff=half)
            born = reference_bulk_evolution(model,state,MeasureConfig(;options...,rng,mode=:Born))
            replay = reference_bulk_evolution(model,state,MeasureConfig(;options...,mode=:sample),born.samples)
            @test state == original
            @test norm(born.state) ≈ 1 atol=1e-12
            @test replay.state ≈ born.state atol=1e-12
            @test replay.free_energys ≈ born.free_energys atol=1e-6
        end
    end
end

@testset "Staggered normalization at gate and layer boundaries" begin
    # A one-event layer always materializes its final normalization. Compare
    # a whole layer with this eager reference, including odd swap counts.
    for L in (10,12), cols in (1,4)
        plan = _staggered_reference_plan(L, (0.75,Inf), StaggeredGateCache(L))
        x = normalize(randn(MersenneTwister(92),length(plan.basis),cols))
        for layer in 1:2, replay in (false,true)
            sites = plan.layer_sites[layer]
            gates = plan.gates[layer]
            strength = plan.strengths[layer]
            fixed = replay ? BitMatrix([iseven(j) for i in 1:1, j in eachindex(sites)]) : nothing
            rng = MersenneTwister(47)
            other_rng = copy(rng)
            record = falses(1,length(sites))
            actual, _, cost = _staggered_evolve_layer!(copy(x),similar(x),strength,sites,
                record,1,rng,fixed,gates)
            expected, scratch = copy(x), similar(x)
            eager_record = similar(record)
            eager_cost = 0.0
            for (j,site) in enumerate(sites)
                single = (gates[1][j:j],gates[2][j:j])
                outcome = view(eager_record,:,j:j)
                sample = replay ? view(fixed,:,j:j) : nothing
                expected, scratch, f = _staggered_evolve_layer!(expected,scratch,strength,
                    (site,),outcome,1,other_rng,sample,single)
                eager_cost += f
            end
            @test record == eager_record
            @test actual == expected
            @test norm(actual) ≈ 1 atol=1e-12
            @test cost ≈ eager_cost atol=1e-6
            @test rand(rng) == rand(other_rng)
        end
    end
end
