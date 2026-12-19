# In the X basis |+>, |->, the site bit is q_left xor q_right.
# Even bond states come first. Each pair of virtual indices admits exactly
# one physical bit, so one matrix stores all four allowed blocks.
struct _OBFParityTensor
    data::Matrix{Float64}
    left_even::Int
    right_even::Int
end

_obf_parity_initial(L) = [_OBFParityTensor(ones(1, 1), 1, 1) for _ in 1:L]
_obf_rows(A) = (1:A.left_even, A.left_even+1:size(A.data, 1))
_obf_cols(A) = (1:A.right_even, A.right_even+1:size(A.data, 2))
_obf_center_data(A::_OBFParityTensor) = A.data

# Moving the center cannot mix the two bond charges. The two rectangular
# factors can have different ranks, including a missing sector.
function _obf_parity_qr(M)
    isempty(M) && return (zeros(size(M, 1), 0), zeros(0, size(M, 2)))
    F = qr!(Matrix(M))
    return Matrix(F.Q), F.R
end

function _obf_move!(A::Vector{_OBFParityTensor}, from, to)
    for j in from:to-1
        x, y = A[j], A[j+1]
        parts = map(_obf_cols(x)) do r
            Q, R = _obf_parity_qr(view(x.data, :, r))
            Q, R * view(y.data, r, :)
        end
        k = size(parts[1][1], 2)
        A[j] = _OBFParityTensor(hcat(parts[1][1], parts[2][1]), x.left_even, k)
        A[j+1] = _OBFParityTensor(vcat(parts[1][2], parts[2][2]), k, y.right_even)
    end
    for j in from:-1:to+1
        x, y = A[j-1], A[j]
        parts = map(_obf_rows(y)) do r
            Q, R = _obf_parity_qr(transpose(view(y.data, r, :)))
            view(x.data, :, r) * transpose(R), transpose(Q)
        end
        k = size(parts[1][1], 2)
        A[j-1] = _OBFParityTensor(hcat(parts[1][1], parts[2][1]), x.left_even, k)
        A[j] = _OBFParityTensor(vcat(parts[1][2], parts[2][2]), k, y.right_even)
    end
    return to
end

# Merge two ascending spectra from the bottom. Both maxdim and the
# relative discarded-weight budget apply to the entire Schmidt spectrum.
function _obf_parity_basis(ρ, caps, config)
    spectra = map(M -> LinearAlgebra.LAPACK.syevd!('V', 'U', M), ρ)
    a, b = spectra[1][1], spectra[2][1]
    na, nb = length(a), length(b)
    ia, ib = max(0, na - caps[1]), max(0, nb - caps[2])
    budget = config.cutoff * (sum(x -> max(x, 0.0), a) + sum(x -> max(x, 0.0), b))
    remaining = na + nb - ia - ib
    while remaining > 1
        va = ia < na ? max(0.0, a[ia+1]) : Inf
        vb = ib < nb ? max(0.0, b[ib+1]) : Inf
        weight = min(va, vb)
        remaining <= config.maxdim && weight > budget && break
        budget -= weight
        if va < vb
            ia += 1
        else
            ib += 1
        end
        remaining -= 1
    end
    return spectra[1][2][:, na:-1:ia+1], spectra[2][2][:, nb:-1:ib+1]
end

# The two matrices are amplitudes at fixed parity of the last internal
# bond. Projecting each onto its retained basis yields two site tensors.
function _obf_parity_split(blocks, left_even, right_even, config)
    U = _obf_parity_basis(map(M -> M * transpose(M), blocks),
        map(M -> size(M, 2), blocks), config)
    k = size(U[1], 2)
    last = vcat(transpose(U[1]) * blocks[1], transpose(U[2]) * blocks[2])
    return _OBFParityTensor(hcat(U...), left_even, k), _OBFParityTensor(last, k, right_even)
end

function _obf_parity_local(A, i, word, c, a, config)
    B = copy(A)
    x = A[i]
    if word == :X
        out = similar(x.data)
        for r in axes(out, 2), l in axes(out, 1)
            sign = (l <= x.left_even) == (r <= x.right_even) ? 1 : -1
            out[l,r] = (c + sign*a) * x.data[l,r]
        end
        B[i] = _OBFParityTensor(out, x.left_even, x.right_even)
        return B, i
    end
    y = A[i+1]
    xy = map(r -> view(x.data, :, r) * view(y.data, r, :), _obf_cols(x))
    if word == :ZZ
        blocks = (c .* xy[1] .+ a .* xy[2], c .* xy[2] .+ a .* xy[1])
        B[i], B[i+1] = _obf_parity_split(blocks, x.left_even, y.right_even, config)
        return B, i+1
    end

    # Label a three-site amplitude by its two internal charges (p,q).
    # XZZ toggles q and signs the first spin. ZZX toggles p and signs
    # the last spin. Neither operation changes the exterior charges.
    z = A[i+2]
    xyz = map(xy) do M
        map(r -> view(M, :, r) * view(z.data, r, :), _obf_cols(y))
    end
    blocks = ntuple(2) do p
        ntuple(2) do q
            M = xyz[p][q]
            N = word == :XZZ ? xyz[p][3-q] : xyz[3-p][q]
            out = similar(M)
            @inbounds for r in axes(M, 2), l in axes(M, 1)
                plus = word == :XZZ ? (l <= x.left_even) == (p == 1) :
                    (r <= z.right_even) == (q == 1)
                out[l,r] = c*M[l,r] + (plus ? a : -a)*N[l,r]
            end
            out
        end
    end
    ρ = map(blocks) do (M, N)
        mul!(M * transpose(M), N, transpose(N), 1.0, 1.0)
    end
    cap = 2 * size(z.data, 2)
    U = _obf_parity_basis(ρ, (cap, cap), config)
    k = size(U[1], 2)
    B[i] = _OBFParityTensor(hcat(U...), x.left_even, k)
    rest = ntuple(q -> vcat(transpose(U[1]) * blocks[1][q],
        transpose(U[2]) * blocks[2][q]), 2)
    B[i+1], B[i+2] = _obf_parity_split(rest, k, z.right_even, config)
    return B, i+2
end

# Applying a Z flips all bond labels to its right until the second Z.
# Reorder the corresponding bases before constructing the cross overlap.
function _obf_parity_pauli(A, i, word)
    PA = copy(A)
    flip = false
    ops = String(word)
    for j in eachindex(A)
        pos = mod(j-i, length(A)) + 1
        op = pos <= length(ops) ? ops[pos] : 'I'
        !flip && op == 'I' && continue
        x = A[j]
        rows = _obf_rows(x)
        cols = _obf_cols(x)
        le = flip ? length(rows[2]) : x.left_even
        I = flip ? vcat(rows[2], rows[1]) : axes(x.data, 1)
        flip = xor(flip, op == 'Z')
        re = flip ? length(cols[2]) : x.right_even
        J = flip ? vcat(cols[2], cols[1]) : axes(x.data, 2)
        M = x.data[I,J]
        if op == 'X'
            M[1:le,re+1:end] .*= -1
            M[le+1:end,1:re] .*= -1
        end
        PA[j] = _OBFParityTensor(M, le, re)
    end
    return PA
end

function _obf_parity_wrap(A, i, word, c, a, config)
    L = length(A)
    PA = _obf_parity_pauli(A, i, word)
    # E[q] overlaps left isometries of A and PA in the same charge.
    # Their dimensions need not match, even on the same cut.
    E = Vector{NTuple{2,Matrix{Float64}}}(undef, L)
    E[1] = (ones(1, 1), zeros(0, 0))
    for j in 1:L-1
        x, y = A[j], PA[j]
        work = similar(x.data, size(x.data, 1), size(y.data, 2))
        for (P, r, s) in zip(E[j], _obf_rows(x), _obf_rows(y))
            mul!(view(work, r, :), P, view(y.data, s, :))
        end
        E[j+1] = map(_obf_cols(x), _obf_cols(y)) do r, s
            transpose(view(x.data, :, r)) * view(work, :, s)
        end
    end
    B = similar(A)
    R, T = c * A[L].data, a * PA[L].data
    right_even = 1
    for j in L:-1:2
        rows, prows = _obf_rows(A[j]), _obf_rows(PA[j])
        ρ = map(E[j], rows, prows) do P, r, s
            X, Y = view(R, r, :), view(T, s, :)
            cross = transpose(X) * (P * Y)
            M = cross + transpose(cross)
            mul!(M, transpose(X), X, 1.0, 1.0)
            mul!(M, transpose(Y), Y, 1.0, 1.0)
        end
        caps = map((r, s) -> length(r) + length(s), rows, prows)
        V = _obf_parity_basis(ρ, caps, config)
        k = size(V[1], 2)
        B[j] = _OBFParityTensor(vcat(transpose(V[1]), transpose(V[2])), k, right_even)
        right_even = k
        R = _obf_parity_absorb(A[j-1], R, V)
        T = _obf_parity_absorb(PA[j-1], T, V)
    end
    B[1] = _OBFParityTensor(R + T, 1, right_even)
    return B, 1
end

function _obf_parity_absorb(x, R, V)
    parts = map(_obf_cols(x), V) do r, U
        view(x.data, :, r) * (view(R, r, :) * U)
    end
    return hcat(parts...)
end

function _obf_branch(A::Vector{_OBFParityTensor}, site, word, c, a, config, wrap)
    B, center = wrap ? _obf_parity_wrap(A, site, word, c, a, config) :
        _obf_parity_local(A, site, word, c, a, config)
    return B, center, norm(B[center].data)
end

function _obf_singular_values(A::_OBFParityTensor)
    even, odd = _obf_cols(A)
    return vcat(svdvals(view(A.data, :, even)), svdvals(view(A.data, :, odd)))
end
