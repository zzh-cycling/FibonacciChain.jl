# Real joint MPS with the reference at index 1. Updates replace whole tensors
# so resampled particles can share their parent's arrays until the next event.
struct _FibArrayMPS
    A::Vector{Array{Float64,3}}
    center::Int
end

_fib_left(a) = reshape(a, :, size(a,3))
_fib_right(a) = reshape(a, size(a,1), :)
_fib_maxdim(x::_FibArrayMPS) = maximum(a -> size(a,3), x.A)
_fib_maxdim(x::MPS) = maxlinkdim(x)

function _fib_array(ψ::MPS)
    w = orthogonalize(ψ, 1)
    tensors = map(1:length(w)) do j
        left, right = linkinds(w,j-1), linkinds(w,j)
        a = Array(w[j], left..., siteind(w,j), right...)
        reshape(a, isempty(left) ? 1 : dim(only(left)), 2, :)
    end
    return _FibArrayMPS(tensors, 1)
end

function _fib_itensor(x::_FibArrayMPS, sites)
    A = x.A
    links = [Index(size(A[j],3), "Link,l=$j") for j in 1:length(A)-1]
    tensors = map(eachindex(A)) do j
        idx = j == 1 ? (sites[j],links[j]) :
              j == length(A) ? (links[j-1],sites[j]) : (links[j-1],sites[j],links[j])
        ITensor(reshape(copy(A[j]), dim.(idx)), idx...)
    end
    return MPS(tensors)
end

function _fib_move!(A, from, to)
    for i in from:to-1
        F = qr(_fib_left(A[i]))
        A[i] = reshape(Matrix(F.Q), size(A[i],1), 2, :)
        A[i+1] = reshape(F.R * _fib_right(A[i+1]), :, 2, size(A[i+1],3))
    end
    for i in from:-1:to+1
        F = qr(transpose(_fib_right(A[i])))
        A[i] = reshape(copy(transpose(Matrix(F.Q))), :, 2, size(A[i],3))
        A[i-1] = reshape(_fib_left(A[i-1]) * transpose(F.R), size(A[i-1],1), 2, :)
    end
end

# Extract the four conserved-neighbor blocks from the package Kraus gate.
# Only (0,0) mixes central labels. Keep the full encoded space, including
# forbidden configurations that may have acquired weight under truncation.
function _fib_blocks(model, sites, strength, sign)
    gate = FibonacciChain.measurement_operator_mps(model, sites, 2, strength, sign)
    s = sites[1:3]
    g = Array(gate, prime.(s)..., s...)
    return [g[l,b,r,l,a,r] for l in 1:2, b in 1:2, a in 1:2, r in 1:2]
end

function _fib_bulk(block, g)
    out = similar(block)
    @inbounds for j in axes(block,5), r in 1:2, b in 1:2, l in 1:2
        for i in axes(block,1)
            out[i,l,b,r,j] = g[l,b,1,r]*block[i,l,1,r,j] + g[l,b,2,r]*block[i,l,2,r,j]
        end
    end
    return out
end

# Across the periodic cut, carry just the distant neighbor label. The two
# channels form a direct sum on the intermediate bonds, with no site swaps.
function _fib_wrap(A, site, g)
    B = copy(A)
    N = length(A)
    first = site == 1
    p, q = first ? (2,N) : (N-1,2)
    d, e = size(A[p],1), size(A[p+1],3)
    pair = reshape(_fib_left(A[p]) * _fib_right(A[p+1]), d, 2, 2, e)
    out = first ? zeros(d,2,2,2e) : zeros(2d,2,2,e)
    for s in 1:2, b in 1:2, a in 1:2, n in 1:2
        if first
            @views out[:,b,n,(s-1)*e+1:s*e] .+= g[s,b,a,n] .* pair[:,a,n,:]
        else
            @views out[(s-1)*d+1:s*d,n,b,:] .+= g[n,b,a,s] .* pair[:,n,a,:]
        end
    end
    F = qr(reshape(out, 2 * size(out,1), :))
    B[p] = reshape(Matrix(F.Q), size(out,1), 2, :)
    B[p+1] = reshape(F.R, :, 2, size(out,4))
    u, v = size(A[q],1), size(A[q],3)
    B[q] = first ? zeros(2u,2,v) : zeros(u,2,2v)
    for s in 1:2
        if first
            @views B[q][(s-1)*u+1:s*u,s,:] .= A[q][:,s,:]
        else
            @views B[q][:,s,(s-1)*v+1:s*v] .= A[q][:,s,:]
        end
    end
    for j in (first ? (4:N-1) : (3:N-2))
        u, v = size(A[j],1), size(A[j],3)
        B[j] = zeros(2u,2,2v)
        B[j][1:u,:,1:v] = A[j]
        B[j][u+1:end,:,v+1:end] = A[j]
    end
    _fib_move!(B, 1, N)
    return B
end

# Right-to-left Schmidt truncation. The cap already consumes part or all
# of the relative discarded-weight budget.
function _fib_split(M, cutoff, maxdim)
    F = svd!(M)
    U, S, Vt = F.U, F.S, F.Vt
    k = min(maxdim, length(S))
    lost = sum(abs2, @view S[k+1:end])
    budget = cutoff * sum(abs2, S)
    while k > 1 && lost + S[k]^2 <= budget
        lost += S[k]^2
        k -= 1
    end
    return U[:,1:k] .* transpose(S[1:k]), reshape(Vt[1:k,:], k, 2, :)
end

# decide receives the two pre-truncation norms in gate order and returns
# (use_first_gate, logC), including the proposal draw during fixed replay.
function _fib_event(decide, state::_FibArrayMPS, site, g1, g2; cutoff, maxdim)
    A = copy(state.A)
    N = length(A)
    if 1 < site < N-1
        _fib_move!(A, state.center, site)
        d, e = size(A[site],1), size(A[site+2],3)
        pair = _fib_left(A[site]) * _fib_right(A[site+1])
        block = reshape(reshape(pair,4d,:) * _fib_right(A[site+2]), d, 2, 2, 2, e)
        a, b = _fib_bulk(block,g1), _fib_bulk(block,g2)
        n1, n2 = norm(a), norm(b)
        chosen, logC = decide(n1,n2)
        rest, A[site+2] = _fib_split(reshape(chosen ? a : b, :, 2e), cutoff, maxdim)
        rest, A[site+1] = _fib_split(reshape(rest, 2d, :), cutoff, maxdim)
        A[site] = reshape(rest,d,2,:)
        center = site
    else
        x, y = _fib_wrap(A,site,g1), _fib_wrap(A,site,g2)
        n1, n2 = norm(x[end]), norm(y[end])
        chosen, logC = decide(n1,n2)
        A = chosen ? x : y
        for j in N:-1:2
            rest, A[j] = _fib_split(_fib_right(A[j]), cutoff, maxdim)
            A[j-1] = reshape(_fib_left(A[j-1]) * rest, size(A[j-1],1), 2, :)
        end
        center = 1
    end
    n = chosen ? n1 : n2
    retained = norm(A[center])
    isfinite(n) && n > 0 && isfinite(retained) && retained > 0 ||
        error("invalid or zero-probability MPS branch")
    A[center] ./= retained
    return _FibArrayMPS(A,center), logC, -2log(n), chosen, max(0.0,1-(retained/n)^2)
end

function _fib_history!(half, state::_FibArrayMPS, model, ref)
    A = copy(state.A)
    _fib_move!(A, state.center, 1)
    R = _fib_left(A[1])
    rho = R * transpose(R)
    cut = model.N ÷ 2
    for r in 1:2
        rho[r,r] > 0 || continue
        branch = A[2:end]
        branch[1] = reshape(R[r:r,:] * _fib_right(A[2]), 1, 2, :) ./ sqrt(rho[r,r])
        _fib_move!(branch, 1, cut)
        entropy = 0.0
        for s in svdvals(_fib_left(branch[cut]))
            p = s^2
            p > 1e-12 && (entropy -= p*log(p))
        end
        half[r] = abs(entropy) < 1e-14 ? 0.0 : entropy
    end
    return rho ./ tr(rho)
end

# Contract <ψ|n_i W n_j|ψ> for a cyclic nearest-neighbor weight matrix W
# on (bra,ket) bit pairs. At each cut, the pair labels the transfer channels.
function _fib_mix(env, w)
    out = zero(env[1])
    for k in eachindex(env)
        iszero(w[k]) || axpy!(w[k], env[k], out)
    end
    return out
end

function _fib_insertions(A, pairs, W)
    L = length(A)
    labels = eachindex(pairs)
    bra = only(k for k in labels if pairs[k][1] == 1)
    ket = only(k for k in labels if pairs[k][2] == 1)
    C = zeros(L,L)
    function forward(env, a)
        return map(labels) do k
            b, c = pairs[k]
            transpose(a[b+1]) * _fib_mix(env, view(W,:,k)) * a[c+1]
        end
    end
    # Take the virtual trace one boundary label at a time. Cache the suffix
    # for each possible position of the second insertion.
    for boundary in labels
        left = [fill(Float64(k == boundary),1,1) for k in labels]
        right = Vector{typeof(left)}(undef,L)
        right[L] = left
        for j in L:-1:2
            tmp = map(labels) do k
                b, c = pairs[k]
                A[j][b+1] * right[j][k] * transpose(A[j][c+1])
            end
            right[j-1] = [_fib_mix(tmp,view(W,k,:)) for k in labels]
        end
        for i in 1:L
            left = forward(left,A[i])
            inserted = [k == bra ? left[k] : zero(left[k]) for k in labels]
            for j in i:L
                j > i && (inserted = forward(inserted,A[j]))
                C[j,i] += dot(inserted[ket],right[j][ket])
            end
        end
    end
    return C
end

# Y vanishes off the legal paths. Thus on the entire encoded Hilbert space
# Y² = P_fib + Y, and (Y + I/φ)²/5 = (P_fib + √5 Y + I/φ²)/5.
# Keep the same truncated τψ, but evaluate the second projection exactly.
function _fib_occupation(τψ)
    A = [(a[:,1,:], a[:,2,:]) for a in _fib_array(τψ).A]
    diagonal = [(0,0),(1,1)]
    pairs = [(0,0),(0,1),(1,0)] # (1,1) has zero F-symbol transitions
    W = [FibonacciChain._Fibonacci_Fsymbol(b,d,c,a) for (b,a) in pairs, (c,d) in pairs]
    ϕ = (1 + sqrt(5)) / 2
    return (_fib_insertions(A,diagonal,[1.0 1.0; 1.0 0.0]) +
        sqrt(5) * _fib_insertions(A,pairs,W) +
        _fib_insertions(A,diagonal,ones(2,2)) / ϕ^2) / 5
end
