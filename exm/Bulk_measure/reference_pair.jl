# Columns label the existing reference bits. A copy insertion prepends
# one bit, so each amplitude goes into the same column or the upper half.
function _copy_reference_bit(state::AbstractMatrix, bits)
    d, n = size(state)
    return _copy_reference_bit!(Matrix{eltype(state)}(undef,d,2n), state, bits)
end

function _copy_reference_bit!(result, state::AbstractMatrix, bits)
    d, n = size(state)
    length(bits) == d || throw(DimensionMismatch("invalid reference bit mask"))
    size(result) == (d,2n) || throw(DimensionMismatch("invalid reference buffer"))
    for j in 1:n
        @inbounds @simd for i in 1:d
            x = state[i,j]
            bit = bits[i]
            result[i,j] = ifelse(bit, zero(x), x)
            result[i,j+n] = ifelse(bit, x, zero(x))
        end
    end
    # Match add_reference_qubits even if the incoming norm has drifted.
    result ./= norm(vec(result))
    return result
end

# The physical basis is the row index. Trace it out once, then trace
# either bit of the four-column reference basis (00, 01, 10, 11).
function _reference_pair_entropies(state::AbstractMatrix)
    size(state, 2) == 4 || throw(DimensionMismatch("expected two references"))
    ρ = Matrix(Hermitian(transpose(state) * conj(state)))
    ρ1 = ρ[1:2:4, 1:2:4] + ρ[2:2:4, 2:2:4]
    ρ2 = ρ[1:2, 1:2] + ρ[3:4, 3:4]
    return (ee(ρ1), ee(ρ2), ee(ρ))
end
