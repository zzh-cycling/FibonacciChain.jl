# Columns label the existing reference bits. A copy insertion prepends
# one bit, so each amplitude goes into the same column or the upper half.
function _copy_reference_bit(state::AbstractMatrix, bits)
    d, n = size(state)
    length(bits) == d || throw(DimensionMismatch("invalid reference bit mask"))
    result = zeros(eltype(state), d, 2n)
    for j in 1:n, i in 1:d
        result[i, bits[i] ? j+n : j] = state[i,j]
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
