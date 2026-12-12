# van Hoeij's recombination for Zassenhaus: the subsets of the lifted factors that
# give true factors, found by lattice reduction instead of trying subsets (whose
# number grows exponentially with the number of modular factors).
#
# For a monic lifted factor g_i mod M = p^a, the traces are t_ij = ℓ^j P_j(g_i) mod M
# (P_j the j-th power sum of its roots, by Newton's identities; ℓ = lc(f)). For a true
# factor G = ℓ_G Π_{i ∈ S} g_i, Σ_{i∈S} t_ij ≡ ℓ^j P_j(G) (mod M), an integer of size at
# most T_j = n (|ℓ| R)^j (R a root bound of f). In the lattice spanned by the rows
# [e_i | t_i1/D_1 ... t_iN/D_N] and [0 | M/D_j at column j] (D_j ≈ T_j / r, the columns
# scaled down so true factors give short vectors), the vectors (e_S, ...) of the true
# factors have norm at most B (below). After LLL, a basis vector whose Gram–Schmidt
# norm exceeds B cannot be in a vector of norm ≤ B: dropping those leaves a span
# containing the true-factor vectors; once it contains nothing else, its reduced
# echelon form is their 0/1 partition. Otherwise more traces are added.

const _VANHOEIJ_MIN_FACTORS = 9        # fewer modular factors: subsets are cheaper

# LLL reduction (δ = 3/4), all in integers (Cohen, Algorithm 2.6.7): instead of the
# rational Gram–Schmidt data μ_ij and |b*_i|², it keeps d_i = Π_{j≤i} |b*_j|² and
# λ_ij = d_j μ_ij, both integers, every division exact. The same steps as the rational
# algorithm, without the gcd normalizations. Returns the basis and d = [d_0, ..., d_n]
# (the squared Gram–Schmidt norms are d_i / d_(i-1)).
# exact division (GMP's divexact, faster than a general division)
_divexact(a::BigInt, b::BigInt) = _divexact!(BigInt(), a, b)
_divexact!(z::BigInt, a::BigInt, b::BigInt) =
    (ccall((:__gmpz_divexact, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), z, a, b); z)

# r -= a * b and r += a * b, in place
_submul!(r::BigInt, a::BigInt, b::BigInt) =
    ccall((:__gmpz_submul, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), r, a, b)
_addmul!(r::BigInt, a::BigInt, b::BigInt) =
    ccall((:__gmpz_addmul, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), r, a, b)
_cmpabs(a::BigInt, b::BigInt) =
    ccall((:__gmpz_cmpabs, Base.GMP.libgmp), Cint, (Ref{BigInt}, Ref{BigInt}), a, b)

# The updates below work in place (GMP's mpz_* with a destination), on entries that
# are all distinct objects, with a few scratch integers: allocating a new BigInt for
# each step was about half the time on large lattices.
function _lll(b0::Vector{Vector{BigInt}})
    MPZ = Base.GMP.MPZ
    n = length(b0)
    # own, unaliased entries (zeros(BigInt, n) shares one object), updated in place
    b = [BigInt[MPZ.set(e) for e in v] for v in b0]
    d = [BigInt() for _ in 1:(n + 1)]     # d[i+1] = d_i; d_0 = 1
    MPZ.set_si!(d[1], 1)
    λ = [BigInt() for _ in 1:n, _ in 1:n]
    t1, t2, q = BigInt(), BigInt(), BigInt()
    t3 = [BigInt()]                       # (a Vector: a reassigned capture is boxed)
    kmax = 0
    function gs!(k)                       # incremental Gram–Schmidt for b_k
        for j in 1:k
            u = j < k ? λ[k, j] : d[k+1]
            MPZ.set_si!(u, 0)
            bk, bj = b[k], b[j]
            @inbounds for i in eachindex(bk)
                _addmul!(u, bk[i], bj[i])
            end
            for i in 1:(j - 1)            # u = (d_i u - λ_ki λ_ji) / d_(i-1)
                MPZ.mul!(u, u, d[i+1])
                _submul!(u, λ[k, i], λ[j, i])
                _divexact!(u, u, d[i])
            end
        end
        iszero(d[k+1]) && throw(ArgumentError("LLL: the vectors are dependent"))
    end
    function reduce!(k, l)
        MPZ.mul_2exp!(t1, λ[k, l], 1)                         # 2 λ_kl
        _cmpabs(t1, d[l+1]) <= 0 && return
        MPZ.add!(t1, d[l+1])
        MPZ.mul_2exp!(t2, d[l+1], 1)
        MPZ.fdiv_q!(q, t1, t2)                                # the nearest integer
        bk, bl = b[k], b[l]
        @inbounds for i in eachindex(bk)
            iszero(bl[i]) || _submul!(bk[i], q, bl[i])
        end
        _submul!(λ[k, l], q, d[l+1])
        for i in 1:(l - 1)
            _submul!(λ[k, i], q, λ[l, i])
        end
    end
    function swap!(k, kmax)
        b[k], b[k-1] = b[k-1], b[k]
        for j in 1:(k - 2)
            λ[k, j], λ[k-1, j] = λ[k-1, j], λ[k, j]
        end
        m = λ[k, k-1]
        B = MPZ.mul(d[k-1], d[k+1])                           # (d_(k-2) d_k + m²) / d_(k-1)
        _addmul!(B, m, m)
        _divexact!(B, B, d[k])
        x = t3[1]
        for i in (k + 1):kmax
            t = λ[i, k]
            MPZ.mul!(x, d[k+1], λ[i, k-1])                    # new λ_ik
            _submul!(x, m, t)
            _divexact!(x, x, d[k])
            u = λ[i, k-1]                                     # new λ_i,k-1
            MPZ.mul!(u, B, t)
            _addmul!(u, m, x)
            _divexact!(u, u, d[k+1])
            λ[i, k] = x
            x = t                                             # the old object is scratch now
        end
        t3[1] = x
        d[k] = B
    end
    gs!(1)
    kmax = 1
    k = 2
    while k <= n
        _check_deadline()
        if k > kmax
            kmax = k
            gs!(k)
        end
        reduce!(k, k - 1)
        # Lovász: 4 d_k d_(k-2) < 3 d_(k-1)² - 4 λ²
        MPZ.mul!(t1, d[k+1], d[k-1]); MPZ.mul_2exp!(t1, t1, 2)
        MPZ.mul!(t2, d[k], d[k]); MPZ.mul_si!(t2, t2, 3)
        lk = λ[k, k-1]
        MPZ.mul!(q, lk, lk); MPZ.mul_2exp!(q, q, 2)
        MPZ.sub!(t2, t2, q)
        if MPZ.cmp(t1, t2) < 0
            swap!(k, kmax)
            k = max(2, k - 1)
        else
            for l in (k - 2):-1:1
                reduce!(k, l)
            end
            k += 1
        end
    end
    b, d
end

# power sums P_1..P_N of the roots of a monic g (low to high), mod M
function _power_sums(g::Vector{BigInt}, N::Int, M::BigInt)
    d = length(g) - 1
    c(i) = g[i+1]                                   # coefficient of x^i
    P = zeros(BigInt, N)
    for j in 1:N
        _check_deadline()
        s = big(0)
        for i in 1:min(j - 1, d)
            s += c(d - i) * P[j-i]
        end
        j <= d && (s += j * c(d - j))
        P[j] = mod(-s, M)
    end
    P
end

# reduced row echelon form over ℚ; the nonzero rows
function _rref(A::Matrix{Rational{BigInt}})
    A = copy(A)
    m, n = size(A)
    r = 1
    for c in 1:n
        r > m && break
        piv = findfirst(i -> !iszero(A[i, c]), r:m)
        piv === nothing && continue
        piv += r - 1
        A[r, :], A[piv, :] = A[piv, :], A[r, :]
        A[r, :] ./= A[r, c]
        for i in 1:m
            i != r && !iszero(A[i, c]) && (A[i, :] .-= A[i, c] .* A[r, :])
        end
        r += 1
    end
    A[1:(r-1), :]
end

# The true factors of f (squarefree, primitive) from its monic modular factors (mod p)
# or nothing (the caller falls back to subset search).
function _vanhoeij(f::Vector{BigInt}, modfacs::Vector{Vector{Int}}, p::Int)
    n, r = length(f) - 1, length(modfacs)
    ℓ = f[end]
    # |roots| ≤ R: Fujiwara's bound 2 max (|f_{n-i}|/|ℓ|)^(1/i), much tighter than
    # Cauchy's when the coefficients are large and the roots small
    R = 2 * maximum(i -> _iroot(cld(abs(f[n-i+1]), abs(ℓ)), i) + 1, 1:n)
    T(j) = n * (abs(ℓ) * R)^j
    N = 1
    while N <= 2n
        _check_deadline()
        Ds = [max(big(1), cld(T(j), r)) for j in 1:N]
        # precision: M well beyond D_j 2^(r+N) so that wrong combinations stand out
        need = maximum(Ds) * big(2)^(r + N + 20)
        k, M = 1, big(p)
        while M <= need
            k += 1
            M *= p
        end
        TM = _lift_type(M, n)
        g = [BigInt.(gi) for gi in _hensel_lift(_zmod(f, TM(M)), modfacs, p, k)]
        M1, N1 = M, N  # (new bindings: a reassigned capture is boxed)
        tr = [_power_sums(gi, N1, M1) for gi in g]
        sym(v) = (w = mod(v, M1); w > M1 >> 1 ? w - M1 : w)
        rows = Vector{Vector{BigInt}}()
        for i in 1:r
            row = zeros(BigInt, r + N)
            row[i] = 1
            for j in 1:N
                row[r+j] = div(sym(mod(ℓ^j * tr[i][j], M)), Ds[j], RoundNearest)
            end
            push!(rows, row)
        end
        for j in 1:N
            row = zeros(BigInt, r + N)
            row[r+j] = div(M, Ds[j], RoundNearest)
            push!(rows, row)
        end
        b, d = _lll(rows)
        # a true factor's vector: 0/1 part ≤ r, each trace entry ≤ T_j/D_j + r + 1
        Bsq = r + sum((T(j) ÷ Ds[j] + r + 1)^2 for j in 1:N)
        s = length(b)
        while s > 0 && d[s+1] > Bsq * d[s]                # |b*_s|² > B²
            s -= 1
        end
        s == 0 && return nothing
        s == 1 && return [f]                           # only f itself: irreducible
        W = _rref(Rational{BigInt}[b[i][j] for i in 1:s, j in 1:r])
        parts = [findall(!iszero, W[i, :]) for i in 1:size(W, 1)]
        if all(i -> all(v -> v == 1, W[i, parts[i]]), 1:size(W, 1)) &&
           sort!(vcat(parts...)) == collect(1:r)
            # a partition that looks right may still be too coarse a span: the
            # candidates are tested, and if one fails, more traces are added
            out = Vector{BigInt}[]
            rest = f
            for S in parts
                cand = BigInt[ℓ]
                for i in S
                    cand = _zmod(_zmul(cand, g[i]), M)
                end
                h = _zprimitive(_zsym(cand, M))
                q = _zdivexact(rest, h)
                q === nothing && break
                push!(out, h)
                rest = q
            end
            length(out) == length(parts) && length(rest) == 1 && return out
        end
        N *= 2
    end
    nothing
end
