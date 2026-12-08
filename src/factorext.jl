# Factoring over an algebraic extension of the rationals, K = ℚ(α) with α a root of a
# monic irreducible m(t) over ℚ: ℚ(i), ℚ(√2), ... (factor's `extension` keyword). _Ext is
# the coefficient domain: the generators, m, and K's arithmetic on polynomials.
#
# A polynomial over K is an ordinary Poly{SymNumber} whose last generator t stands for α,
# kept of degree less than deg m in t (reduced by m). So K[X] needs only the arithmetic
# of rational polynomials, and the fast gcd and factoring over ℚ are at hand.
#
# For a quadratic m = t² - d (`conj`), a + bt ↦ a - bt is the conjugate, the norm
# N(p) = p p̄ is free of t, and dividing by c is multiplying by c̄ and dividing by N(c)
# over ℚ. In general the inverse of an element of K is a linear system over ℚ, a
# polynomial is divided by one with leading coefficient 1 term by term, and the norm is
# the resultant in t with m.
#
# Factoring is Trager's method. For squarefree f, the variables are shifted, x_k → x_k -
# s k α, until the norm g of the shifted f is squarefree over ℚ. Then g's irreducible
# factors over ℚ (the existing factor) are the norms of f's irreducible factors over K,
# and each of those is the gcd over K of the shifted f with a factor of g, shifted back.
# The gcd over K is computed from its images modulo primes for a quadratic m
# (_kgcd_modular), and by a remainder sequence otherwise.

struct _Ext
    G::Vector{Sym}             # the generators: x_1, …, x_n, t
    ti::Int                    # t's index (the last)
    t::Poly{SymNumber}
    T::Poly{SymNumber}         # m(t), monic
    n::Int                     # its degree
    conj::Bool                 # m = t² - d, and the arithmetic by conjugates
end
# m by its coefficients, the constant first, the last 1 (conj = false: the general
# arithmetic for a quadratic too, as the tests compare)
function _Ext(G::Vector{Sym}, m::Vector{SymNumber}; conj::Bool = length(m) == 3 && iszero(m[2]))
    t = G[end]
    T = Poly{SymNumber}(sum(Sym(m[k]) * t^(k - 1) for k in eachindex(m)), G)
    _Ext(G, length(G), Poly{SymNumber}(t, G), T, length(m) - 1, conj)
end
_Ext(G::Vector{Sym}, d::SymNumber) = _Ext(G, SymNumber[-d, N0, N1])

_kred(E::_Ext, p::Poly) = iszero(p) ? p : divrem(p, E.T)[2]
_kmul(E::_Ext, a::Poly, b::Poly) = _kred(E, a * b)
_kconj(E::_Ext, a::Poly) = a - Poly{SymNumber}(Sym(2), E.G) * E.t * diff(a, E.G[E.ti])
# the norm, up to sign: free of t
_knorm(E::_Ext, a::Poly) = E.conj ? _kmul(E, a, _kconj(E, a)) : _resultant_poly(a, E.T, E.G[E.ti])
function _kdiv(E::_Ext, a::Poly, c::Poly)
    E.conj && return divexact(_kmul(E, a, _kconj(E, c)), _knorm(E, c))
    _kisconst(E, c) && return _kmul(E, a, _kinv(E, c))
    ok, q = _kdivides(E, a, c)
    ok || throw(ArgumentError("division is not exact"))
    q
end
# a = c q in K[X]? (ok, q)
function _kdivides(E::_Ext, a::Poly, c::Poly)
    E.conj && return divides(_kmul(E, a, _kconj(E, c)), _knorm(E, c))
    _kisconst(E, c) && return true, _kmul(E, a, _kinv(E, c))
    li = _kinv(E, _klead(E, c))
    ok, q = _kdivides_monic(E, a, _kmul(E, c, li))
    ok, ok ? _kmul(E, q, li) : q
end
# no x_k in p: an element of K
_kisconst(E::_Ext, p::Poly) = all(i -> _deg_in_all(p, i) == 0, 1:(E.ti-1))

# an element of K (no x_k, reduced) as its n rational coordinates on 1, t, …, t^(n-1)
function _kvec(E::_Ext, c::Poly)
    v = zeros(Rational{BigInt}, E.n)
    for (m, q) in zip(c.monos, c.coefs)
        v[_exponent(m, c.layout, length(c.gens), E.ti)+1] = _numerator(q) // _denominator(q)
    end
    v
end
# 1/c for c ≠ 0 in K: c y = 1 as a linear system in y's coordinates (the columns of the
# matrix are c, c t, …, c t^(n-1)), by elimination over ℚ
function _kinv(E::_Ext, c::Poly)
    n = E.n
    M = Matrix{Rational{BigInt}}(undef, n, n + 1)
    ct = c
    for j in 1:n
        M[:, j] = _kvec(E, ct)
        ct = _kmul(E, ct, E.t)
    end
    M[:, n+1] .= 0
    M[1, n+1] = 1
    for j in 1:n
        k = findfirst(i -> !iszero(M[i, j]), j:n)
        k === nothing && throw(DivideError())
        k += j - 1
        k == j || (M[[j, k], :] = M[[k, j], :])
        M[j, :] ./= M[j, j]
        for i in 1:n
            (i == j || iszero(M[i, j])) && continue
            M[i, :] .-= M[i, j] .* M[j, :]
        end
    end
    t = E.G[E.ti]
    Poly{SymNumber}(sum(Sym(SymNumber(M[k, n+1])) * t^(k - 1) for k in 1:n), E.G)
end

# the terms of p with its leading monomial in the x_k: L(t) x^e (they come first, t
# being the last generator), and e
function _kleadterm(E::_Ext, p::Poly{C}) where {C}
    n = length(p.gens)
    clear = ~(eltype(p.monos)(_fieldmask(p.layout, E.ti)) << _shift(p.layout, n, E.ti))
    k = 1
    while k < length(p.monos) && p.monos[k+1] & clear == p.monos[1] & clear
        k += 1
    end
    Poly{C}(p.gens, p.layout, p.monos[1:k], p.coefs[1:k]), [_exponent(p.monos[1], p.layout, n, i) for i in 1:(E.ti-1)]
end
# a = c q for c with leading coefficient 1: the division of polynomials in the x_k, K's
# arithmetic on the coefficients. (ok, q)
function _kdivides_monic(E::_Ext, a::Poly, c::Poly)
    lc, ec = _kleadterm(E, c)
    q, r = zero(a), a
    while !iszero(r)
        _check_deadline()
        lr, er = _kleadterm(E, r)
        all(er .>= ec) || return false, q
        u = divexact(lr, lc)
        q += u
        r -= _kmul(E, u, c)
    end
    true, q
end

# the coefficient in K of p's leading monomial in the x_k (lex)
function _klead(E::_Ext, p::Poly)
    L = p
    for i in 1:(E.ti-1)
        L = _lc_in(L, i)
    end
    L
end
# p times the unit of K that makes its leading coefficient a positive integer and its
# coefficients integers without a common factor
_knormal(E::_Ext, p::Poly) = iszero(p) ? p : _integer_scaled(_kdiv(E, p, _klead(E, p)))

function _kcontent(E::_Ext, p::Poly, i::Int)
    g = zero(p)
    for c in _coeffs_in(p, i)
        g = _kgcd_prs(E, g, c)
        _kisconst(E, g) && break
    end
    g
end
_kprimpart(E::_Ext, p::Poly, i::Int) = (c = _kcontent(E, p, i); _knormal(E, _kisconst(E, c) ? p : _kdiv(E, p, c)))

# pseudo-remainder of a by b in x_i (the generators before i absent)
function _kprem(E::_Ext, a::Poly, b::Poly, i::Int)
    db, lcb = _deg_in(b, i), _lc_in(b, i)
    r = a
    while !iszero(r) && (dr = _deg_in(r, i)) >= db
        _check_deadline()
        r = _kmul(E, lcb, r) - _kmul(E, _lc_in(r, i), b * Poly{SymNumber}(E.G[i]^(dr - db), E.G))
    end
    r
end

# gcd in K[X], normalized (_knormal), by images modulo primes. For a prime p with r² ≡ d,
# α ↦ r and α ↦ -r map K[X] onto Z_p[X] twice, and the gcd's two images are ordinary gcds
# modulo p: modgcd.jl's _pgcd (Brown's algorithm, or Zippel's sparse interpolation). With
# the gcd's leading coefficient 1 in K, a coefficient a + bα has the images a ± br, which
# give a and b modulo p; the Chinese remainder theorem over several primes and rational
# reconstruction give them in ℚ. The candidate is checked by division. (The remainder
# sequence took over a minute from three variables on; these take milliseconds.)
function _kgcd(E::_Ext, a::Poly, b::Poly)
    iszero(a) && return _knormal(E, b)
    iszero(b) && return _knormal(E, a)
    (_kisconst(E, a) || _kisconst(E, b)) && return one(a)
    g = E.conj ? _kgcd_modular(E, a, b) : nothing
    g === nothing ? _kgcd_prs(E, a, b) : g
end

# n/m ≡ x (mod M) with |n|, m ≤ √(M/2), or nothing
function _rational_reconstruct(x::BigInt, M::BigInt)
    B = isqrt(M >> 1)
    r0, r1, t0, t1 = M, mod(x, M), big(0), big(1)
    while r1 > B
        q = r0 ÷ r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    end
    (iszero(t1) || abs(t1) > B || gcd(r1, t1) != 1) && return nothing
    t1 < 0 ? (-r1) // (-t1) : r1 // t1
end

# a square root of a modulo the odd prime p (Tonelli–Shanks), or nothing
function _sqrtmod(a::Int, p::Int)
    a == 0 && return 0
    powermod(a, (p - 1) >> 1, p) == 1 || return nothing
    p % 4 == 3 && return powermod(a, (p + 1) >> 2, p)
    q, s = p - 1, 0
    while iseven(q); q >>= 1; s += 1; end
    z = 2
    while powermod(z, (p - 1) >> 1, p) != p - 1; z += 1; end
    m, c, t, r = s, powermod(z, q, p), powermod(a, q, p), powermod(a, (q + 1) >> 1, p)
    while t != 1
        i, u = 0, t
        while u != 1; u = _mulmod(u, u, p); i += 1; end
        bb = powermod(c, 1 << (m - i - 1), p)
        m, c = i, _mulmod(bb, bb, p)
        t, r = _mulmod(t, c, p), _mulmod(r, bb, p)
    end
    r
end

function _kgcd_modular(E::_Ext, a::Poly, b::Poly; maxprimes::Int = 60)
    a, b = _integer_scaled(a), _integer_scaled(b)
    tsym = E.G[E.ti]
    d = -E.T.coefs[end]                                  # T = t² - d
    dn, dd = big(_numerator(d)), big(_denominator(d))
    parts(p) = (B = diff(p, tsym); (p - E.t * B, B))     # p = A + tB
    (aA, aB), (bA, bB) = parts(a), parts(b)
    at(A, B, r) = A + Poly{SymNumber}(Sym(r), E.G) * B
    # primes must keep the leading coefficients: not divide their norms
    nl(p) = (c = _knorm(E, _klead(E, p)).coefs[1]; big(_numerator(c)))
    na, nb = nl(a), nl(b)
    W = Nothing
    Am, Ac, Bm, Bc = nothing, BigInt[], nothing, BigInt[]
    M = big(1)
    lmH = nothing
    p = _MODPRIME_START + 1
    used, tried = 0, 0
    sparse = nothing
    while used < maxprimes
        _check_deadline()
        p = _prevprime(p)
        (tried += 1) > 40 * maxprimes && break
        (mod(dn, p) == 0 || mod(dd, p) == 0 || mod(na, p) == 0 || mod(nb, p) == 0) && continue
        dp = Int(mod(dn * invmod(dd, p), p))
        r = _sqrtmod(dp, p)
        r === nothing && continue                        # d is no square modulo p
        Cs = map((r, p - r)) do s
            fa, fb = _unify(at(aA, aB, s), at(bA, bB, s))
            sparse === nothing && (sparse = _use_zippel(fa, fb))
            fa, _pgcd(_mp_from(fa, p), _mp_from(fb, p), _Ctx(fa.layout, length(fa.gens), p, sparse::Bool))
        end
        ref, Cp, Cm = Cs[1][1], Cs[1][2], Cs[2][2]
        (Cp.monos[1] == 0 || Cm.monos[1] == 0) && return one(a)      # a lucky image is never too small
        Cp.monos[1] == Cm.monos[1] || continue                        # unlucky in one of the two
        lm = Cp.monos[1]
        lmH !== nothing && lm > lmH && continue                       # unlucky prime
        # a = (c₊ + c₋)/2, b = (c₊ - c₋)/(2r), monomial by monomial
        i2, i2r = invmod(2, p), invmod(_mulmod(2, r, p), p)
        cm = Dict(zip(Cm.monos, Cm.coefs))
        cp = Dict(zip(Cp.monos, Cp.coefs))
        ms = sort!(collect(union(keys(cp), keys(cm))); rev = true)
        Ma, Mb = eltype(ms)[], eltype(ms)[]
        ca, cb = Int[], Int[]
        for m in ms
            u, v = get(cp, m, 0), get(cm, m, 0)
            x, y = _mulmod(_addmod(u, v, p), i2, p), _mulmod(_submod(u, v, p), i2r, p)
            x == 0 || (push!(Ma, m); push!(ca, x))
            y == 0 || (push!(Mb, m); push!(cb, y))
        end
        if lmH === nothing || lm < lmH                                # the first prime, or the earlier ones unlucky
            Am, Ac, Bm, Bc = Ma, BigInt.(ca), Mb, BigInt.(cb)
            M, lmH = big(p), lm
        else
            Am, Ac, M2 = _crt(Am, Ac, M, _MP(Ma, ca), p)
            Bm, Bc, _ = _crt(Bm, Bc, M, _MP(Mb, cb), p)
            M = M2
        end
        used += 1
        ra = [_rational_reconstruct(mod(c, M), M) for c in Ac]
        any(isnothing, ra) && continue
        rb = [_rational_reconstruct(mod(c, M), M) for c in Bc]
        any(isnothing, rb) && continue
        PA = _sorted_poly(ref.gens, ref.layout, copy(Am), SymNumber[SymNumber(q) for q in ra])
        PB = _sorted_poly(ref.gens, ref.layout, copy(Bm), SymNumber[SymNumber(q) for q in rb])
        g = _knormal(E, PA + E.t * PB)
        _kdivides(E, a, g)[1] && _kdivides(E, b, g)[1] && return g
    end
    nothing
end

# gcd in K[X] by the recursive primitive remainder sequence of polygcd.jl's _gcd, with K's
# arithmetic (K is a field: constants have gcd 1). Its cost grows fast with the number of
# variables: the fallback of _kgcd.
function _kgcd_prs(E::_Ext, a::Poly, b::Poly)
    iszero(a) && return _knormal(E, b)
    iszero(b) && return _knormal(E, a)
    (_kisconst(E, a) || _kisconst(E, b)) && return one(a)
    i = _mainvar(a, b)
    _deg_in(a, i) == 0 && return _kgcd_prs(E, a, _kcontent(E, b, i))
    _deg_in(b, i) == 0 && return _kgcd_prs(E, _kcontent(E, a, i), b)
    ca, cb = _kcontent(E, a, i), _kcontent(E, b, i)
    c = _kgcd_prs(E, ca, cb)
    pa = _kisconst(E, ca) ? a : _kdiv(E, a, ca)
    pb = _kisconst(E, cb) ? b : _kdiv(E, b, cb)
    _deg_in(pa, i) < _deg_in(pb, i) && ((pa, pb) = (pb, pa))
    while true
        _check_deadline()
        r = _kprem(E, pa, pb, i)
        iszero(r) && break
        if _deg_in(r, i) == 0
            pb = one(pb)
            break
        end
        pa, pb = pb, _kprimpart(E, r, i)
    end
    _knormal(E, _kmul(E, c, _kprimpart(E, pb, i)))
end

# p with x_k → x_k - s k t
function _kshift(E::_Ext, p::Poly, s::Int)
    s == 0 && return p
    t = E.G[E.ti]
    e = Sym(p)
    for k in 1:(E.ti-1)
        e = subs(e, E.G[k] => E.G[k] - s * k * t)
    end
    _kred(E, Poly{SymNumber}(expand(e), E.G))
end

# the degree in the x_k together
_kdegree(E::_Ext, p::Poly) = maximum((sum(ev[1:(E.ti-1)]; init = 0) for ev in exponent_vectors(p)); init = 0)

# f in K[X] as (unit in K, [irreducible factor => multiplicity]), the factors normalized
function _kfactor(E::_Ext, f::Poly)
    facs = Pair{Poly{SymNumber},Int}[]
    _kisconst(E, f) && return f, facs
    L = _klead(E, f)
    f1 = _kdiv(E, f, L)
    # the squarefree part: f over its gcd with all its partial derivatives (with one
    # derivative alone, a factor free of that variable would go too)
    g = f1
    for i in 1:(E.ti-1)
        _kisconst(E, g) && break
        g = _kgcd(E, g, diff(f1, E.G[i]))
    end
    r = _knormal(E, _kisconst(E, g) ? f1 : _kdiv(E, f1, g))
    irr = nothing
    for s in (0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 7, -7, 11, -11)
        _check_deadline()
        rs = _kshift(E, r, s)
        _, gs = _factor_poly(_integer_scaled(_knorm(E, rs)))
        all(gm -> gm.second == 1, gs) || continue
        cand = [_knormal(E, _kshift(E, _kgcd(E, rs, gm.first), -s)) for gm in gs]
        sum(p -> _kdegree(E, p), cand; init = 0) == _kdegree(E, r) || continue
        irr = cand
        break
    end
    irr === nothing && throw(ArgumentError("factor: no shift found with a squarefree norm over the extension"))
    cur = f1
    for p in irr
        m = 0
        while true
            ok, q = _kdivides(E, cur, p)
            ok || break
            cur, m = q, m + 1
        end
        m > 0 && push!(facs, p => m)
    end
    _kisconst(E, cur) || throw(ArgumentError("factor: incomplete factorization over the extension"))
    _kmul(E, L, cur), facs
end

# α for factor's `extension`: i or √d (d rational, not a square), as α::Sym and its
# minimal polynomial's coefficients, the constant first
# extension = (α,) or [α] is extension = α, and an empty list is no extension (nothing);
# several numbers (ℚ(√2, i)) are the same notation, not yet factored over
function _extension_single(ext)
    ext isa Union{Tuple,AbstractVector} || return ext
    es = unique!(Any[e isa Complex && e == im ? IM : e for e in ext])
    isempty(es) && return nothing
    length(es) == 1 && return es[1]
    throw(ArgumentError("factor: an extension by several numbers, $(join(es, ", ")), is not yet supported: one of im or a square root of a rational number"))
end

function _extension_of(ext)
    α = ext isa Complex && ext == im ? IM : ext isa Sym ? ext : nothing
    α === nothing && throw(ArgumentError("factor: extension must be im or a square root of a rational number, sqrt(Sym(2))"))
    d = α^2
    (d.kind == NUMBER && isexact(d.num) && α.kind != NUMBER) ||
        throw(ArgumentError("factor: extension must be im or a square root of a rational number, not $α"))
    α, SymNumber[-d.num, N0, N1]
end

# ex factored over ℚ(α): its numerator and denominator, the atoms other than α as
# variables (fresh symbols meanwhile: a shift of x must not reach into sin(x))
# f in K[X]: first factored over ℚ with t as one more variable (those factors hold in
# K[X] too, and the pieces are smaller), then each piece over K
function _kfactor_pieces(E::_Ext, f::Poly; gcd_method::Symbol = :auto)
    facs = Pair{Poly{SymNumber},Int}[]
    _kisconst(E, f) && return f, facs
    c, pieces = _factor_poly(_integer_scaled(f); gcd_method)
    # (f = l⁻¹ (l f), l the lcm of the denominators)
    l = reduce(lcm, (_denominator(q) for q in f.coefs); init = 1)
    unit = Poly{SymNumber}(Sym(c) / Sym(SymNumber(l)), E.G)
    for (p, m) in pieces
        if _kisconst(E, p)                      # t alone: into the unit
            for _ in 1:m; unit = _kmul(E, unit, p); end
        else
            u, fs = _kfactor(E, p)
            for _ in 1:m; unit = _kmul(E, unit, u); end
            append!(facs, [q => k * m for (q, k) in fs])
        end
    end
    unit, facs
end

function _factor_ext(ex::Sym, ext; gcd_method::Symbol = :auto)::Sym
    α, m = _extension_of(ext)
    iszero(ex) && return ZERO
    n, dn = numer_denom(_cancel(ex; gcd_method))
    iszero(n) && return ZERO
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, dn)) || return ex
    delete!(atoms, α)
    # (the leading variable the one printed first, x + im*y; not _lt's order, which is by
    # hash and differs between Julia versions, and here the factors depend on it)
    as = _display_sort(collect(atoms))
    ys = Sym[Sym(Symbol("_fx", k)) for k in eachindex(as)]
    t = Sym(:_fxt)
    D = Dict{Sym,Sym}(a => y for (a, y) in zip(as, ys))
    D[α] = t
    E = _Ext(Sym[ys; t], m)
    topoly(e) = _kred(E, Poly{SymNumber}(_replace_atoms(e, D), E.G))
    un, fn = _kfactor_pieces(E, topoly(n); gcd_method)
    ud, fd = _kfactor_pieces(E, topoly(dn); gcd_method)
    u = _kdiv(E, un, ud)
    # each factor back in ex's atoms, then the product (substituting into the product
    # would distribute a rational unit into a factor)
    back(p) = subs(Sym(p), t => α, (y => a for (y, a) in zip(ys, as))...)
    order(fs) = sort!([back(fm.first) => fm.second for fm in fs]; by = fm -> (fm.second, _nodes(fm.first), string(fm.first)))
    prod_of(c, fs) = foldl((r, fm) -> r * fm.first^fm.second, fs; init = Sym(c))
    if _deg_in_all(u, E.ti) == 0                       # a rational unit: as in _factor_sym
        c = u.coefs[1]
        return Sym(abs(c)) * (prod_of(c < N0 ? NM1 : N1, order(fn)) / prod_of(N1, order(fd)))
    end
    back(u) * (prod_of(N1, order(fn)) / prod_of(N1, order(fd)))
end
