# Factoring over a quadratic extension of the rationals, K = ℚ(α) with α² = d rational:
# ℚ(i), ℚ(√2), ... (factor's `extension` keyword).
#
# A polynomial over K is an ordinary Poly{SymNumber} whose last generator t stands for α,
# kept of degree at most 1 in t (reduced by t² = d). With a + bt ↦ a - bt for the
# conjugate, the norm N(p) = p p̄ is free of t, and dividing by c is multiplying by c̄ and
# dividing by N(c) over ℚ: so K[X] needs only the arithmetic of rational polynomials.
#
# Factoring is Trager's method. For squarefree f, the variables are shifted, x_k → x_k -
# s k α, until the norm g of the shifted f is squarefree over ℚ. Then g's irreducible
# factors over ℚ (the existing factor) are the norms of f's irreducible factors over K,
# and each of those is the gcd over K of the shifted f with a factor of g, shifted back.

struct _Ext
    G::Vector{Sym}             # the generators: x_1, …, x_n, t
    ti::Int                    # t's index (the last)
    t::Poly{SymNumber}
    T::Poly{SymNumber}         # t² - d
end
_Ext(G::Vector{Sym}, d::SymNumber) = _Ext(G, length(G), Poly{SymNumber}(G[end], G), Poly{SymNumber}(G[end]^2 - Sym(d), G))

_kred(E::_Ext, p::Poly) = iszero(p) ? p : divrem(p, E.T)[2]
_kmul(E::_Ext, a::Poly, b::Poly) = _kred(E, a * b)
_kconj(E::_Ext, a::Poly) = a - Poly{SymNumber}(Sym(2), E.G) * E.t * diff(a, E.G[E.ti])
_knorm(E::_Ext, a::Poly) = _kmul(E, a, _kconj(E, a))
_kdiv(E::_Ext, a::Poly, c::Poly) = divexact(_kmul(E, a, _kconj(E, c)), _knorm(E, c))
# a = c q in K[X]? (ok, q)
_kdivides(E::_Ext, a::Poly, c::Poly) = divides(_kmul(E, a, _kconj(E, c)), _knorm(E, c))
# no x_k in p: an element of K
_kisconst(E::_Ext, p::Poly) = all(i -> _deg_in_all(p, i) == 0, 1:(E.ti-1))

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
        g = _kgcd(E, g, c)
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

# gcd in K[X], normalized (_knormal): the recursive primitive remainder sequence of
# polygcd.jl's _gcd, with K's arithmetic; K is a field, so constants have gcd 1
function _kgcd(E::_Ext, a::Poly, b::Poly)
    iszero(a) && return _knormal(E, b)
    iszero(b) && return _knormal(E, a)
    (_kisconst(E, a) || _kisconst(E, b)) && return one(a)
    i = _mainvar(a, b)
    _deg_in(a, i) == 0 && return _kgcd(E, a, _kcontent(E, b, i))
    _deg_in(b, i) == 0 && return _kgcd(E, _kcontent(E, a, i), b)
    ca, cb = _kcontent(E, a, i), _kcontent(E, b, i)
    c = _kgcd(E, ca, cb)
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

# α for factor's `extension`: i or √d (d rational, not a square), as (α::Sym, d)
function _extension_of(ext)
    α = ext isa Complex && ext == im ? IM : ext isa Sym ? ext : nothing
    α === nothing && throw(ArgumentError("factor: extension must be im or a square root of a rational number, sqrt(Sym(2))"))
    d = α^2
    (d.kind == NUMBER && isexact(d.num) && α.kind != NUMBER) ||
        throw(ArgumentError("factor: extension must be im or a square root of a rational number, not $α"))
    α, d.num
end

# ex factored over ℚ(α): its numerator and denominator, the atoms other than α as
# variables (fresh symbols meanwhile: a shift of x must not reach into sin(x))
# f in K[X]: first factored over ℚ with t as one more variable (the fast modular methods;
# those factors hold in K[X] too), then each piece over K. The gcd over K is a plain
# remainder sequence, whose cost grows fast with the number of variables: a piece with
# more than maxvars of them is left as it is (a circuit's transfer function in ten
# symbols ran for an hour).
function _kfactor_pieces(E::_Ext, f::Poly, maxvars::Int; gcd_method::Symbol = :auto)
    facs = Pair{Poly{SymNumber},Int}[]
    _kisconst(E, f) && return f, facs
    c, pieces = _factor_poly(_integer_scaled(f); gcd_method)
    # (f = l⁻¹ (l f), l the lcm of the denominators)
    l = reduce(lcm, (_denominator(q) for q in f.coefs); init = 1)
    unit = Poly{SymNumber}(Sym(c) / Sym(SymNumber(l)), E.G)
    for (p, m) in pieces
        if _kisconst(E, p)                      # t alone: into the unit
            for _ in 1:m; unit = _kmul(E, unit, p); end
        elseif count(i -> _deg_in_all(p, i) > 0, 1:(E.ti-1)) > maxvars
            push!(facs, p => m)
        else
            u, fs = _kfactor(E, p)
            for _ in 1:m; unit = _kmul(E, unit, u); end
            append!(facs, [q => k * m for (q, k) in fs])
        end
    end
    unit, facs
end

# (the default, i among the coefficients: pieces with more variables stay as they are)
const _EXT_AUTO_MAXVARS = 3

function _factor_ext(ex::Sym, ext; gcd_method::Symbol = :auto, maxvars::Int = typemax(Int))::Sym
    α, d = _extension_of(ext)
    iszero(ex) && return ZERO
    n, dn = numer_denom(_cancel(ex; gcd_method))
    iszero(n) && return ZERO
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, dn)) || return ex
    delete!(atoms, α)
    as = sort!(collect(atoms); lt = _lt, rev = true)     # (the leading variable the one printed first: x + im*y)
    ys = Sym[Sym(Symbol("_fx", k)) for k in eachindex(as)]
    t = Sym(:_fxt)
    D = Dict{Sym,Sym}(a => y for (a, y) in zip(as, ys))
    D[α] = t
    E = _Ext(Sym[ys; t], d)
    topoly(e) = _kred(E, Poly{SymNumber}(_replace_atoms(e, D), E.G))
    un, fn = _kfactor_pieces(E, topoly(n), maxvars; gcd_method)
    ud, fd = _kfactor_pieces(E, topoly(dn), maxvars; gcd_method)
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
