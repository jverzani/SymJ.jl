# RootOf: a root of a polynomial as an object, where radicals do not say it (degree 5 and
# above) or are not wanted. Two meanings, as Maple's:
#
#   RootOf(p, x, k)  the k-th root of p, a number: p has rational coefficients, and its
#                    roots are counted with the real ones first, in increasing order, then
#                    the others by real part, then by the size of the imaginary part,
#                    the negative imaginary part before the positive (multiple roots
#                    repeated);
#   RootOf(p, x)     some root of p, not said which: an algebraic object, known only by
#                    p(α) = 0. p's coefficients may have symbols.
#
# The node is the function RootOf of p's coefficients, the highest degree first, and the
# index last (0 for some root): no bound variable, so substitution and free symbols need
# no care. An indexed root is stored against its minimal polynomial, the irreducible
# factor of p it belongs to, with its index among that factor's roots: equal roots are
# equal expressions. A rational root is the number, and a root of a quadratic factor is
# written with a square root.

const _ROOTVAR = Sym(:_Z)                              # the variable RootOf is printed with
_isrootof(e::Sym) = e.kind == FN && e.name === :RootOf
_rootof_index(e::Sym) = _toint(e.args[end].num)
# the coefficients, the constant first
_rootof_coefs(e::Sym) = reverse(e.args[1:(end-1)])
_rootof_poly(e::Sym, x::Sym) = (c = _rootof_coefs(e); _add_many(Sym[c[k] * x^(k - 1) for k in eachindex(c)]))

# p's coefficients in its one generator, the constant first
function _dense_coefs(P::Poly{C}) where {C}
    c = fill(ZERO, degree(P) + 1)
    for (m, q) in zip(P.monos, P.coefs)
        c[_exponent(m, P.layout, 1, 1)+1] = Sym(q)
    end
    c
end

# the roots of the squarefree polynomial with integer coefficients c (the constant first)
# to about 70 digits, a real root with imaginary part 0, in RootOf's order
function _ordered_roots(c::Vector{BigInt})
    setprecision(BigFloat, 256) do
        C = Complex{BigFloat}
        n = length(c) - 1
        m = C[C(a) / c[end] for a in c]
        z = _aberth(m, 1e-60)::Vector{C}
        dm = C[k * m[k+1] for k in 1:n]
        for k in eachindex(z)
            for _ in 1:10
                _check_deadline()
                d = evalpoly(z[k], dm)
                iszero(d) && break
                δ = evalpoly(z[k], m) / d
                z[k] -= δ
                abs(δ) <= big(2.0)^-240 * max(1, abs(z[k])) && break
            end
            abs(imag(z[k])) <= big(10.0)^-40 * max(1, abs(z[k])) && (z[k] = C(real(z[k])))
        end
        sort!(z; lt = _root_lt)
    end
end
function _root_lt(a::Complex{BigFloat}, b::Complex{BigFloat})
    ra, rb = iszero(imag(a)), iszero(imag(b))
    ra != rb && return ra
    ra && return real(a) < real(b)
    tol = big(10.0)^-30 * max(1, abs(a), abs(b))
    abs(real(a) - real(b)) > tol && return real(a) < real(b)
    abs(abs(imag(a)) - abs(imag(b))) > tol && return abs(imag(a)) < abs(imag(b))
    imag(a) < imag(b)
end

# the j-th root of the irreducible f (integer coefficients, positive leading coefficient)
function _rootof_node(f::Poly{SymNumber}, j::Int)
    c = _dense_coefs(f)
    n = length(c) - 1
    n == 1 && return -c[1] / c[2]
    if n == 2
        D = c[2]^2 - 4 * c[3] * c[1]
        return (-c[2] + (j == 1 ? -1 : 1) * sqrt(D)) / (2 * c[3])
    end
    _mkfn_node(:RootOf, Sym[reverse(c); Sym(j)])
end

"""
    SymJ.RootOf(p, x, k)
    SymJ.RootOf(p, x)

A root of the polynomial `p` in `x`, as an object. Not exported.

`RootOf(p, x, k)` is the `k`-th root, a number. `p` has rational coefficients; its roots
are counted with the real ones first, in increasing order, then the others by real part,
by the size of the imaginary part, and the negative imaginary part before the positive.
The result is kept against the root's minimal polynomial, so equal roots are equal:
`RootOf((x^5 - x - 1)*(x - 2), x, 1) == RootOf(x^5 - x - 1, x, 1)`. A rational root is
that number, and a root of a quadratic factor is written with a square root.
[`N`](@ref) and [`SymJ.evalf`](@ref) give its value, and
[`SymJ.minimal_polynomial`](@ref) its polynomial.

`RootOf(p, x)` is some root of `p`, not said which, as Maple's `RootOf`: known only by
`p(α) = 0`, and with no numeric value. The coefficients of `p` may have symbols.

Either may be given to [`factor`](@ref), [`gcd`](@ref), [`cancel`](@ref) and
[`apart`](@ref) as `extension` (the second when `p` is irreducible over the rationals).

```julia
r = SymJ.RootOf(x^5 - x - 1, x, 1)       # RootOf(_Z^5 - _Z - 1, 1), the real root
N(r)                                     # 1.1673039782614187
SymJ.RootOf(x^2 - 2, x, 1)               # -sqrt(2)
factor(x^5 - x - 1; extension = r)       # (x - r)*(a quartic in x and r)
SymJ.RootOf(x^3 + a*x + 1, x)            # RootOf(_Z^3 + a*_Z + 1)
```
"""
function RootOf(p, x::Sym, k::Integer)
    _isnamed(x) || throw(ArgumentError("RootOf: $x is not a symbol"))
    P = try
        Poly{SymNumber}(expand(Sym(p)), Sym[x])
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("RootOf: with an index, $p must be a polynomial in $x with rational coefficients"))
    end
    (all(isexact, P.coefs) && degree(P) >= 1) ||
        throw(ArgumentError("RootOf: with an index, $p must be a polynomial in $x with rational coefficients"))
    n = degree(P)
    1 <= k <= n || throw(ArgumentError("RootOf: the index $k is not in 1:$n"))
    _, facs = _factor_poly(_integer_scaled(P))
    found = Tuple{Complex{BigFloat},Int,Int}[]           # (root, factor, index within the factor)
    for (i, (f, m)) in enumerate(facs)
        zs = _ordered_roots(BigInt[big(_numerator(c.num)) for c in _dense_coefs(f)])
        for (j, z) in enumerate(zs), _ in 1:m
            push!(found, (z, i, j))
        end
    end
    sort!(found; lt = (u, v) -> _root_lt(u[1], v[1]))
    _, i, j = found[k]
    _rootof_node(facs[i].first, j)
end
function RootOf(p, x::Sym)
    _isnamed(x) || throw(ArgumentError("RootOf: $x is not a symbol"))
    P = Poly(expand(Sym(p)), x)
    degree(P) >= 1 || throw(ArgumentError("RootOf: $p has no $x"))
    if P isa Poly{SymNumber} && all(isexact, P.coefs)
        P = _integer_scaled(P)
        g = reduce(gcd, (big(_numerator(c)) for c in P.coefs))
        P = _scale(P, SymNumber((sign(P.coefs[1]) < 0 ? -1 : 1) // g))
    end
    c = _dense_coefs(P)
    length(c) == 2 && return -c[1] / c[2]
    _mkfn_node(:RootOf, Sym[reverse(c); ZERO])
end

# the value: the arguments are the node's, numbers (the integers as integers)
function _rootof_value(args...)
    k = Int(real(args[end]))
    k == 0 && throw(DomainError(k, "RootOf without an index is some root, not said which: it has no value"))
    all(a -> isinteger(real(a)) && iszero(imag(a)), args) || throw(DomainError(args, "RootOf: the coefficients are not integers"))
    z = _ordered_roots(BigInt[big(real(a) isa Integer ? real(a) : round(BigInt, real(a))) for a in reverse(args[1:(end-1)])])[k]
    T = any(a -> a isa Union{BigFloat,Complex{BigFloat}}, args) ? BigFloat : Float64
    iszero(imag(z)) && !any(a -> a isa Complex, args) ? T(real(z)) : Complex{T}(z)
end
register_function!(:RootOf; julia = _rootof_value)

_show_rootof(io::IO, x::Sym) = (k = _rootof_index(x);
    print(io, "RootOf(", sprint(_show, _rootof_poly(x, _ROOTVAR), 0), k == 0 ? "" : ", $k", ")"))
