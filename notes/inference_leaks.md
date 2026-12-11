# Inference leaks into SymJ from code outside it

## The problem

SymJ's methods call one another in one large cycle (`>` → `_sign_of_difference` →
simplify → solve → limit; see the load-time notes). Inferring any entry into that cycle
means inferring most of the package: minutes, at run time.

Julia's inference, at a call whose argument types it does not know (`f(::Any)`),
follows every method that could match, as long as there are at most 3 of them (the
default `max_methods`). So when SymJ adds a method to a Base function that has only one
or two methods of its own, code anywhere (Base, Pkg, the REPL) that calls that
function on a value of unknown type now infers into SymJ, and the first such call after
`using SymJ` stalls while that code is recompiled.

Found on Julia 1.13.5 (2026-12-11): Pkg's REPL prompt took ~3 min to first appear after
`using SymJ`. Path: `promptf` → reading Project.toml → `Base._replace_(::Any, …)` →
`floor(Int, ::Any)`, where Base has one method and SymJ added
`floor(::Type{T<:Integer}, ::Sym)`. Fixed by calling through `Base.inferencebarrier`
in that method (and `ceil`, `trunc`, `round` likewise): 182 s to 0.12 s. The barrier
on `_apply_float` (#227, dropped from Julia 1.13.5 on in #307) had been cutting this
path before.

## When adding a method to another module's function

If the function has few methods of its own (check
`length(methods(f, (Any,)))`, or the scan below), and the SymJ method can reach the
cycle (anything that simplifies, compares, solves or takes limits), make the method a
thin wrapper that calls through `Base.inferencebarrier(_impl)(args...)::T`. Stopping
inference costs a dynamic dispatch per call, nothing more.

How to check a reported stall: time the first call of the stalled function in a fresh
session with and without `using SymJ`, then find the path with SnoopCompile:
`tinf = @snoop_inference f()`, and walk `tinf.children` by `inclusive` time down to the
first frame in SymJ (script used: `~/julia/claude-scratch/pf/pf.jl`).

## Candidates (scan of 2026-12-11)

The scan widens each `Sym` argument of SymJ's methods on Base/LinearAlgebra functions to
`Any` and counts the methods that match: 77 of 606 match 3 or fewer. Not all are real
risks: a call reaches the SymJ method only where the other arguments' types match too,
and only methods whose bodies reach the cycle are costly. Most worth a look, as
signatures widened to `Any` (count of matching methods):

- `>(::Any, ::Real)`, `>(::Real, ::Any)`, `>=` likewise (2): `x > 0` on a value of
  unknown type is common, and SymJ's comparison is the entry of the cycle.
- `floor(::Any)`, `ceil(::Any)`, `trunc(::Any)` (2): the one-argument forms, still
  without a barrier.
- `ifelse(::Any, ::Any, ::Any)` (2).
- `hypot(::Any)`, `mod2pi(::Any)`, `reim(::Any)`, `secd`/`cscd`/`cotd(::Any)`,
  `cosc(::Any)` (2); `angle`, `cispi`, `sinc`, `clamp`, `acotd`/`acscd`/`asecd` (3).
- `\(::Any, ::Number)` (2), `gcd`/`lcm` with 3+ arguments (2).
- `replace(::Any, ::Rule)` (2; `replace` with a `Rule` is unlikely outside SymJ).

None of these has been seen to stall anything yet. The `floor(::Type, …)` methods still
show in the scan, since it counts methods and does not see the barrier.

Scan script (run with SymJ loaded):

```julia
using SymJ, LinearAlgebra
const S = SymJ.Sym
hassym(T) = T === S || (T isa DataType && any(p -> p isa Type && hassym(p), T.parameters)) ||
            (T isa Union && (hassym(T.a) || hassym(T.b)))
widen1(T) = hassym(T) ? Any : T
world = Base.get_world_counter(); seen = Set{Any}(); res = []
for (M, name) in [[(Base, n) for n in names(Base; all = true)];
                  [(LinearAlgebra, n) for n in names(LinearAlgebra; all = true)]]
    isdefined(M, name) || continue
    f = getfield(M, name); f isa Function || f isa Type || continue
    for m in methods(f)
        (m.module === SymJ || parentmodule(m.module) === SymJ) || continue
        m in seen && continue; push!(seen, m)
        sig = Base.unwrap_unionall(m.sig); sig isa DataType || continue
        ps = sig.parameters; any(hassym, ps[2:end]) || continue
        ms = Base._methods_by_ftype(Tuple{ps[1], map(widen1, ps[2:end])...}, -1, world)
        ms === nothing && continue
        length(ms) <= 3 && push!(res, (length(ms), string(m.sig), string(m.file, ":", m.line)))
    end
end
foreach(println, sort(res))
```
