# A time limit for long computations: `with_time_limit(f, seconds)` sets a deadline in a
# ScopedValue, so it reaches every nested call; SymJ's long loops (polynomial products and
# divisions, the gcd algorithms, expansion) call `_check_deadline()`, which throws
# `TimeLimitExceeded` once it has passed. Without a limit the deadline is Inf and a check
# is one comparison.

"""
    SymJ.TimeLimitExceeded(seconds)

Thrown when a computation runs past the time limit set by
[`SymJ.with_time_limit`](@ref) (or a `maxtime` keyword, as [`gcd`](@ref)'s). Not
exported.
"""
struct TimeLimitExceeded <: Exception
    seconds::Float64
end
Base.showerror(io::IO, err::TimeLimitExceeded) =
    print(io, "TimeLimitExceeded: the time limit of $(err.seconds) s was reached")

# (deadline as time(), the limit in seconds that set it)
const _DEADLINE = ScopedValue((Inf, Inf))

"""
    SymJ.with_time_limit(f, seconds)

Call `f()` with a time limit: SymJ's long computations (`cancel`, `gcd`, `expand`,
polynomial arithmetic, and what calls them, such as `simplify` or `solve`) throw
[`SymJ.TimeLimitExceeded`](@ref) once `seconds` have passed. The limit is checked
inside their loops, so it may be overshot by the time of one step. Limits nest: an inner
one cannot extend an outer one. Not exported.

Code that catches every error can turn the exception into a weaker answer instead (a
fallback taken as if the step had failed), so wrap the whole computation and treat the
exception as "no answer in time".

```julia
r = try
    SymJ.with_time_limit(2.0) do
        cancel(ex)
    end
catch err
    err isa SymJ.TimeLimitExceeded || rethrow()
    nothing
end
```
"""
function with_time_limit(f, seconds::Real)
    (seconds >= 0 && !isnan(seconds)) || throw(ArgumentError("with_time_limit: the limit must be a nonnegative number of seconds"))
    d = time() + Float64(seconds)
    d < _DEADLINE[][1] ? with(f, _DEADLINE => (d, Float64(seconds))) : f()
end

# f() under a limit of maxtime seconds (nothing: none), for the `maxtime` keywords
_within(f, maxtime) = maxtime === nothing ? f() : with_time_limit(f, maxtime)

@inline function _check_deadline()
    d, s = _DEADLINE[]
    d < Inf && time() >= d && throw(TimeLimitExceeded(s))   # (>=: a limit of 0 has passed, even within one tick of a coarse clock)
    nothing
end
