# Outward-rounded interval arithmetic in fixed point, for the certificate of the constant
# in the quantitative central limit theorem (paper QCLT-Sharp).
#
# An interval is a pair of integers (l, h) that stands for [l / S, h / S] with S = 10^24.
# Every operation rounds the lower endpoint down and the upper endpoint up, so the result
# contains the exact result for every choice of the arguments in their intervals.
# Rational numbers are exact (Rational{BigInt}) until they enter an interval operation.

const S = big(10)^24

const Rat = Rational{BigInt}
Q(a, b = 1) = BigInt(a) // BigInt(b)

"Largest integer k with k / S <= x."
fl(x::Rat) = fld(numerator(x) * S, denominator(x))
fl(x::Integer) = BigInt(x) * S
"Smallest integer k with k >= a / b (b > 0)."
cdiv(a::BigInt, b::BigInt) = cld(a, b)

struct Iv
    l::BigInt
    h::BigInt
    function Iv(l::BigInt, h::BigInt)
        l <= h || error("empty interval")
        new(l, h)
    end
end

const IV_SMALL = ntuple(i -> Iv(BigInt(i - 1) * S, BigInt(i - 1) * S), 17)
Iv(a::Iv) = a
Iv(a::Rat) = Iv(fl(a), -fl(-a))
Iv(a::Integer) = (0 <= a <= 16) ? IV_SMALL[Int(a) + 1] : Iv(BigInt(a) * S, BigInt(a) * S)
rat(x::Rat) = x
rat(x::Integer) = BigInt(x) // 1
"Interval that contains the rational interval [a, b]. (Iv(l, h) with two integers takes the raw endpoints.)"
interval(a::Union{Rat,Integer}, b::Union{Rat,Integer}) = Iv(fl(rat(a)), -fl(-rat(b)))

const Num = Union{Iv,Rat,Integer}

Base.:+(a::Iv, b::Iv) = Iv(a.l + b.l, a.h + b.h)
Base.:-(a::Iv) = Iv(-a.h, -a.l)
Base.:-(a::Iv, b::Iv) = a + (-b)
function Base.:*(a::Iv, b::Iv)
    v1 = a.l * b.l; v2 = a.l * b.h; v3 = a.h * b.l; v4 = a.h * b.h
    Iv(fld(min(v1, v2, v3, v4), S), cld(max(v1, v2, v3, v4), S))
end
function Base.:/(a::Iv, b::Iv)
    (b.l > 0 || b.h < 0) || error("division by an interval that contains 0")
    a * Iv(fld(S * S, b.h), cld(S * S, b.l))
end
for op in (:+, :-, :*, :/)
    @eval Base.$op(a::Iv, b::Union{Rat,Integer}) = $op(a, Iv(b))
    @eval Base.$op(a::Union{Rat,Integer}, b::Iv) = $op(Iv(a), b)
end
function Base.:^(a::Iv, n::Integer)
    n >= 0 || error("negative power")
    v = Iv(1)
    while n != 0
        if isodd(n)
            v = v * a
        end
        n = n ÷ 2
        if n != 0
            a = a * a
        end
    end
    v
end

"Largest integer x with x^n <= a (a >= 0)."
function iroot(a::BigInt, n::Int)
    (a >= 0 && n >= 1) || error("iroot")
    (a < 2 || n == 1) && return a
    x = big(1) << cld(ndigits(a, base = 2), n)
    while true
        y = fld((n - 1) * x + fld(a, x^(n - 1)), n)
        if y >= x
            (x^n <= a < (x + 1)^n) || error("iroot failed")
            return x
        end
        x = y
    end
end

"Interval for a^(n/d), a >= 0."
function power(a::Num, n::Integer, d::Integer = 1)
    a = Iv(a)
    (a.l >= 0 && n >= 0 && d > 0) || error("power")
    g = gcd(n, d); n = Int(n ÷ g); d = Int(d ÷ g)
    n == 0 && return Iv(1)
    function endpoint(v::BigInt, up::Bool)
        num = v^n * S^max(d - n, 0); den = S^max(n - d, 0)
        x = iroot(fld(num, den), d)
        x + ((up && x^d * den < num) ? 1 : 0)
    end
    Iv(endpoint(a.l, false), endpoint(a.h, true))
end
power(a::Num, r::Rat) = power(a, numerator(r), denominator(r))

@inline function tls_cache(key::Symbol, ::Type{K}, ::Type{V}) where {K,V}
    tls = task_local_storage()
    d = get(tls, key, nothing)
    if d === nothing
        d = Dict{K,V}()
        tls[key] = d
    else
        d = d::Dict{K,V}
        length(d) > 2048 && empty!(d)
    end
    return d::Dict{K,V}
end

function exp_point(x::BigInt)
    cache = tls_cache(:exp_cache, BigInt, Iv)
    haskey(cache, x) && return cache[x]
    local out::Iv
    if x < 0
        out = 1 / exp_point(-x)
    elseif x > 4 * S
        out = iexp(Iv(x, x) / 2)^2
    else
        a = Iv(x, x); term = Iv(1); v = term
        for n in 1:50
            term = term * a / n
            v = v + term
        end
        rem = term * a / 51 / (1 - a / 52)
        out = Iv(v.l, v.h + rem.h)
    end
    cache[x] = out
    out
end
"Interval for exp(a)."
function iexp(a::Num)
    a = Iv(a)
    Iv(exp_point(a.l).l, exp_point(a.h).h)
end

"Interval for log(x), 1 <= x <= 2."
function log_unit(x::Num)
    x = Iv(x)
    (S <= x.l <= x.h <= 2 * S) || error("log_unit")
    z = (x - 1) / (x + 1); term = z; v = Iv(0)
    for j in 0:59
        v = v + term / (2 * j + 1)
        term = term * z * z
    end
    rem = 2 * term / (121 * (1 - z * z))
    Iv(2 * v.l, 2 * v.h + rem.h)
end
const LN2 = log_unit(2)
function logint(n::Integer)
    k = ndigits(n, base = 2) - 1
    log_unit(Q(n, big(2)^k)) + k * LN2
end

imin(a::Iv, b::Iv) = Iv(min(a.l, b.l), min(a.h, b.h))
imax(a::Iv, b::Iv) = Iv(max(a.l, b.l), max(a.h, b.h))
"Point interval at the upper endpoint."
upper(x::Num) = (y = Iv(x); Iv(y.h, y.h))
"Point interval at the lower endpoint."
lower(x::Num) = (y = Iv(x); Iv(y.l, y.l))
"The upper endpoint as an exact rational number."
hrat(x::Iv) = x.h // S
lrat(x::Iv) = x.l // S

const SQ2 = power(2, 1, 2)
const SQ5 = power(5, 1, 2)
const SQ15 = power(Q(3, 2), 1, 2)
const FIFTH = power(5, 1, 4)
const KAPPA = power((SQ5 - 1) / 2, 1, 2)
