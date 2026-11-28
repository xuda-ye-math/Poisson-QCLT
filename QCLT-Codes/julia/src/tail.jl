# Case 8 (tail regime log(alpha) > 14) for QCLT-Sharp (Lemmas `lem: T1 tail`, `lem: T3`, Theorem `thm: scalar`):
#   For n = 33, ..., 84 the interval (n-5)/2 < log(alpha) <= (n-4)/2 uses exponent p_alpha = 2n,
#   and log(alpha) > 40 is bounded uniformly at n = 85.
#   Fixed tail constants: b3 <= 7/8, b4, b5 <= 751/1000, kappa_t < 23/10, q0 = 23/10, q1 = 17/10,
#   epsilon = 0, and smoothing scale nu = c_n * M_star.

@isdefined(coefficients) || include(joinpath(@__DIR__, "coefficients.jl"))
@isdefined(L_star_bound) || include(joinpath(@__DIR__, "heat.jl"))

const H2 = Iv(Q(121, 125))
const COEFF = Dict(2 => (Q(57, 16), Q(945, 8), Q(32805, 16)), 3 => (Q(225, 32), Q(6237, 16), Q(280665, 32)),
    4 => (Q(1467, 64), Q(54675, 32), Q(2985255, 64)), 5 => (Q(12735, 128), Q(592515, 64), Q(37889775, 128)))
const SQPI2 = power(Q(11, 7), 1, 2)

"Analytic upper bound of N_{j,0}(tau) from second and fourth moments (`eq: kernel second`--`eq: kernel fourth`)."
function kernel(j::Int, t2, t4)
    a = gfac(j); b = j * j * gfac(j - 1) - 2 * j * a + gfac(j + 1); c0, c2, c4 = COEFF[j]
    m4 = c0 + c2 * t2 + c4 * t4
    centered = power(Q(22, 7) * a * (b + 9 * t2 * (gfac(j + 2) - gfac(j + 1)^2 / a)), 1, 4)
    quart = power(SQPI2 * Q(2, 3) * a * power(3 * m4 / a, 1, 4), 1, 2)
    imin(centered, quart)
end
kmoment(k::Int, m::Int) = (k + 1) * sum(Q((-1)^i * binomial(2 * m, i), k + 2 * m + 2 * i + 1) for i in 0:(2 * m))
const MOM = Dict(k => (kmoment(k, 1), kmoment(k, 2)) for k in 0:2)
const H20 = power(SQPI2 * (gfac(2) + COEFF[2][1] / 16), 1, 2)
const TABLE21 = Dict(2 => (9817, 9817, 9808, 9808, 9810, 9846, 9900, 9979, 10075, 10180, 10309, 10435),
    3 => (15350, 15367, 15373, 15399, 15461, 15562, 15704, 15891, 16100, 16323, 16566, 16814))
function direct(j::Int, t::Iv)
    k = max(1, Int(cld(100 * t.h, S)))
    k <= 12 ? Iv(Q(maximum(TABLE21[j][1:k]), 10000)) : kernel(j, t * t, t^4)
end
function read_gaussian_table()
    tab = Dict{Int,Vector{BigInt}}()
    for line in eachline(joinpath(DATA, "gaussian_kernel_table.txt"))
        startswith(line, "#") && continue
        t = split(line); tab[parse(Int, t[1])] = parse.(BigInt, t[2:end])
    end
    tab
end
const GTAB = read_gaussian_table()
function fine(j::Int, t::Iv)
    cells = GTAB[j]
    k = max(1, Int(cld(1000 * t.h, S)))
    k > length(cells) && return kernel(j, t * t, t^4)
    v = maximum(cells[1:k]); Iv(v, v)
end

"Analytic upper bound of max(sup_{eta <= 4/5} L(eta, eta), sqrt(9 nu^2 / 8 + 4 w^2 c)) / M_star at epsilon = 0."
function tail_envelope(c_n, M_star::Iv, case)
    K1, K2, J, A, c_val = map(upper, case); M_star = lower(M_star); cn = Iv(c_n); cn.l > 0 || error("tail_envelope")
    R = (A / cn)^2
    avg(j, k) = (m = MOM[k]; kernel(j, R * m[1], R * R * m[2]) / (k + 1))
    c0_, c2, c4 = COEFF[2]
    h20 = (c2 * R / 48 + c4 * R * R / 80).h <= fl(gfac(2) + c0_ / 16) ? H20 : kernel(2, Q(4, 27) * R, (Q(4, 27) * R)^2)
    tau_max = 2 * A / cn / (3 * power(3, 1, 2))
    h20 = imin(h20, direct(2, tau_max))
    (A / cn).h <= fl(Q(1, 4)) && (h20 = imin(h20, Iv(Q(9817, 10000))))
    s = Iv(0)
    for k in 0:63
        s = s + fine(2, tau_max * Q(k + 1, 64))
    end
    h20 = imin(h20, s / 64)
    s = Iv(0)
    for k in 0:63
        s = s + fine(3, A / cn * rtmax(k, 64))
    end
    h3 = imin(avg(3, 0), s / 64)
    h3.l >= fl(Q(3, 2)) || error("h3")
    slope = Q(4, 5) * imax(Iv(0), Q(5, 8) * H1 * cn - Q(3, 2) * J / cn)
    lng = H1 * K1 / cn + H2 * K2 / (2 * cn * cn) + H1 * cn + A * h20 + (K2 / (2 * cn * cn) + 2 * A * K1 / (cn * cn)) * avg(4, 1) + J / cn * h3 + A * K2 / cn^3 * avg(5, 2) + slope
    imax(lng, power(Q(9, 8) * cn * cn + 4 * c_val / (M_star * M_star), 1, 2))
end

# Fixed tail parameters (Lemmas `lem: T1 tail` and `lem: T3`)
const TAIL_B3 = Q(7, 8); const TAIL_B45 = Iv(Q(751, 1000)); const TAIL_KAPPA = Q(23, 10)
const TAIL_Q0 = Q(23, 10); const TAIL_Q1 = Q(17, 10)
const TAIL_EXP = Q(3, 7)

function tail_prerequisites()
    (CB * power(Q(2, 3) * TAIL_B45 * TAIL_B3, 1, 2)).h < fl(TAIL_KAPPA) || error("ell")
    iexp(-14).h < fl(Q(1, 20000)) || error("exp(-14)")
    (Q(3, 2) + Q(1, 20000)) / 2 < Q(751, 1000) || error("b4/b5")
    ((3 + SQ5) / 6).h < fl(TAIL_B3) || error("b3")
    (9 * TAIL_KAPPA / SQ2).h < fl(15) || error("15")
    for b in (TAIL_Q0, TAIL_Q1)
        10 * (6 * b * TAIL_B3 + 4) <= 81 * b * b * TAIL_B3 * TAIL_B3 || error("block")
        Vb = (6 * b * TAIL_B3 + 4) / (81 * b * b * TAIL_B3 * TAIL_B3)
        D10 = prod(big(j * j + 1) for j in 3:10)
        (power(Vb, 8, 9) * power(Iv(D10), 1, 9)).h <= iexp(Q(14, 9)).l || error("fourth moment of a block")
    end
    bh = Q(4); Nh = 8; ah = iexp(Q(1, 2) - bh)
    D = prod(big(j * j + 1) for j in 3:Nh)
    kappa_t = bh * TAIL_B3 * power(power(2 * TAIL_B45 * (1 + ah)^2 / (81 * bh * bh * TAIL_B3 * TAIL_B3), Nh - 2, Nh - 1) * power(Iv(D), 1, Nh - 1), 1, 4) * (1 + iexp((Q(1, 2) - bh) * TAIL_EXP) / (1 - iexp(-bh * TAIL_EXP)))
    kappa_t.h < fl(TAIL_KAPPA) || error("kappa_t")
    kappa_t
end

"Normalized tail correlation bounds (kbar1_t/M_star^2, kbar2_t/M_star^3, kbar3_t/M_star^2, kbar0_t/M_star, 1)."
function tail_bounds(n::Int, M_star::Iv, x_lo::Rat, x_hi::Union{Rat,Nothing})
    p = 2 * n; d = Q(n - 1, n); b3 = TAIL_B3; b45 = TAIL_B45; kappa = TAIL_KAPPA
    function blk(q)
        base = 6 * q * b3 + 2 * (1 + iexp(Q(1, 2) - q))
        U = x_hi !== nothing ? power(base, p - 4, 2 * p) : power(base, 1, 2)
        B = imax(Iv(1), power(3 * q * FIFTH * b3, 4, p))
        bf = x_hi !== nothing ? imax(Iv(1), power(q * SQ2 * b3 / kappa, 4, p) * iexp(4 * TAIL_EXP * x_hi / p)) : imax(Iv(1), power(q * SQ2 * b3 / kappa, 4, p)) * iexp(TAIL_EXP)
        U, B, bf
    end
    U0, B0, bf0 = blk(TAIL_Q0); U1, B1, bf1 = blk(TAIL_Q1)
    varsigma = iexp((Q(1, 2) - TAIL_Q0) * d) / (1 - iexp(-TAIL_Q1 * d)); UB = U0 * B0 + U1 * B1 * varsigma; Ubf = U0 * bf0 + U1 * bf1 * varsigma
    bb = b45 * power(b45, p - 4, 2 * p); aa = power(b45, p - 2, p); sb = power(b45, 1, 2)
    K1 = SQ2 * sb * UB / (M_star * M_star); K2 = 4 * SQ2 * bb * UB / (M_star * M_star)
    gain = iexp(-Q(5, 3) * x_lo / p)
    J = power(2, 2, p) * 2 * SQ2 * Ubf * bb * gain + K1
    (K1, K2, J, aa, Iv(1))
end

function tail_finite(n::Int)
    l = Q(n - 5, 2); h = Q(n - 4, 2); p = 2 * n
    M_fn(x) = power(9 / SQ2 * TAIL_KAPPA * iexp((1 - TAIL_EXP) * x), 4, p) * gp(p)
    M_star = lower(M_fn(l)); ratio = imax(M_fn(l) / (1 + l), M_fn(h) / (1 + h))
    ratio, M_star, tail_bounds(n, M_star, l, h)
end

function tail_infinite(n::Int)
    l = Q(n - 5, 2); p = 2 * n
    a = Iv(1) - LN2 + Q(1, 4) + 2 * logint(15) - 4 * (1 - TAIL_EXP)
    (a + logint(n) / 2).l > fl(Q(1, 2)) || error("tail_infinite")
    ratio = Q(2 * n, n - 3) * iexp(-TAIL_EXP + (a + logint(n) / 2) / n)
    M_star = lower(gp(p))
    ratio, M_star, tail_bounds(n, M_star, l, nothing)
end

function main_tail()
    target = length(ARGS) >= 1 ? prat(ARGS[1]) : Q(25, 2)
    kappa_t = tail_prerequisites()
    println("prerequisites of the tail hold; kappa_t = ", Float64(hrat(kappa_t)))
    worst = big(0); bad = 0; rows = 0
    for line in eachline(joinpath(DATA, "tail.txt"))
        startswith(line, "#") && continue
        t = split(line); n = parse(Int, t[1]); c = parse(Int, t[2]); v = parse(BigInt, t[3])
        rows += 1; n == 32 + rows || error("intervals of the tail")
        ratio, M_star, cs = n < 85 ? tail_finite(n) : tail_infinite(n)
        actual = (ratio * tail_envelope(Q(c, 100), M_star, cs)).h
        worst = max(worst, actual)
        if actual != v || actual >= fl(target)
            bad += 1; println("FAIL interval n = ", n, ": ", actual, " recorded ", v)
        end
    end
    rows == 53 || error("53 intervals expected")
    println("intervals ", rows, ", failures ", bad, ", largest bound ", worst, " / 10^24 = ", Float64(worst // S))
    bad == 0 || exit(1)
    println("PASS: the tail x > 14 is below ", target)
end

abspath(PROGRAM_FILE) == @__FILE__() && main_tail()
