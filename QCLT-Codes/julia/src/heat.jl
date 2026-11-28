# Heat-equation envelope bound for QCLT-Sharp (Appendix B, Lemma `lem: envelope`):
#   nu      : smoothing scale parameter (paper symbol: \nu)
#   eps_idx : 100 * \epsilon in {0, 1, 2} for the terminal kernel p_0 - \epsilon d_y^4 p_0
#   B_tuple : (kbar1, kbar2, kbar3, kbar0, c_val)
#   E_tuple : (Wc, Sigma, L3_bar, two_kbar4, H_bar, H3_bar, xphi)
#
# Paper symbol correspondence:
#   PREF[(j, m)] bounds N_{j,b} with b = m / 100, S_eps(eps_idx) bounds S_\epsilon,
#   kbar7_bound bounds \bar k_7 (`eq: bound terminal`), and L_star_bound bounds
#   max(L_*, sqrt(9 nu^2 / 8 + 4 w^2 c)) in `eq: distance scalar` and `eq: scalar verified`.

@isdefined(Iv) || include(joinpath(@__DIR__, "interval.jl"))

const DATA = joinpath(@__DIR__, "..", "data")
const DEN = 400      # phase intervals of width 1/400
const NTH = 80       # theta grid points theta_i = i / 80 on [0, 1]
const CUTI = 64      # long-time bound used for eta <= 64/80 = 4/5

gfac(j::Integer) = Q(factorial(big(2 * j)), big(4)^j * factorial(big(j)))
const H1 = Iv(Q(399, 500))

"Upper bound of theta - theta^3 on [k/n, (k+1)/n]."
function rtmax(k::Integer, n::Integer)
    l = Q(k, n); h = Q(k + 1, n)
    3 * h * h <= 1 && return Iv(h - h^3)
    3 * l * l >= 1 && return Iv(l - l^3)
    2 / (3 * power(3, 1, 2))
end

function read_kernel_table()
    points = Dict{Tuple{Int,Int},Vector{BigInt}}(); cells = Dict{Tuple{Int,Int},Vector{BigInt}}()
    for line in eachline(joinpath(DATA, "signed_kernel_table.txt"))
        startswith(line, "#") && continue
        t = split(line); key = (parse(Int, t[1]), parse(Int, t[2])); v = parse.(BigInt, t[4:end])
        t[3] == "points" ? (points[key] = v) : (cells[key] = v)
    end
    pref = Dict{Tuple{Int,Int},Vector{BigInt}}()
    for (key, p) in points
        a = [p[1]]
        for c in cells[key]
            push!(a, max(a[end], c))
        end
        pref[key] = a
    end
    pref
end
"PREF[(j, m)][k + 1]: upper bound of N_{j, m/100}(tau) for all |tau| <= k/400."
const PREF = read_kernel_table()

const PI_IV = Iv(big"3141592653589793238462643", big"3141592653589793238462644")
const P0 = 1 / power(2 * PI_IV, 1, 2)

"Upper bound of the terminal smoothing constant S_epsilon for epsilon = eps_idx / 100 (`eq: kernel norms`)."
function S_eps(eps_idx::Int)
    get!(tls_cache(:smooth_cache, Int, Iv), eps_idx) do
        eps_idx == 0 && return H1
        eps_val = Q(eps_idx, 100); y0 = Q(14, 5)
        eps_val * (y0 * y0 - 3) * (1 + y0 * y0) <= 1 || error("S_eps")
        neg = Iv(0); dy = Q(1, 200)
        for i in 0:(Int(floor((8 - y0) / dy)) - 1)
            l = y0 + i * dy; h = l + dy
            neg = neg + dy * imax(Iv(0), Iv(eps_val * (h^3 - 3 * h) - h / (1 + h * h))) * P0 * iexp(-l * l / 2)
        end
        neg = neg + (eps_val * 63) * P0 * iexp(-32)
        upper(2 * P0 + (2 * eps_val) * P0 + 4 * neg)
    end
end

function chord(j::Int, t::Rat, k::Int)
    (0 <= t <= 2 && 0 <= k < length(PREF[(j, 0)])) || error("chord")
    l = min(1, Int(floor(t))); u = t - l
    x = (1 - u) * PREF[(j, l)][k + 1] + u * PREF[(j, l + 1)][k + 1]
    cld(numerator(x), denominator(x))
end
function N_theta(j::Int, eps_idx::Int, i::Int, k::Int)
    get!(tls_cache(:theta_cache, NTuple{4,Int}, BigInt), (j, eps_idx, i, k)) do
        l = Q(i, NTH); h = Q(i + 1, NTH)
        max(chord(j, eps_idx * l^4, k), chord(j, eps_idx * h^4, k))
    end
end
const THMAX = [rtmax(i, NTH).h for i in 0:(NTH - 1)]
const BLUR = [upper(H1 * Q(i, NTH) / (1 + power(1 - Q(i, NTH)^2, 1, 2))) for i in 0:CUTI]
const N30 = Iv(PREF[(3, 0)][1], PREF[(3, 0)][1])

"Analytic upper bound of N_{j,0}(tau) for |tau| <= t (`eq: kernel second`)."
analytic(j::Int, t::Rat) = power((Q(22, 7) * gfac(j)^2) * (Q(4 * j - 1, 4 * j - 2) + (9 * (j + Q(1, 2))) * Iv(t)^2), 1, 4)

pt(a::BigInt) = Iv(a, a)

"Cell-wise kernel norms, suffix integrals, and phase averages; returns nothing if a phase leaves the table."
function prepare(nu::Rat, kbar0::Iv, eps_idx::Int)
    R = upper(kbar0 / nu)
    ks = [Int(cld(DEN * R.h * t, S * S)) for t in THMAX]
    maximum(ks) > 48 && return nothing
    norms = Dict{Int,Vector{BigInt}}()
    for j in 2:5
        norms[j] = [N_theta(j, eps_idx, i - 1, ks[i]) for i in 1:NTH]
    end
    norms[6] = [upper(analytic(6, Q(ks[i], DEN)) + (Q(eps_idx, 100) * Q(i, NTH)^4) * analytic(10, Q(ks[i], DEN))).h for i in 1:NTH]
    suffix = Dict{Int,Vector{BigInt}}()
    for j in 3:6
        arr = zeros(BigInt, NTH + 1)
        for i in (NTH - 1):-1:0
            wj = Q(big(i + 1)^(j - 2) - big(i)^(j - 2), (j - 2) * big(NTH)^(j - 2))
            arr[i + 1] = arr[i + 2] + cld(norms[j][i + 1] * numerator(wj), denominator(wj))
        end
        suffix[j] = arr
    end
    phase = BigInt[]
    for i in 1:NTH
        k = ks[i]
        push!(phase, k == 0 ? norms[2][i] : cld(sum(N_theta(2, eps_idx, i - 1, j) for j in 1:k), big(k)))
    end
    norms, suffix, phase
end

function terminal_overlap(eps_idx::Int)
    get!(tls_cache(:overlap_cache, Int, Iv), eps_idx) do
        eps_val = Q(eps_idx, 100); total = Iv(0)
        abslow(x::Iv) = (v = max(big(0), x.l, -x.h); Iv(v, v))
        for i in 0:199
            y = interval(Q(i, 50), Q(i + 1, 50))
            h5 = y^5 - 10 * y^3 + 15 * y
            h6 = y^6 - 15 * y^4 + 45 * y^2 - 15
            f = y - eps_val * h5; g = y * y - 1 - eps_val * h6
            total = total + Q(1, 25) * P0 * iexp(-Q(i + 1, 50)^2 / 2) * imin(abslow(f), abslow(g))
        end
        lower(total)
    end
end

function read_joint_table()
    tab = Dict{Int,Vector{BigInt}}()
    for line in eachline(joinpath(DATA, "joint_terminal_table.txt"))
        startswith(line, "#") && continue
        t = split(line); tab[parse(Int, t[1])] = parse.(BigInt, t[2:end])
    end
    tab
end
const JOINT_TABLE = read_joint_table()

ceil_sqrt(n::BigInt) = (a = isqrt(n); a + (a * a < n ? 1 : 0))
"Upper bounds of int p_0 sqrt((1-t)^2 f^2 + t^2 g^2) at t = j/64, f = H1 - eps H5, g = H2 - eps H6."
function build_joint_table(eps_idx::Int)
    eps_val = Q(eps_idx, 100)
    f = Rat[0, 1 - 15 * eps_val, 0, 10 * eps_val, 0, -eps_val]; g = Rat[-1 + 15 * eps_val, 0, 1 - 45 * eps_val, 0, 15 * eps_val, 0, -eps_val]
    function mul(p, q)
        c = fill(Q(0), length(p) + length(q) - 1)
        for i in eachindex(p), j in eachindex(q)
            c[i + j - 1] += p[i] * q[j]
        end
        c
    end
    avg_poly(p, l, h) = sum(p[i] * (h^i - l^i) / i / (h - l) for i in eachindex(p))
    ff = mul(f, f); gg = mul(g, g); n = 64; dy = Q(1, 100)
    rows = Tuple{BigInt,BigInt,BigInt}[]
    for i in 0:799
        l = i * dy; h = l + dy
        af = avg_poly(ff, l, h); ag = avg_poly(gg, l, h)
        push!(rows, (upper((2 * dy) * P0 * iexp(-l * l / 2)).h, cld(numerator(af) * S, denominator(af)), cld(numerator(ag) * S, denominator(ag))))
    end
    p = upper(P0 * iexp(-32)); mom = Iv[upper(p / 8), p]
    for j in 2:6
        push!(mom, upper(big(8)^(j - 1) * p + (j - 1) * mom[j - 1]))
    end
    tailsum(c) = begin
        s = Iv(0)
        for i in eachindex(c)
            s = s + abs(c[i]) * mom[i]
        end
        upper(2 * s)
    end
    tf = tailsum(f); tg = tailsum(g)
    out = BigInt[]
    for j in 0:n
        tot = big(0)
        for (weight, fc, gc) in rows
            cap = cld(big(n - j)^2 * fc + big(j)^2 * gc, big(n)^2)
            tot += cld(weight * ceil_sqrt(cap * S), S)
        end
        tot += cld((n - j) * tf.h + j * tg.h, big(n))
        push!(out, tot)
    end
    out
end

function direct_joint(A::Iv, B::Iv, eps_idx::Int)
    A = upper(A); B = upper(B); d = A.h + B.h
    d == 0 && return Iv(0)
    tab = JOINT_TABLE[eps_idx]; n = length(tab) - 1
    t = Q(B.h * n, d); j = min(n - 1, Int(floor(t))); r = t - j
    x = (1 - r) * tab[j + 1] + r * tab[j + 2]
    c = cld(numerator(x), denominator(x))
    v = cld(d * c, S)
    Iv(v, v)
end

"Upper bound of the joint terminal correlation kbar_7 (`eq: bound terminal`)."
function kbar7_bound(nu::Rat, kbar1::Iv, kbar2::Iv, c_val::Iv, Sigma::Iv, H_bar::Iv, xphi::Iv, b4::Iv, eps_idx::Int)
    n1 = pt(PREF[(1, eps_idx)][1]); n2 = pt(PREF[(2, eps_idx)][1]); eps_val = Q(eps_idx, 100)
    A = upper(c_val * Sigma * power(xphi, 1, 2) / nu); B = upper(2 * c_val * Sigma * b4 * H_bar / nu^2)
    naive = upper(kbar1 / nu * n1 + kbar2 / (2 * nu^2) * n2)
    overlap = upper(A * n1 + B * n2 - (2 - SQ2) * terminal_overlap(eps_idx) * imin(A, B))
    gauss = upper(power(A * A * (1 + 120 * eps_val * eps_val) + B * B * (2 + 720 * eps_val * eps_val), 1, 2))
    jt = upper(imin(naive, imin(overlap, gauss)))
    upper(imin(jt, direct_joint(A, B, eps_idx)))
end

"""
Upper bound of max(L_*, sqrt(9 nu^2 / 8 + 4 w^2 c)) in `eq: scalar verified`.
`B_tuple` = (kbar1, kbar2, kbar3, kbar0, c_val),
`E_tuple` = (Wc, Sigma, L3_bar, two_kbar4, H_bar, H3_bar, xphi).
Returns nothing if a phase leaves the kernel table.
"""
function L_star_bound(nu::Rat, B_tuple::NTuple{5,Iv}, E_tuple::NTuple{7,Iv}, eps_idx::Int, w::Iv, b4::Iv)
    kbar1, kbar2, kbar3, kbar0, c_val = map(upper, B_tuple)
    Wc, Sigma, L3_bar, two_kbar4, H_bar, H3_bar, xphi = map(upper, E_tuple)
    result = prepare(nu, kbar0, eps_idx)
    result === nothing && return nothing
    norms, suffix, phase = result
    N = NTH
    H3 = kbar3 / nu; H4 = (kbar2 / 2 + 2 * kbar0 * kbar1) / nu^2; H5 = kbar0 * kbar2 / nu^3
    coeffs = Dict(3 => two_kbar4 / (2 * nu), 4 => Wc * L3_bar / (2 * nu^2), 5 => c_val * Sigma * L3_bar / (2 * nu^3), 6 => c_val * Sigma * L3_bar * kbar0 / nu^4)
    base = kbar7_bound(nu, kbar1, kbar2, c_val, Sigma, H_bar, xphi, b4, eps_idx) + nu * S_eps(eps_idx)
    corr(i) = begin
        s = Iv(0)
        for j in 3:6
            s = s + coeffs[j] * pt(suffix[j][i + 1])
        end
        s
    end
    tail = Vector{Iv}(undef, N)
    for a in (N - 1):-1:1
        aa = Q(a, N)
        boundary = c_val * Sigma * L3_bar * aa^3 / (2 * nu^3) * pt(norms[3][a])
        cost = upper(boundary + H3 * pt(suffix[3][a + 1]) - corr(a))
        tail[a] = a == N - 1 ? cost : imin(cost, tail[a + 1])
    end
    out = Iv(0)
    for i in 0:(CUTI - 1)
        l = Q(i, N); h = Q(i + 1, N)
        nn = Dict(j => pt(norms[j][i + 1]) for j in 2:6); nphase = pt(phase[i + 1])
        v = base + kbar0 * (1 - l * l) * nphase + H4 * pt(suffix[4][i + 1]) + H5 * pt(suffix[5][i + 1])
        slope = H4 * l * nn[4] + H5 * l * l * nn[5] + 2 * kbar0 * l * nphase
        bl = nu * (BLUR[i + 1] + (Q(eps_idx, 100) * l^3) * N30); bh = nu * (BLUR[i + 2] + (Q(eps_idx, 100) * h^3) * N30)
        a = upper(v + H3 * pt(suffix[3][i + 1]) + imax(bl, bh - (slope + H3 * nn[3]) / N))
        s2 = Iv(0)
        for j in 3:6
            s2 = s2 + coeffs[j] * l^(j - 3) * nn[j]
        end
        b = upper(v + tail[i + 1] + corr(i) + imax(bl, bh - (slope + s2) / N))
        out = imax(out, imin(a, b))
    end
    short = upper(power(Q(9, 8) * nu * nu + 4 * w * w * c_val, 1, 2))
    upper(imax(out, short))
end
