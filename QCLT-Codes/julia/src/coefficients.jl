# Cell coefficient bounds for QCLT-Sharp-12 (Appendices C--D):
#   x = log(alpha) in [x_lo, x_hi],  x_c in [xc_lo, xc_hi],  omega in [om_lo, om_hi],
#   energy ratio x_phi / e_bar in [e_lo, e_hi],
#   parameters (p0, p1, q0, q1).
#
# Paper symbol correspondence (Table `tab: map` in QCLT-Sharp-12):
#   inv_a, a0, a1, a4, a5, a6    : geometry constants (src/geometry.jl)
#   kbar, lbar, qstar, D_cap, M_n: scalar moment bounds (Lemma `lem: moments`)
#   ebar, xphi, e_even, e_odd    : even/odd L^2 bounds of P (Lemma `lem: parts`)
#   ell_bar                      : L^4 bound of P (Lemma `lem: ell`)
#   H_bar, H_even, H_odd, H3_bar, L3_bar : L^2 bounds of h, Q, Q~ (Lemmas `lem: H`, `lem: third and means`)
#   V_block, B_block, gamma_q, y_q, yc_q, pi_qn, Sigma, Upsilon_qg : block & correlation bounds
#   kbar0 = M0*A, kbar1 = M0^2*K1, kbar2 = M0^3*K2, kbar3 = M0^2*(Jsrc + K1),
#   kbar4 = two_kbar4 / 2, kbar5 = Wc * L3_bar / 2, kbar6 = c0 * Sigma * L3_bar.

@isdefined(geom) || include(joinpath(@__DIR__, "geometry.jl"))

const CB = Q(3436071, 1000000)
const CAPDATA = joinpath(@__DIR__, "..", "data", "moment_caps.txt")
prat(s) = (t = split(s, "/"); length(t) == 1 ? Q(parse(BigInt, t[1])) : Q(parse(BigInt, t[1]), parse(BigInt, t[2])))

function read_caps()
    cap = Dict{Tuple{Int,Rat},Rat}(); loc = Tuple{Int,Rat,Rat,Rat}[]
    for line in eachline(CAPDATA)
        startswith(line, "#") && continue
        t = split(line)
        if t[1] == "CAP"
            cap[(parse(Int, t[2]), prat(t[3]))] = prat(t[4])
        else
            push!(loc, (parse(Int, t[2]), prat(t[3]), prat(t[4]), prat(t[5])))
        end
    end
    cap, loc
end
const CAP0, LOCAL = read_caps()

gp(p::Int) = power(prod(big(1 + j * j) for j in 3:(p ÷ 2); init = big(1)), 1, p)

"First minimal element by upper endpoint."
function minh(v::AbstractVector)
    best::Iv = v[1]
    for x in v
        x.h < best.h && (best = x)
    end
    best
end

"Moment cap D_n^{c'} of mu(X^{2n}) / (9 c1) in Lemma `lem: moments` (`eq: D n`); c_mult is 1 or om_hi."
function D_cap(CAP, qstar::Iv, kbar::Iv, n::Int, c_mult::Rat)
    p = Iv(1)
    for j in 3:n
        p = p * (j * j + kbar)
    end
    D = qstar * p
    for ((N, K0), cap) in CAP
        if N <= n && kbar.h <= fl(K0)
            pr = Q(1)
            for j in 3:N
                pr *= Q(j * j) + K0
            end
            t = Iv(1)
            for j in (N + 1):n
                t = t * (j * j + kbar)
            end
            D = imin(D, Iv(c_mult * cap * pr) * t)
        end
    end
    D
end

function parity_cap(inv_a::Iv, om_lo::Rat, om_hi::Rat, even::Bool)
    vals = Iv[]
    for Z0 in (lrat(inv_a), hrat(inv_a))
        W0 = 1 - Z0
        A = Q(3, 2) * W0 * W0; D = Z0 * Z0 - (even ? Q(3, 2) : Q(1, 2)) * W0 * W0; C = W0 * Z0
        val(t) = A + D * t + 2 * C * power(t * (1 - t), 1, 2)
        B = upper(A + D / 2 + power(D * D / 4 + C * C, 1, 2))
        if 0 < om_lo < 1
            der = D + C * (1 - 2 * om_lo) / power(om_lo * (1 - om_lo), 1, 2)
            der.h <= 0 && (B = imin(B, upper(val(om_lo))))
        end
        if 0 < om_hi < 1
            der = D + C * (1 - 2 * om_hi) / power(om_hi * (1 - om_hi), 1, 2)
            der.l >= 0 && (B = imin(B, upper(val(om_hi))))
        end
        push!(vals, B)
    end
    upper(imax(vals[1], vals[2]))
end

function parity_cap_capped(inv_a::Iv, om_lo::Rat, om_hi::Rat, even::Bool, Amax::Iv)
    Am = min(om_hi, hrat(Amax)); Am >= 0 || error("parity_cap_capped")
    Am >= om_hi && return parity_cap(inv_a, om_lo, om_hi, even)
    t = max(om_lo, Am); vals = Iv[]
    for Z in (lrat(inv_a), hrat(inv_a))
        W = 1 - Z
        push!(vals, upper((W * power(1 - t, 1, 2) + Z * power(Am, 1, 2))^2 + W * W * (even ? 1 - t : 1 + t) / 2))
    end
    result = vals[1].h >= vals[2].h ? vals[1] : vals[2]
    om_lo < Am && (result = upper(imax(result, parity_cap(inv_a, om_lo, Am, even))))
    result
end

"Integrated semigroup average B_{q,g} in Lemma `lem: orbit` (`eq: orbit block`)."
function B_avg(q::Rat, g::Rat = Q(0))
    get!(tls_cache(:avg_cache, Tuple{Rat,Rat}, Iv), (q, g)) do
        (q >= Q(1, 2) && g >= 0) || error("B_avg")
        a = iexp(-g) * (1 - iexp(Q(1, 2) - q) / 2) / q
        upper(imin(Iv(1), a))
    end
end

"Triangle variance factor H(b) in Lemma `lem: orbit` (`eq: orbit triangle`)."
function H_factor(b::Rat)
    b <= Q(1, 2) && return Iv(1)
    b <= Q(3, 2) && return upper(Iv(1 - Q(3, 4) * (1 - Q(1, 2) / b)^2))
    upper(imin(Iv(1), 2 * (b - 1 + iexp(Q(3, 2) - b) / 4) / (b * b)))
end

"Triangle integral upper bound I(q, g) in Lemma `lem: block terminal` (`eq: I qg`)."
function tri_avg(q::Rat, g::Rat)
    get!(tls_cache(:tri_cache, Tuple{Rat,Rat}, Iv), (q, g)) do
        N = 8
        a(t) = upper(imin(Iv(1), iexp(Q(1, 2) - t)))
        w = [a(g + q * Q(i, N)) for i in 0:(N - 1)]
        u = [upper(imin(Iv(1), SQ2 * power(a(q * Q(i, N)), 1, 2))) for i in 0:(N - 1)]
        s = Iv(0)
        for i in 0:(N - 1), j in 0:(N - 1 - i)
            s = s + w[i + 1] * u[j + 1] * (i + j == N - 1 ? Q(1, 2) : 1)
        end
        upper(s * Q(2, N * N))
    end
end

function sharp_decay(a::Iv, p::Int)
    a = upper(imin(Iv(1), a))
    imin(power(2, 2, p) * power(a, p - 2, p), power(a, p - 4, p) * power(1 + Q(6, 5) * a * a, 1, p))
end

"Discrete semigroup-sum factor j(b, theta, b0) in Lemma `lem: orbit` (`eq: orbit sum`)."
function j_factor(b::Rat, theta::Rat, b0::Rat)
    get!(tls_cache(:jf_cache, Tuple{Rat,Rat,Rat}, Iv), (b, theta, b0)) do
        q2 = iexp(-2 * b); result = Iv(1)
        for tau in (Q(1, 8), Q(1, 5), Q(1, 4), Q(3, 10), Q(7, 20), Q(2, 5), Q(9, 20), Q(1, 2))
            (tau > b || tau > b0) && continue
            req = b / tau
            iexp((2 - theta) * b).l < cld(numerator(req) * S, denominator(req)) && continue
            alpha = upper(iexp(2 * tau - 1) / (2 * (tau + b * q2 / (1 - q2))))
            result = imin(result, upper(power(alpha, numerator(theta), 2 * denominator(theta))))
        end
        upper(result)
    end
end

const BS10 = Rat[Q(1, 2), Q(1), Q(3, 2), Q(2), Q(5, 2), Q(3), Q(4), Q(5), Q(6), Q(8)]

"Auxiliary upper bound >= ell^(5) using simpler block inputs (reduces interval widening)."
function ell_tail(CAP, inv_a, a0, a4, a6, kbar, qstar, ell_bar)
    q = upper(qstar)
    momd = Dict{Int,Iv}(); mom(n) = get!(() -> upper(D_cap(CAP, q, kbar, n, Q(1))), momd, n)
    tails = Tuple{Rat,Rat,Iv,Iv,Iv,Iv,Iv}[]; first = Dict{Rat,Iv}()
    for n in (2, 3, 4, 5, 6, 8, 10, 12, 16)
        D = mom(n); Qn = n == 2 ? upper(imin(D, Iv(Q(1, 9)))) : upper(imin(D, kbar * mom(n - 1)))
        d = Q(n - 2, 2 * (n - 1)); e = Q(1, 4 * (n - 1)); qp = power(q, 1, 4)
        for b in BS10
            ab = upper(imin(Iv(1), iexp(Q(1, 2) - b)))
            B = upper(imin(Iv(1), (Q(3, 2) - iexp(Q(1, 2) - b)) / b)); Btail = upper((1 - iexp(-b)) / b)
            Df = upper(B * B * D + (1 - B * B) * Qn)
            vb = inv_a * inv_a * (6 * b * a4 + 2 * (1 + ab) * a0 * a0) / (81 * b * b * a4 * a4)
            vf = upper(imin(vb, 2 * a6 * inv_a * inv_a * (1 + ab)^2 / (81 * b * b * a4 * a4)))
            vt = upper(imin(vb, 2 * a6 * inv_a * inv_a * (1 + iexp(-b))^2 / (81 * b * b * a4 * a4)))
            f = upper(b * a4 * power(vf, n - 2, 4 * (n - 1)) * power(Df, numerator(e), denominator(e)) / qp)
            first[b] = haskey(first, b) ? imin(first[b], f) : f
            if n > 2
                t = upper(b * a4 * power(vt, n - 2, 4 * (n - 1)) / qp / (1 - iexp(-b * d)))
                ratio = upper((1 - iexp(-b * d)) / (1 - iexp(-b * (d + 2))))
                push!(tails, (d, e, D, Qn, Btail, t, ratio))
            end
        end
    end
    for b0_ in BS10
        a = iexp(Q(1, 2) - b0_); vals = Iv[]
        for (d, e, D, Qn, B, t, ratio) in tails
            u = upper(imin(Iv(1), a * B)); k = upper(imin(Iv(1), u * u * ratio)); Dt = upper(k * D + (1 - k) * Qn)
            push!(vals, t * power(Dt, numerator(e), denominator(e)) * power(a, numerator(d), denominator(d)))
        end
        ell_bar = imin(ell_bar, first[b0_] + minh(vals))
    end
    ell_bar
end

"Auxiliary upper bound >= ell^(5) using V_block and j_factor (reduces interval widening)."
function ell_fractional(CAP, inv_a, a0, a4, a6, kbar, qstar, ell_bar, V_block)
    q = upper(qstar)
    momd = Dict{Int,Iv}(); mom(n) = get!(() -> upper(D_cap(CAP, q, kbar, n, Q(1))), momd, n)
    tails = Tuple{Rat,Rat,Rat,Iv,Iv,Iv,Iv,Iv}[]; first = Dict{Rat,Iv}()
    for n in (2, 3, 4, 5, 6, 8, 10, 12, 16)
        D = mom(n); Qn = n == 2 ? upper(imin(D, Iv(Q(1, 9)))) : upper(imin(D, kbar * mom(n - 1)))
        d = Q(n - 2, 2 * (n - 1)); e = Q(1, 4 * (n - 1)); qp = power(q, 1, 4)
        for b in BS10
            ab = upper(imin(Iv(1), iexp(Q(1, 2) - b)))
            B = upper(imin(Iv(1), (1 - iexp(Q(1, 2) - b) / 2) / b)); Btail = upper(imin((1 - iexp(-b)) / b, iexp(-Q(1, 2)) * B))
            Df = upper(B * B * D + (1 - B * B) * Qn)
            vb = inv_a * inv_a * V_block(b) / (81 * b * b * a4 * a4)
            vf = upper(imin(vb, 2 * a6 * inv_a * inv_a * (1 + ab)^2 / (81 * b * b * a4 * a4)))
            vt = upper(imin(vb, 2 * a6 * inv_a * inv_a * (1 + iexp(-b))^2 / (81 * b * b * a4 * a4)))
            f = upper(b * a4 * power(vf, n - 2, 4 * (n - 1)) * power(Df, numerator(e), denominator(e)) / qp)
            first[b] = haskey(first, b) ? imin(first[b], f) : f
            if n > 2
                t = upper(b * a4 * power(vt, n - 2, 4 * (n - 1)) / qp / (1 - iexp(-b * d)))
                ratio = upper((1 - iexp(-b * d)) / (1 - iexp(-b * (d + 2))))
                push!(tails, (b, d, e, D, Qn, Btail, t, ratio))
            end
        end
    end
    for b0_ in BS10
        a = iexp(Q(1, 2) - b0_); vals = Iv[]
        for (b, d, e, D, Qn, B, t, ratio) in tails
            u = upper(imin(Iv(1), a * B)); k = upper(imin(Iv(1), u * u * ratio)); Dt = upper(k * D + (1 - k) * Qn)
            push!(vals, t * power(Dt, numerator(e), denominator(e)) * power(a, numerator(d), denominator(d)) * j_factor(b, d, b0_))
        end
        ell_bar = imin(ell_bar, first[b0_] + minh(vals))
    end
    ell_bar
end

"Candidate ell^(5) in Lemma `lem: ell` (`eq: ell 25`)."
function ell_recursive(CAP, inv_a, a0, a4, a6, kbar, qstar, ell_bar, V_block, c0)
    q = upper(qstar); T = upper(9 * c0 / (inv_a * inv_a)); qp = power(q, 1, 4)
    momd = Dict{Int,Iv}(); mom(n) = get!(() -> upper(D_cap(CAP, q, kbar, n, Q(1))), momd, n)
    ns = (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15, 16, 20, 24)
    tails = Tuple{Rat,Rat,Rat,Iv,Iv,Iv,Iv,Iv,Iv,Iv}[]; first = Dict{Rat,Iv}()
    for b in BS10
        ab = upper(imin(Iv(1), iexp(Q(1, 2) - b))); B = upper(imin(Iv(1), (1 - iexp(Q(1, 2) - b) / 2) / b))
        Btail = upper(imin((1 - iexp(-b)) / b, iexp(-Q(1, 2)) * B))
        vb = (1 + ab) / 2 * inv_a * inv_a * V_block(b) / (81 * b * b * a4 * a4)
        vf = upper(imin(vb, 2 * a6 * inv_a * inv_a * (1 + ab)^2 / (81 * b * b * a4 * a4)))
        vt = upper(imin(vb, 2 * a6 * inv_a * inv_a * (1 + iexp(-b))^2 / (81 * b * b * a4 * a4)))
        D0 = Dict{Int,Iv}(); Q0 = Dict{Int,Iv}()
        for n in ns
            D = mom(n); Qn = n == 2 ? upper(imin(D, Iv(Q(1, 9)))) : upper(imin(D, kbar * mom(n - 1)))
            D0[n] = upper(B * B * D + (1 - B * B) * Qn); Q0[n] = Qn
        end
        Df = Dict{Int,Iv}(1 => vf)
        for n in ns
            D = D0[n]
            for N in ns
                N > n && (D = imin(D, power(vf, N - n, N - 1) * power(D0[N], n - 1, N - 1)))
            end
            Df[n] = upper(D)
        end
        for n in (2, 3, 4, 5, 6, 8, 10, 12, 16)
            d = Q(n - 2, 2 * (n - 1)); e = Q(1, 4 * (n - 1)); D = Df[n]
            f = upper(b * a4 * power(vf, n - 2, 4 * (n - 1)) * power(D, numerator(e), denominator(e)) / qp)
            first[b] = haskey(first, b) ? imin(first[b], f) : f
            n <= 2 && continue
            QY = upper(imin(D, T * vf * Df[n - 1]))
            for N in ns
                2 * N < n && continue
                QY = upper(imin(QY, T * power(vf, 2 * N - n, N - 1) * power(Df[N], n - 2, N - 1)))
            end
            t = upper(b * a4 * power(vt, n - 2, 4 * (n - 1)) / qp / (1 - iexp(-b * d)))
            ratio = upper((1 - iexp(-b * d)) / (1 - iexp(-b * (d + 2))))
            push!(tails, (b, d, e, D, QY, t, ratio, mom(n), Q0[n], Btail))
        end
    end
    for b0_ in BS10
        a = iexp(Q(1, 2) - b0_); vals = Iv[]
        for (b, d, e, D, Qn, t, ratio, DX, QX, B) in tails
            k = upper(imin(Iv(1), imin(a * a * ratio, a * a * (1 - iexp(-b * d))))); Dt = upper(k * D + (1 - k) * Qn)
            kx = upper(imin(Iv(1), imin(a * a * B * B * ratio, (1 - iexp(-b * d)) * iexp(-2 * b0_) / (2 * b)))); Dt = imin(Dt, upper(kx * DX + (1 - kx) * QX))
            push!(vals, t * power(Dt, numerator(e), denominator(e)) * power(a, numerator(d), denominator(d)) * j_factor(b, d, b0_))
        end
        ell_bar = imin(ell_bar, first[b0_] + minh(vals))
    end
    ell_bar
end

"Candidate H^(2) in Lemma `lem: H` (`eq: H1`--`eq: H2`)."
function H_fixed_point(CAP, inv_a, a0, a4, a6, c0, kbar, qstar, ell_bar, M0, p0, Lc, om_hi, V_block)
    q4 = upper(qstar); V = upper(2 * a6 * inv_a * inv_a / 9); c1_hi = upper(c0 / (inv_a * inv_a))
    momd = Dict{Int,Iv}(); mom(n) = get!(() -> upper(D_cap(CAP, q4, kbar, n, om_hi)), momd, n)
    best = SQ2 * M0 * power(a6, p0 - 4, 2 * p0) * Lc
    for p in sort(unique([p0, max(6, p0 - 2), p0 + 2]))
        p_star = Q(2 * p, p - 2); qh = p_star / 2 - 1
        K_p = upper(power(V, numerator(p_star), 2 * denominator(p_star)) * power(9 * c1_hi, numerator(qh), denominator(qh)))
        H_cur = upper(power(V, p - 4, 2 * p) * power((3 * ell_bar)^4 * q4, 1, p))
        for b in (Q(3, 2), Q(2), Q(3), Q(4), Q(5))
            ab = upper(imin(Iv(1), iexp(Q(1, 2) - b)))
            B = B_avg(b)
            vb = (1 + ab) / 2 * inv_a * inv_a * V_block(b) / (81 * b * b * a4 * a4)
            vf = upper(imin(vb, 2 * a6 * inv_a * inv_a * (1 + ab)^2 / (81 * b * b * a4 * a4)))
            opts = Iv[]
            for n in (2, 3, 4, 6, 8, 12)
                D = mom(n); Qn = n == 2 ? upper(imin(D, Iv(om_hi / 9))) : upper(imin(D, kbar * mom(n - 1)))
                Df = upper(B * B * D + (1 - B * B) * Qn)
                t = Q(2 * n, p * (n - 1)); d = (1 - t) / 2
                push!(opts, upper(3 * b * a4 * power(vf, numerator(d), denominator(d)) * power(Df, 1, p * (n - 1))))
            end
            U = minh(opts)
            aa = upper(imin(Iv(1), iexp(1 - 2 * b)))
            for _ in 1:8
                Hq = power(H_cur, numerator(p_star), denominator(p_star))
                Hn = upper(U + power(aa * Hq + (1 - aa) * imin(K_p, Hq), denominator(p_star), numerator(p_star)))
                Hn.h >= H_cur.h && break
                H_cur = Hn
            end
        end
        cap = 3 / inv_a * power(mom(p ÷ 2), 1, p) * H_cur
        cc = power(imax(Iv(0), cap * cap - lower(c0)), 1, 2)
        best = imin(best, cc)
    end
    imin(Lc, best / (SQ2 * M0 * power(a6, p0 - 4, 2 * p0)))
end

"""
    coefficients(x_lo, x_hi, xc_lo, xc_hi, p0, p1, q0, q1, om_lo, om_hi, e_lo, e_hi)

Returns M0, (K1, K2, Jsrc + K1, A, c0), (Wc, Sigma, L3_bar, two_kbar4, H_bar, H3_bar, xphi).
"""
function coefficients(x_lo::Rat, x_hi::Rat, xc_lo::Rat, xc_hi::Rat, p0::Int, p1::Int, q0::Rat, q1::Rat, om_lo::Rat, om_hi::Rat, e_lo::Rat, e_hi::Rat)
    g = geom(x_lo, x_hi); x = g.x; inv_a = g.inv_a; a0 = g.a0; a1 = g.a1; a4 = g.a4; a6 = g.a6; a5 = g.a5
    # Certified moment caps applicable on the cell
    CAP = copy(CAP0)
    let c1_cell = interval(xc_lo, xc_hi) * (1 + (iexp(x) - 1)^2), O = om_hi
        kval = upper(imin(Iv(1), power(O * upper(c1_cell), 1, 2)))
        tlo = lower(9 * O * lower(c1_cell))
        for (N, k, t, bound) in LOCAL
            if kval.h <= fl(k) && tlo.l >= cld(numerator(t) * S, denominator(t))
                CAP[(N, k)] = min(get(CAP, (N, k), Q(1)), bound)
            end
        end
    end
    O = om_hi; ol = om_lo; (0 <= ol < O <= 1) || error("omega range")
    physical = lower(Iv(xc_lo) * inv_a * inv_a / a1)
    ol = min(O, max(ol, lrat(physical)))
    c0_phys = lower(interval(xc_lo, xc_hi) * a1)
    k_bound = Iv(1)
    if c0_phys.l > 0
        k_bound = upper(imin(Iv(1), power(O * upper(interval(xc_lo, xc_hi) * (1 + (iexp(x) - 1)^2)), 1, 2)))
        physical2 = lower(1 - a0 * a0 * k_bound / c0_phys)
        ol = min(O, max(ol, lrat(physical2)))
    end
    Amax = Iv(O)
    c0_phys.l > 0 && (Amax = upper(imin(Amax, inv_a * inv_a * k_bound / c0_phys)))
    ebar_par = parity_cap_capped(inv_a, ol, O, false, Amax)
    a6 = upper(imin(a6, ebar_par / 2))
    (0 <= e_lo < e_hi <= 1) || error("energy range")
    Elo = lower(2 * a6 * e_lo); a6 = upper(a6 * e_hi)
    c1_phys = interval(xc_lo, xc_hi) * (1 + (iexp(x) - 1)^2)
    k_phys = upper(imin(Iv(1), power(O * upper(c1_phys), 1, 2)))
    position_lo = Iv(0)
    if k_phys.h > 0
        position_lo = lower(lower(interval(xc_lo, xc_hi) * a1) / k_phys)
        Elo = lower(imax(Elo, position_lo))
    end
    function V_block(b::Union{Rat,Iv})
        a = upper(imin(Iv(1), iexp(Q(1, 2) - b)))
        upper(imax(Iv(0), imin(6 * b * a4 + 2 * (1 + a) * a0 * a0 * O - 2 * (1 - a) * position_lo, 6 * b * a4 + 4 * a0 * a0 * O - 2 * (1 - a) * Elo)))
    end
    ell_bar = imin(Q(14, 5) * a4, CB * power(Q(2, 3) * a5 * a4, 1, 2))
    c0 = interval(xc_lo, xc_hi) * a1; c1 = interval(xc_lo, xc_hi) * (1 + (iexp(x) - 1)^2); c1_lo = lower(c1); c1_hi = upper(c1)
    kbar = imin(Iv(1), power(O * c1_hi, 1, 2)); rho = (power(1 + 9 * O * c1_hi, 1, 2) - 1) / 2
    lbar = imin(imin(imin(Iv(5), 9 * O * c1_hi), kbar * kbar + 4 * kbar), rho * rho + 4 * rho)
    kl = xc_lo; kh = min(Q(1), hrat(upper(kbar)))
    if kl <= kh && kh > Q(3, 4)
        caps = Iv[]
        for j in 0:31
            a = kl + (kh - kl) * Q(j, 32); b = kl + (kh - kl) * Q(j + 1, 32)
            A = 9 * b - 2 * b * b - b^3; D = 9 * a^3 + a^4 - a^5
            push!(caps, upper(imax(Iv(3 * b), (A + power(imax(Iv(0), Iv(A * A - 4 * D)), 1, 2)) / 2)))
        end
        cmax = caps[1]
        for c in caps
            c.h > cmax.h && (cmax = c)
        end
        lbar = upper(imin(lbar, cmax))
    end
    rlo = (power(1 + 9 * O * c1_lo, 1, 2) - 1) / 2; rat_ = (rlo + 4) / (4 * (rlo + 1))
    qstar = upper(imin(Iv(O), c1_lo.l <= 0 ? O * rat_ : imin(O * rat_, lbar / (9 * c1_lo))))
    jensen = qstar.h > 0
    if jensen
        R = Q(2, 3) * a5 / a4
        Qq = imin(Iv(1), O / (9 * upper(qstar)))
        ab_(b) = imin(Iv(1), R / b * (1 + iexp(Q(1, 2) - b)))
        bt = Q(16, 5)
        for bf in (Q(2), Q(11, 5), Q(12, 5), Q(13, 5), Q(14, 5), Q(3))
            a = ab_(bf); aa = upper(a)^2
            q0_ = upper(qstar)
            joint = aa * q0_ + (1 - aa) * upper(Qq) * q0_
            for L0 in (Q(1, 3), Q(2, 5), Q(1, 2), Q(3, 5), Q(3, 4), Q(1))
                f0 = O * L0 * (1 - L0) / (1 + 3 * L0); fp = (1 - 2 * L0 - 3 * L0 * L0) / (1 + 3 * L0)^2
                v0 = (1 - aa) * (f0 - fp * O * L0) + imax(Iv(0), aa + (1 - aa) * fp) * q0_
                joint = imin(joint, v0)
            end
            term = bf * power(joint / q0_, 1, 4)
            tail = power(2 * bt * R * (1 + iexp(Q(1, 2) - bt)), 1, 2) * iexp(Q(1, 4) - bf / 2) / (1 - iexp(-bt / 2))
            ell_bar = imin(ell_bar, a4 * (term + tail))
        end
        q = upper(qstar)
        for n in (3, 4, 5, 6, 8)
            D = D_cap(CAP, q, kbar, n, O)
            lp = a4 * imin(n + Q(1, 2) + (n - 1) * LN2, n * power(2, n - 1, n))
            V = upper(2 * a6 * inv_a * inv_a / 9)
            E = power(V, n - 2, n - 1) * power((3 * lp)^(2 * n) * D, 1, n - 1)
            ell_bar = imin(ell_bar, power(E / (81 * q), 1, 4))
        end
        for n in (4, 6, 8, 10, 14)
            D = D_cap(CAP, q, kbar, n, O)
            dd = Q(n - 2, 2 * (n - 1))
            for b in (Q(1), Q(3, 2), Q(2), Q(3), Q(4))
                ab = upper(imin(Iv(1), iexp(Q(1, 2) - b)))
                V = upper(imin(inv_a * inv_a * (V_block(b)) / (81 * b * b * a4 * a4), inv_a * inv_a * 2 * a6 * (1 + ab)^2 / (81 * b * b * a4 * a4)))
                m4 = power(V, n - 2, n - 1) * power(D, 1, n - 1)
                tail = iexp((Q(1, 2) - b) * dd) / (1 - iexp(-b * dd))
                ell_bar = imin(ell_bar, b * a4 * power(m4 / q, 1, 4) * (1 + tail))
            end
        end
        ell_bar = ell_tail(CAP, inv_a, a0, a4, a6, kbar, qstar, ell_bar)
        ell_bar = ell_fractional(CAP, inv_a, a0, a4, a6, kbar, qstar, ell_bar, V_block)
        ell_bar = ell_recursive(CAP, inv_a, a0, a4, a6, kbar, qstar, ell_bar, V_block, c0)
    end
    # Overdamped comparison for log(alpha) <= 1 (Lemma `lem: ell` `eq: ell bar` and Lemma `lem: H` `eq: H3`)
    H_bar3 = nothing
    emomd = Dict{Int,Iv}()
    if x_hi <= 1 && qstar.h > 0
        q = upper(qstar)
        emom(n) = get!(() -> upper(9 * D_cap(CAP, q, kbar, n, O) / (inv_a * inv_a)), emomd, n)
        U4 = upper(Q(8, 5) * power(emom(2), 1, 4))
        R2 = upper(a0 * a0 * (Q(3, 2) - ol / 2))
        R4 = upper(3 * ell_bar * power(emom(2), 1, 4) + inv_a * inv_a * U4)
        for n in (3, 4, 5, 6, 8, 10)
            an = Q(n * n, 2 * n - 1); cn = an + 1 / an
            rn = (3 * a4 * imin(n + Q(1, 2) + (n - 1) * LN2, n * power(2, n - 1, n)) + inv_a * inv_a * cn) * power(emom(n), 1, 2 * n)
            R4 = imin(R4, power(R2, n - 2, 4 * (n - 1)) * power(rn, n, 2 * (n - 1)))
        end
        ell_bar = imin(ell_bar, (inv_a * inv_a * U4 + R4) / (3 * power(9 * q / (inv_a * inv_a), 1, 4)))
        aU_max = upper(O / (inv_a * inv_a))
        c0.l > 0 && (aU_max = imin(aU_max, kbar / lower(c0)))
        Bc = emom(2)
        c0.h > 0 && (Bc = imax(Iv(0), Bc - Iv(xc_lo)^2 / upper(c0)))
        Bc = upper(power(Bc, 1, 2))
        qU = upper(aU_max)
        if xc_lo < 1 && c0.h > 0
            gap = lower(imax(Iv(0), Iv(xc_lo) - aU_max * upper(c0)))
            qU = upper(imax(Iv(0), imin(aU_max, aU_max - gap * gap / ((1 - xc_lo) * upper(c0)))))
        end
        EU = upper((Bc + power(Bc * Bc + 4 * (kbar * aU_max + qU), 1, 2)) / 2)
        B0 = power(emom(2), 1, 2)
        YU = upper((B0 + power(B0 * B0 + 4 * (qU + aU_max * aU_max * upper(c0)), 1, 2)) / 2)
        EU = imin(EU, power(B0 * YU + qU, 1, 2))
        PS = (6, 8, 10, 12, 16, 20, 24, 32, 48)
        EH = minh([power(R2, p - 4, 2 * p) * power(R4, 4, p) * power(emom(p ÷ 2), 1, p) for p in PS])
        H_bar3 = upper(inv_a * inv_a * EU + EH)
        Re2 = upper(Q(3, 2) * a0 * a0 * (1 - ol)); Ro2 = upper(a0 * a0 * O)
        Ro4 = upper(imin(3 * ell_bar * power(emom(2), 1, 4), power(36 * a0 * a0 * ell_bar^3 * emom(2), 1, 4)))
        Ee = minh([power(Re2, p - 4, 2 * p) * power(R4, 4, p) * power(emom(p ÷ 2), 1, p) for p in PS])
        Eo = minh([power(Ro2, p - 4, 2 * p) * power(Ro4, 4, p) * power(emom(p ÷ 2), 1, p) for p in PS])
        H_bar3 = upper(imin(H_bar3, power((inv_a * inv_a * EU + Ee)^2 + Eo^2, 1, 2)))
    end
    function ml(p::Int)
        M = power(9 / SQ2 * iexp(x) * ell_bar, 4, p) * gp(p)
        rp = Iv(1)
        for j in 3:(p ÷ 2)
            rp = rp * ((j * j + kbar) / (1 + j * j))
        end
        moment = qstar * rp
        for ((N, K0), a) in CAP
            if N <= p ÷ 2 && kbar.h <= fl(K0)
                pr = Q(1)
                for j in 3:N
                    pr *= (Q(j * j) + K0) / (1 + j * j)
                end
                t = Iv(1)
                for j in (N + 1):(p ÷ 2)
                    t = t * ((j * j + kbar) / (1 + j * j))
                end
                moment = imin(moment, Iv(O * a * pr) * t)
            end
        end
        Lb = power(qstar * moment, 1, p)
        M, Lb
    end
    M0, L0 = ml(p0); M1, L1 = ml(p1); L1b = L1
    Lc = power(imax(Iv(0), L0 * L0 - lower(c0) / (2 * M0 * M0 * power(a6, p0 - 4, p0))), 1, 2)
    jensen && (Lc = H_fixed_point(CAP, inv_a, a0, a4, a6, c0, kbar, qstar, ell_bar, M0, p0, Lc, O, V_block))
    H_bar3 !== nothing && (Lc = imin(Lc, H_bar3 / (SQ2 * M0 * power(a6, p0 - 4, 2 * p0))))
    bbd = Dict{Rat,Iv}()
    B_block(b::Rat) = get!(bbd, b) do
        old = V_block(b)
        c0.l <= 0 && return old
        H = H_factor(b)
        imin(old, (3 * b * a4)^2 * kbar * H / lower(c0))
    end
    blk(b) = (power(B_block(b), p1 - 4, 2 * p1), power(3 * b * FIFTH * a4, 4, p1), power(b * SQ2 * a4 / ell_bar, 4, p1))
    U0, B0_, bf0 = blk(q0); U1, B1_, bf1 = blk(q1)
    d = 1 - Q(2, p1); tail = iexp((Q(1, 2) - q0) * d) / (1 - iexp(-q1 * d))
    UB = U0 * B0_ + U1 * B1_ * tail; Ubf = U0 * bf0 + U1 * bf1 * tail
    n_ = power(Iv(xc_hi), p1 - 2, p1); E_ = power(lbar / 5, 1, p1)
    sb = power(a6, 1, 2) * power(a1, p1 - 2, p1); dp = a5 * power(a6, p0 - 4, 2 * p0)
    K1 = SQ2 * sb * UB * n_ * E_ / (M0 * M0)
    K2 = 4 * SQ2 * dp * power(a1, p1 - 2, p1) * UB * n_ * E_ * Lc / (M0 * M0)
    l2blk(b) = power(B_block(b), 1, 2)
    dtail = Iv(1)
    if q0 >= Q(1, 2) && q1 >= Q(1, 2)
        q2 = iexp(-2 * q1)
        dtail = upper(power((1 - q2) / (1 + (2 * q1 - 1) * q2), 1, 2))
        for tau in (Q(1, 4), Q(3, 10), Q(7, 20), Q(2, 5), Q(9, 20), Q(19, 40))
            (tau > q0 || tau > q1 || iexp(q1).l < cld(numerator(q1 / tau) * S, denominator(q1 / tau))) && continue
            candidate = upper(power(iexp(2 * tau - 1) / (2 * (tau + q1 * q2 / (1 - q2))), 1, 2))
            dtail = imin(dtail, candidate)
        end
    end
    Sigma = l2blk(q0) + l2blk(q1) * iexp(Q(1, 2) - q0) / (1 - iexp(-q1)) * dtail
    K1 = imin(K1, SQ2 * power(a6, 1, 2) * upper(c0) * Sigma / (M0 * M0))
    K2 = imin(K2, 4 * SQ2 * dp * upper(c0) * Sigma * Lc / (M0 * M0))
    A = power(a6, p0 - 2, p0) * Lc
    Jsrc = power(2, 2, p1) * M1 / M0 * 2 * SQ2 * Ubf * dp * L1 * Lc
    # Block moments and correlations for Q_2 and Q_3 (Appendices D--E)
    mcd = Dict{Int,Iv}(); gaind = Dict{Rat,Iv}(); ymd = Dict{Tuple{Rat,Int},Iv}(); cymd = Dict{Tuple{Rat,Int},Iv}()
    ps = Int[]
    local M_n, gamma_q, y_q, pi_qn, yc_q
    if qstar.h > 0
        qstar = upper(qstar)
        eps_q(b) = begin
            base = B_block(b)
            power(upper(c0), 1, 4) * power(inv_a, 1, 2) * power(base, 1, 2) / (3 * b * a4 * power(3, 1, 2) * power(qstar, 1, 4))
        end
        M_n = n -> get!(() -> upper(9 * D_cap(CAP, qstar, kbar, n, O) / (inv_a * inv_a)), mcd, n)
        gamma_q = b -> get!(gaind, b) do
            H = H_factor(b)
            Hq = 2 * a1 / (3 * b * a4) * (1 + 2 * a0 * a0 / (3 * b * a4))
            H = upper(imin(H, Hq))
            q = qstar
            D = H * q + (1 - H) * imin(q, Iv(O / 9))
            for L0 in (Q(1, 3), Q(2, 5), Q(1, 2), Q(3, 5), Q(3, 4), Q(1))
                f0 = O * L0 * (1 - L0) / (1 + 3 * L0); fp = (1 - 2 * L0 - 3 * L0 * L0) / (1 + 3 * L0)^2
                D = imin(D, (1 - H) * (f0 - fp * O * L0) + imax(Iv(0), H + (1 - H) * fp) * q)
            end
            V = upper(inv_a * inv_a * (V_block(b)) / (81 * b * b * a4 * a4))
            for n in (3, 4, 5, 6, 8, 10, 12, 14)
                moment = D_cap(CAP, q, kbar, n, O)
                D = imin(D, power(V, n - 2, n - 1) * power(moment, 1, n - 1))
            end
            upper(imin(Iv(1), D / q))
        end
        g0 = gamma_q(q0); g1 = gamma_q(q1)
        e0_q = eps_q(q0) / power(g0, 1, 4); e1_q = eps_q(q1) / power(g1, 1, 4)
        bf0 = bf0 * power(g0, 1, p1); bf1 = bf1 * power(g1, 1, p1)
        factor = power(2, 2, p1)
        dec(a, e) = imin(factor * power(a, p1 - 2, p1), power(a, p1 - 4, p1) * power(a * a * (1 + 4 * e^2 + 6 * e^4) + e^4, 1, p1))
        y_q = (b, j) -> get!(ymd, (b, j)) do
            out = M_n(j)
            Af = H_factor(b)
            if j >= 3
                Qj = upper(imin(out, kbar * M_n(j - 1)))
                out = imin(out, Af * out + (1 - Af) * Qj)
            end
            j == 2 && (out = imin(out, 9 * qstar * gamma_q(b) / (inv_a * inv_a)))
            var = upper(B_block(b) / (3 * b * a4)^2)
            for N in (j + 1, j + 2, 2 * j, 3 * j)
                out = imin(out, power(var, N - j, N - 1) * power(M_n(N), j - 1, N - 1))
            end
            upper(out)
        end
        pi_qn = (b, n) -> upper(3 * b * a4 * imin(power(M_n(n + 1), n, 2 * (n + 1)) * power(y_q(b, n + 1), 1, 2 * (n + 1)), power(M_n(2 * n), 1, 4) * power(y_q(b, 2), 1, 4)))
        function weighted(b, h)
            ah = B_avg(b, h)
            D = ah * qstar + (1 - ah) * imin(qstar, Iv(O / 9))
            for L0 in (Q(1, 3), Q(2, 5), Q(1, 2), Q(3, 5), Q(3, 4), Q(1))
                f0 = O * L0 * (1 - L0) / (1 + 3 * L0); fp = (1 - 2 * L0 - 3 * L0 * L0) / (1 + 3 * L0)^2
                D = imin(D, (1 - ah) * (f0 - fp * O * L0) + imax(Iv(0), ah + (1 - ah) * fp) * qstar)
            end
            pi_qg = 9 * b * a4 / inv_a * power(D, 1, 2)
            pi_qg = imin(pi_qg, 9 * b * a4 / inv_a * power(qstar * qstar * gamma_q(b), 1, 4))
            c0.l > 0 && (pi_qg = imin(pi_qg, 3 * b * a4 * power(upper(lbar) / lower(c0), 1, 2)))
            tri = tri_avg(b, h)
            pi_qg = imin(pi_qg, power(kbar * B_block(b) + (3 * b * a4)^2 * M_n(2) * tri, 1, 2))
            center = power(B_block(b) * kbar, 1, 2)
            result = 2 * SQ2 * dp * Lc / M0 * pi_qg + imin(2 * SQ2 * dp * Lc / M0 * center, 2 * A / M0 * power(upper(c0) * B_block(b), 1, 2))
            decay = upper(imin(Iv(1), iexp(Q(1, 2) - h)))
            base = upper(B_block(b)); sb2 = power(base, 1, 2)
            klo = lower(Iv(xc_lo))
            Dabs = upper(imax(Iv(0), upper(lbar) - klo * klo))
            Ee_ = upper((power(klo * klo + 4 * decay * decay * Dabs, 1, 2) - klo) / 2)
            result = imin(result, 2 * SQ2 * dp * Lc / M0 * power(pi_qg * pi_qg + base * Ee_, 1, 2))
            for n in (2, 3, 4)
                theta = power(Q(1, n), 1, 2) * power(Q(n - 1, n), n - 1, 2)
                cap = power(decay * sb2, n - 1, n) * power(pi_qn(b, n) + theta * sb2 * power(upper(c0) * M_n(n), 1, 2), 1, n)
                result = imin(result, 2 * SQ2 * dp * Lc / M0 * cap)
            end
            result
        end
        scale = M1 / M0 * 2 * SQ2 * dp * L1b * Lc
        direct0 = scale * U0 * bf0 * dec(Iv(1), e0_q)
        J_eff = imin(direct0, weighted(q0, Q(0)))
        for j in 0:8
            h = q0 + j * q1
            J_eff = J_eff + imin(scale * U1 * bf1 * dec(iexp(Q(1, 2) - h), e1_q), weighted(q1, h))
        end
        J_eff = J_eff + scale * factor * U1 * bf1 * iexp((Q(1, 2) - q0 - 9 * q1) * d) / (1 - iexp(-q1 * d))
        Jsrc = imin(Jsrc, J_eff)
        yc_q = (b, n) -> get!(cymd, (b, n)) do
            B = B_avg(b)
            Qn = n == 2 ? upper(imin(M_n(n), Iv(O) / (inv_a * inv_a))) : upper(imin(M_n(n), kbar * M_n(n - 1)))
            upper(imin(y_q(b, n), B * B * M_n(n) + (1 - B * B) * Qn))
        end
        apd = Dict{Tuple{Rat,Int},Iv}()
        arbitrary_pref(b, p) = get!(apd, (b, p)) do
            base = upper(B_block(b)); best = nothing
            for nn in (2, 3, 4, 5, 6, 8, 10, 12, 16)
                th = Q(2 * nn, p * (nn - 1))
                th > 1 && continue
                vv = power(base, numerator(1 - th), 2 * denominator(1 - th)) * power((3 * b * a4)^(2 * nn) * yc_q(b, nn), 1, p * (nn - 1))
                best = best === nothing ? vv : imin(best, vv)
            end
            upper(2 * SQ2 * dp * Lc / M0 * power(M_n(p ÷ 2), 1, p) * power(2, 2, p) * best)
        end
        ps = sort(unique([max(6, p1 - 4), p1, p1 + 4, 8, 12, 20, 32, 48]))
        arbitrary(b, h) = begin
            ah = upper(imin(Iv(1), iexp(Q(1, 2) - h)))
            minh([arbitrary_pref(b, p) * sharp_decay(ah, p) / power(2, 2, p) for p in ps])
        end
        arbitrary_tail(b, h) = minh([arbitrary_pref(b, p) * iexp((Q(1, 2) - h) * Q(p - 2, p)) / (1 - iexp(-b * Q(p - 2, p))) for p in ps])
        J2 = imin(imin(direct0, weighted(q0, Q(0))), arbitrary(q0, Q(0)))
        for j in 0:8
            h = q0 + j * q1
            J2 = J2 + imin(imin(scale * U1 * bf1 * dec(iexp(Q(1, 2) - h), e1_q), weighted(q1, h)), arbitrary(q1, h))
        end
        J2 = J2 + imin(scale * factor * U1 * bf1 * iexp((Q(1, 2) - q0 - 9 * q1) * d) / (1 - iexp(-q1 * d)), arbitrary_tail(q1, q0 + 9 * q1))
        Jsrc = imin(Jsrc, J2)
    else
        error("coefficients: qstar vanishes; this case is not used by the certificate")
    end
    # Higher Poisson solutions and mean correlations (Lemma `lem: third and means`)
    H_bar = upper(SQ2 * M0 * power(a6, p0 - 4, 2 * p0) * Lc)
    Sigma = upper(Sigma)
    xphi = upper(2 * a6)
    wfd = Dict{Tuple{Rat,Int},Iv}()
    A_qp(b, p) = get!(wfd, (b, p)) do
        base = upper(B_block(b)); best = nothing
        for nn in (2, 3, 4, 5, 6, 8, 10, 12, 16)
            th = Q(2 * nn, p * (nn - 1))
            th > 1 && continue
            vv = power(base, numerator(1 - th), 2 * denominator(1 - th)) * power((3 * b * a4)^(2 * nn) * yc_q(b, nn), 1, p * (nn - 1))
            best = best === nothing ? vv : imin(best, vv)
        end
        upper(power(M_n(p ÷ 2), 1, p) * best)
    end
    gwd = Dict{Tuple{Rat,Rat},Iv}()
    Upsilon_12(b, h) = get!(gwd, (b, h)) do
        ah = B_avg(b, h)
        D = ah * qstar + (1 - ah) * imin(qstar, Iv(O / 9))
        for L0 in (Q(1, 3), Q(2, 5), Q(1, 2), Q(3, 5), Q(3, 4), Q(1))
            f0 = O * L0 * (1 - L0) / (1 + 3 * L0); fp = (1 - 2 * L0 - 3 * L0 * L0) / (1 + 3 * L0)^2
            D = imin(D, (1 - ah) * (f0 - fp * O * L0) + imax(Iv(0), ah + (1 - ah) * fp) * qstar)
        end
        pi_qg = imin(9 * b * a4 / inv_a * power(D, 1, 2), 9 * b * a4 / inv_a * power(qstar * qstar * gamma_q(b), 1, 4))
        c0.l > 0 && (pi_qg = imin(pi_qg, 3 * b * a4 * power(upper(lbar) / lower(c0), 1, 2)))
        pi_qg = imin(pi_qg, power(kbar * B_block(b) + (3 * b * a4)^2 * M_n(2) * tri_avg(b, h), 1, 2))
        decay = upper(imin(Iv(1), iexp(Q(1, 2) - h))); base = upper(B_block(b)); klo = lower(Iv(xc_lo))
        Dabs = upper(imax(Iv(0), upper(lbar) - klo * klo))
        Ee_ = upper((power(klo * klo + 4 * decay * decay * Dabs, 1, 2) - klo) / 2)
        cap = power(pi_qg * pi_qg + base * Ee_, 1, 2)
        for n in (2, 3, 4)
            theta = power(Q(1, n), 1, 2) * power(Q(n - 1, n), n - 1, 2)
            alt = power(decay * power(base, 1, 2), n - 1, n) * power(pi_qn(b, n) + theta * power(base * upper(c0) * M_n(n), 1, 2), 1, n)
            cap = imin(cap, alt)
        end
        upper(cap)
    end
    Upsilon_qg(b, h) = begin
        a = upper(imin(Iv(1), iexp(Q(1, 2) - h)))
        imin(Upsilon_12(b, h), minh([A_qp(b, p) * sharp_decay(a, p) for p in ps]))
    end
    Wc = Upsilon_qg(q0, Q(0))
    for j in 0:8
        Wc = Wc + Upsilon_qg(q1, q0 + j * q1)
    end
    Wc = Wc + minh([A_qp(q1, p) * power(2, 2, p) * iexp((Q(1, 2) - q0 - 9 * q1) * Q(p - 2, p)) / (1 - iexp(-q1 * Q(p - 2, p))) for p in ps])
    Wc = upper(Wc)
    P4 = upper((3 * ell_bar)^4 * 9 * qstar / (inv_a * inv_a))
    H3_bar = nothing; Qcaps = Dict{Int,Iv}(); qorder = Int[]
    for p in (8, 10, 12, 14, 16, 18, 20, 24, 32, 40, 48)
        p_star = Q(2 * p, p - 2); delta_p = 2 / p_star
        bestR = nothing
        for b in (Q(1), Q(3, 2), Q(2), Q(3), Q(4), Q(5), Q(6), Q(8))
            ab = upper(imin(Iv(1), iexp(Q(1, 2) - b)))
            rt = power(2 * a5 * (1 + ab), numerator(delta_p), denominator(delta_p)) * power(6 * b * a4, numerator(1 - delta_p), denominator(1 - delta_p)) * (1 + iexp((Q(1, 2) - b) * delta_p) / (1 - iexp(-b * delta_p)))
            bestR = bestR === nothing ? rt : imin(bestR, rt)
        end
        bestR = imin(bestR, power(2 * a5, p - 4, p) * power(6 * SQ2 * a4, 4, p))
        Ppart = p == 8 ? Iv(1) : power(xphi, numerator(Q(p - 8, 2 * p)), denominator(Q(p - 8, 2 * p)))
        qc = upper(2 * bestR * Ppart * power(P4, 2, p) * power(M_n(p ÷ 2), 1, p))
        Qcaps[p] = qc; push!(qorder, p)
        for pp in qorder
            pp == p && continue
            qq = Qcaps[pp]
            th = Q(pp, p); t = 1 - th
            qc = imin(qc, power(4 * a5 * H_bar, numerator(t), denominator(t)) * power(qq, numerator(th), denominator(th)))
        end
        Qcaps[p] = upper(qc)
        cc = upper(power((qc * power(M_n(p ÷ 2), 1, p))^2 + 4 * upper(c0)^2 * xphi, 1, 2))
        H3_bar = H3_bar === nothing ? cc : imin(H3_bar, cc)
    end
    L3_bar = upper(2 * a5 * H3_bar)
    two_kbar4 = upper(4 * a5 * H_bar * H_bar + 2 * upper(c0) * xphi)
    e_even = parity_cap_capped(inv_a, ol, O, true, Amax)
    e_even = upper(imin(e_even, xphi)); e_odd = upper(imin(a0 * a0 * O, xphi))
    function partH(E_part, even)
        best = H_bar * H_bar
        for p in (6, 8, 10, 12, 14, 16, 18, 20, 24, 32, 40, 48)
            P4part = even ? P4 : upper(imin(imin(P4, 36 * a0 * a0 * ell_bar^3 * M_n(2)), Q(4, 3) * a0 * a0 * (H_bar * power(imax(Iv(0), P4 - lower(c0) * position_lo * position_lo), 1, 2) + upper(c0) * xphi)))
            cap = power(E_part, p - 4, p) * power(P4part, 2, p) * power(M_n(p ÷ 2), 2, p)
            even && (cap = imax(Iv(0), cap - lower(c0)))
            best = imin(best, cap)
        end
        upper(best)
    end
    H_even = partH(e_even, true); H_odd = partH(e_odd, false)
    de = upper(2 * a5)
    do_ = upper(a0 * a0)
    cross_e = upper(imin(imin(4 * a5 * H_bar * H_bar, 8 * a5 * H_bar * power(H_even, 1, 2)), 2 * de * H_even + 4 * a0 * power(de * H_even * H_odd, 1, 2)))
    plus = upper(cross_e + 2 * upper(c0) * e_odd - 2 * lower(c0) * position_lo)
    minus = upper(2 * do_ * H_odd + 2 * upper(c0) * e_even)
    two_kbar4 = upper(imin(two_kbar4, imax(plus, minus)))
    signed = upper(H_bar * power(xphi, 1, 2))
    for tau in (Q(1, 4), Q(1, 2), Q(2, 3), Q(3, 4), Q(4, 5), Q(5, 4), Q(4, 3), Q(3, 2), Q(2), Q(4))
        if tau >= 1
            t1 = xphi + (tau - 1) * e_even; t2 = H_bar * H_bar / tau + (1 - 1 / tau) * H_odd
        else
            t1 = tau * xphi + (1 - tau) * e_odd; t2 = H_bar * H_bar + (1 / tau - 1) * H_even
        end
        signed = imin(signed, upper(power(t1 * t2, 1, 2)))
    end
    A = imin(A, signed / (2 * M0))
    M0, (K1, K2, Jsrc + K1, A, upper(c0)), (Wc, Sigma, L3_bar, two_kbar4, H_bar, H3_bar, xphi)
end
