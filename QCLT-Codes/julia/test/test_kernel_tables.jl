# Verification of the kernel tables data/signed_kernel_table.txt and data/gaussian_kernel_table.txt, of the
# constants TABLE21 of tail.jl and of the constant 9817/10000 of newbound.
#
# Kernel: p_tau has the Fourier transform exp(-xi^2/2 - i tau xi^3), so that d_tau p_tau = d_y^3 p_tau and
#   p_tau^(n)(y) = (1/pi) int_0^infty xi^n exp(-xi^2/2) cos(xi y - tau xi^3 + n pi/2) d xi .
# For F_tau = p_tau^(j) - a p_tau^(j+4) the table states upper bounds of N(tau) = int |F_tau| dy
# at tau = 0 (first entry of "points") and on the cells [k/400, (k+1)/400] ("cells").
#
# Upper bound computed here on an interval [t0 - sig, t0 + sig] of the phase:
#   N(t0 + s) <= int |F_t0 + s F_t0'''| dy + (s^2/2) sup_t int |d_y^6 F_t| dy ,
# the first term is convex in s (maximum at s = -sig or sig), and the supremum is bounded by `eq: kernel second`
# of the paper (Carlson's inequality with the exact second moments). For G = F + s F''':
#   int |G| <= trapezoid sum of |G| on [-Y, Y] with the step delta + 2 Y delta^2 sup|G''| / 8 + tails,
#   sup |G''| <= (1/2pi) int |xi|^2 |multiplier| exp(-xi^2/2) d xi   (closed form),
#   |G(y)| <= C exp(-d |y|) by the shift of the contour to Im xi = d sign(y)   (C in closed form, d = 1),
# and the values G(y_i) are computed by the trapezoid rule in xi with the step 2 pi / PER, whose error is the sum of
# G(y_i + k PER), k != 0 (Poisson summation), plus the truncation at XI_MAX.
#
# Arithmetic: double precision, with the allowance ROUND for the rounding error of each value G(y_i) (a sum of
# fewer than 250 products, each below 100 in absolute value) and the factor 1 + 1e-12 on the final bound.
# This file does not use the interval arithmetic of interval.jl.
#
# Usage: julia test_kernel_tables.jl
include(joinpath(@__DIR__, "..", "src", "tail.jl"))      # TABLE21, GTAB, DATA
using Printf

const YMAX = 25.0; const PER = 100.0; const HX = 2 * pi / PER; const XI_MAX = 14.0; const DSH = 1.0
const ROUND = 1e-9
const AVALS = (0.0, 0.01, 0.02)

"Gamma((n+1)/2) for an integer n >= 0."
function ghalf(n::Int)
    if isodd(n)
        return prod(1.0:1.0:((n - 1) / 2); init = 1.0)
    end
    k = n ÷ 2
    sqrt(pi) * prod((2 * i - 1) / 2 for i in 1:k; init = 1.0)
end
"int over the line of |xi|^n exp(-xi^2/2)."
mabs(n::Int) = 2.0^((n + 1) / 2) * ghalf(n)
"`eq: kernel second`: upper bound of the L1 norm of p_tau^(n) for |tau| <= t (fixed: no spurious / 4)."
analytic_l1(n::Int, t::Float64) = (ghalf(2 * n)^2 * ((4 * n - 1) / (4 * n - 2) + 9 * (n + 0.5) * t^2))^0.25
"Upper bound of int (xi^2 + d^2)^(n/2) exp(-c xi^2) d xi."
shifted(n::Int, c::Float64, d::Float64) = max(1.0, 2.0^(n / 2 - 1)) * (ghalf(n) * c^(-(n + 1) / 2) + d^n * sqrt(pi / c))

"Sum of the error terms of the bound of int |F + s F'''| for |s| <= sig and |tau| <= tmax."
function errors(j::Int, a::Float64, sig::Float64, delta::Float64, tmax::Float64)
    c = 0.5 - 3 * tmax * DSH
    c > 0.1 || error("shift of the contour")
    C = exp(DSH^2 / 2 + tmax * DSH^3) / (2 * pi) *
        (shifted(j, c, DSH) + a * shifted(j + 4, c, DSH) + sig * (shifted(j + 3, c, DSH) + a * shifted(j + 7, c, DSH)))
    sup2 = (mabs(j + 2) + a * mabs(j + 6) + sig * (mabs(j + 5) + a * mabs(j + 9))) / (2 * pi)
    quad = 2 * YMAX * delta^2 * sup2 / 8
    tails = 2 * C * exp(-DSH * YMAX) / DSH
    alias = 2 * C * exp(-DSH * (PER - YMAX)) / (1 - exp(-DSH * PER))
    X = XI_MAX - HX
    trunc = 2 * (1 + 0.02 * X^4) * (1 + sig * X^3) * X^(j + 7) * exp(-X^2 / 2)     # crude bound of the truncated part
    quad + tails + 2 * YMAX * (alias + trunc + ROUND)
end

"Trapezoid sums in y of |F + sig F'''| and |F - sig F'''| for the three values of a."
function integrals(j::Int, tau::Float64, sig::Float64, delta::Float64)
    M = ceil(Int, XI_MAX / HX)
    xi = [m * HX for m in 1:M]
    w = [(HX / pi) * exp(-x * x / 2) for x in xi]
    c1 = w .* xi .^ j; c2 = w .* xi .^ (j + 4); c3 = w .* xi .^ (j + 3); c4 = w .* xi .^ (j + 7)
    ph = tau .* xi .^ 3
    # cos(phi + n pi/2) = pc cos(phi) + ps sin(phi)
    pcs(n) = ((1.0, 0.0), (0.0, -1.0), (-1.0, 0.0), (0.0, 1.0))[mod(n, 4) + 1]
    (pc0, ps0) = pcs(j); (pc3, ps3) = pcs(j + 3)
    ny = round(Int, 2 * YMAX / delta)
    acc = zeros(3, 2)
    for i in 0:ny
        y = -YMAX + i * delta
        s1 = 0.0; s2 = 0.0; s3 = 0.0; s4 = 0.0
        @inbounds for m in 1:M
            sn, cs = sincos(xi[m] * y - ph[m])
            u0 = pc0 * cs + ps0 * sn; u3 = pc3 * cs + ps3 * sn
            s1 += c1[m] * u0; s2 += c2[m] * u0; s3 += c3[m] * u3; s4 += c4[m] * u3
        end
        wt = (i == 0 || i == ny) ? delta / 2 : delta
        for (ia, a) in enumerate(AVALS)
            F = s1 - a * s2; T = s3 - a * s4
            acc[ia, 1] += wt * abs(F + sig * T); acc[ia, 2] += wt * abs(F - sig * T)
        end
    end
    acc
end

"Upper bounds, for the three values of a, of the L1 norm of p_tau^(j) - a p_tau^(j+4) for all tau in [tlo, thi]."
function interval_bound(j::Int, tlo::Float64, thi::Float64, q::Int, delta::Float64)
    out = zeros(3)
    half = (thi - tlo) / (2 * q); sig = half * (1 + 1e-9)
    for i in 0:(q - 1)
        acc = integrals(j, tlo + (2 * i + 1) * half, sig, delta)
        for ia in 1:3
            out[ia] = max(out[ia], acc[ia, 1], acc[ia, 2])
        end
    end
    for (ia, a) in enumerate(AVALS)
        out[ia] += errors(j, a, sig, delta, thi) + sig^2 / 2 * (analytic_l1(j + 6, thi) + a * analytic_l1(j + 10, thi))
        out[ia] *= 1 + 1e-12
    end
    out
end

"Upper bounds of the L1 norm at tau = 0."
function point_bound(j::Int, delta::Float64)
    acc = integrals(j, 0.0, 0.0, delta)
    [(acc[ia, 1] + errors(j, a, 0.0, delta, 0.0)) * (1 + 1e-12) for (ia, a) in enumerate(AVALS)]
end

function read_signed()
    points = Dict{Tuple{Int,Int},Vector{BigInt}}(); cells = Dict{Tuple{Int,Int},Vector{BigInt}}()
    for line in eachline(joinpath(DATA, "signed_kernel_table.txt"))
        startswith(line, "#") && continue
        t = split(line); key = (parse(Int, t[1]), parse(Int, t[2])); v = parse.(BigInt, t[4:end])
        t[3] == "points" ? (points[key] = v) : (cells[key] = v)
    end
    points, cells
end
"A double below the table entry (units 10^-24)."
below(v::BigInt) = Float64(big(v) // big(10)^24) * (1 - 1e-15)

const LEVELS = ((2, 2e-3), (4, 1e-3), (8, 5e-4), (16, 2.5e-4))

function main()
    points, cells = read_signed()
    bad = 0
    # 1. values at tau = 0
    for j in 1:5
        b = point_bound(j, 5e-4)
        for m in 0:2
            v = below(points[(j, m)][1]); ok = b[m + 1] <= v
            @printf("point  j = %d  m = %d  computed %.9f  table %.9f  margin %.2e  %s\n", j, m, b[m + 1], v, v - b[m + 1], ok ? "ok" : "FAIL")
            ok || (bad += 1)
        end
        flush(stdout)
    end
    # 2. cells of the signed table
    for j in 2:5
        ncell = length(cells[(j, 0)])
        (length(cells[(j, 1)]) == ncell && length(cells[(j, 2)]) == ncell) || error("cells")
        worst = fill(Inf, 3); level_used = 0
        for k in 0:(ncell - 1)
            v = [below(cells[(j, m)][k + 1]) for m in 0:2]
            done = false
            for (lv, (q, delta)) in enumerate(LEVELS)
                b = interval_bound(j, k / 400, (k + 1) / 400, q, delta)
                if all(b .<= v)
                    for ia in 1:3
                        worst[ia] = min(worst[ia], (v[ia] - b[ia]) / v[ia])
                    end
                    level_used = max(level_used, lv); done = true
                    break
                end
            end
            if !done
                bad += 1; println("FAIL cell  j = ", j, "  k = ", k)
            end
        end
        @printf("cells  j = %d  %d cells, smallest relative margins (m = 0, 1, 2): %.2e %.2e %.2e, finest level used %d\n", j, ncell, worst[1], worst[2], worst[3], level_used)
        flush(stdout)
    end
    # 3. table of tail.jl with cells of width 1/1000: each entry against the cells of the signed table that meet its cell
    for j in (2, 3)
        fine_cells = GTAB[j]; direct_count = 0
        for kf in 0:(length(fine_cells) - 1)
            lo = (2 * kf) ÷ 5; hi = cld(2 * (kf + 1), 5) - 1
            if hi < length(cells[(j, 0)]) && fine_cells[kf + 1] >= maximum(cells[(j, 0)][(lo + 1):(hi + 1)])
                continue
            end
            direct_count += 1
            v = below(fine_cells[kf + 1]); done = false
            for (q, delta) in LEVELS
                b = interval_bound(j, kf / 1000, (kf + 1) / 1000, max(1, q ÷ 2), delta)
                if b[1] <= v
                    done = true
                    break
                end
            end
            if !done
                bad += 1; println("FAIL fine cell  j = ", j, "  k = ", kf)
            end
        end
        println("fine table  j = ", j, "  ", length(fine_cells), " cells, ", direct_count, " of them computed directly")
        flush(stdout)
    end
    # 4. TABLE21 (cells of width 1/100) and the constant 9817/10000 for phases up to 2 (1/4) / (3 sqrt 3) < 39/400
    for j in (2, 3), kk in 1:12
        need = maximum(cells[(j, 0)][(4 * (kk - 1) + 1):(4 * kk)])
        if big(TABLE21[j][kk]) * big(10)^20 < need
            bad += 1; println("FAIL TABLE21  j = ", j, "  k = ", kk)
        end
    end
    # In newbound the number h20 bounds an average over the phase of the prefix maximum g(t) = sup of the norm over
    # |tau| <= t (its other candidates are g(tau_max) and an upper Riemann sum of the average over [0, tau_max]).
    # g is nondecreasing, so its average over [0, t] is nondecreasing in t, and for t <= 39/400 it is at most the
    # mean of the prefix maxima of the first 39 cells.
    pref = accumulate(max, cells[(2, 0)][1:39]; init = points[(2, 0)][1])
    mean39 = sum(pref) // 39
    @printf("average of the prefix maximum over [0, 39/400], j = 2: %.9f (constant 0.9817)\n", Float64(mean39 // big(10)^24))
    if big(9817) * big(10)^20 < mean39
        bad += 1; println("FAIL constant 9817/10000")
    end
    println("TABLE21 and the constant 9817/10000 compared with the signed table")
    bad == 0 || (println("failures: ", bad); exit(1))
    println("PASS")
end

main()
