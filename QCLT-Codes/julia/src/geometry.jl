# Geometry constants depending only on x = log(alpha) in an interval [x_lo, x_hi]:
#   inv_a = 1/alpha,  a0 = 1 - inv_a,  a1 = inv_a^2 + a0^2            (`eq: zw`)
#   a4    : upper bound of lambda_0 / (3 lambda)                      (Lemma `lem: rate`, `eq: geom consts`)
#   a5    : upper bound of lambda_0 ||R|| / 2                         (Lemma `lem: energy`, `eq: geom consts`)
#   a6    : upper bound of ||P||^2 / (2 c0) = x_phi / 2               (Lemma `lem: energy`, `eq: geom consts`)

@isdefined(Iv) || include(joinpath(@__DIR__, "interval.jl"))

const C_BLK = Q(3436071, 1000000)

struct Geometry
    x::Iv; inv_a::Iv; a0::Iv; a1::Iv; a4::Iv; a5::Iv; a6::Iv; ell::Iv
end

function geom0(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:geom0_cache, Tuple{Rat,Rat}, Geometry), (x_lo, x_hi)) do
        x = interval(x_lo, x_hi); inv_a = iexp(-x); a0 = 1 - inv_a; a6 = inv_a * inv_a / 2 + a0 * a0; a1 = inv_a * inv_a + a0 * a0
        a2_lo = a0 / power(a0 * a0 + (inv_a + KAPPA * a0)^2, 1, 2)
        a2_hi = a0 / power(a0 * a0 + (inv_a + a0 * a2_lo)^2, 1, 2)
        a4 = imin((inv_a * inv_a + 2 * KAPPA * inv_a * a0 + (3 + SQ5) / 2 * a0 * a0) / 3, (2 * a0 * a0 + (inv_a + a0 * a2_hi)^2) / 3)
        dn = (SQ15 * a0 + power(Q(3, 2) * a0 * a0 + 4 * inv_a * power(a1, 1, 2), 1, 2))^2 / 8
        an = Q(3, 2) * a0 * a0 + inv_a * inv_a; dn2 = (an + power(an * an + 4 * inv_a * inv_a * a0 * a0, 1, 2)) / 4
        a5 = imin(imin(a6, dn), dn2)
        d1 = Q(3, 2) * a0 * a0; d2 = a0 * a0 + inv_a * inv_a; dif = d1 - d2
        dif2 = Iv((dif.l <= 0 <= dif.h) ? big(0) : fld(min(dif.l * dif.l, dif.h * dif.h), S), cld(max(dif.l * dif.l, dif.h * dif.h), S))
        a6 = imin(a6, (d1 + d2 + power(dif2 + 4 * inv_a * inv_a * a0 * a0, 1, 2)) / 4)
        ell = imin((Q(5, 2) + LN2) * a4, C_BLK * power(Q(2, 3) * a5 * a4, 1, 2))
        Geometry(x, inv_a, a0, a1, a4, a5, a6, ell)
    end
end

"geom0 tightened by a3 (largest eigenvalue of the 3 x 3 resolvent matrix, by bisection)."
function geom1(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:geom1_cache, Tuple{Rat,Rat}, Geometry), (x_lo, x_hi)) do
        g = geom0(x_lo, x_hi)
        Z = hrat(g.inv_a); W = hrat(g.a0); A = Z * Z; B = W * W
        low = Q(0); high = A + Q(3, 2) * B + 2 * Z * W + 1
        for _ in 1:24
            t = (low + high) / 2
            if t > B / 2 && t > A + B + B * B / (2 * (t - B / 2)) + A * B / t
                high = t
            else
                low = t
            end
        end
        a5 = imin(g.a5, Iv(high / 2))
        ell = imin((Q(5, 2) + LN2) * g.a4, C_BLK * power(Q(2, 3) * a5 * g.a4, 1, 2))
        Geometry(g.x, g.inv_a, g.a0, g.a1, g.a4, a5, g.a6, ell)
    end
end

"Upper bound of a4 = lambda_0 / (3 lambda) from the root a2 of the rate equation at K = 0."
function root_rate(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:rate_cache, Tuple{Rat,Rat}, Iv), (x_lo, x_hi)) do
        n = max(1, min(32, Int(cld(numerator(x_hi - x_lo) * 256, denominator(x_hi - x_lo)))))
        vals = Rat[]
        for i in 0:(n - 1)
            inv_a = iexp(-interval(x_lo + (x_hi - x_lo) * Q(i, n), x_lo + (x_hi - x_lo) * Q(i + 1, n)))
            zl = lrat(inv_a); zh = hrat(inv_a)
            if zl == 1
                push!(vals, Q(1, 3)); continue
            end
            ratio = zl / (1 - zl)
            a = Q(0); b = Q(1)
            for _ in 1:28
                t = (a + b) / 2
                if t * t * (1 + (ratio + t)^2) >= 1
                    b = t
                else
                    a = t
                end
            end
            b * b * (1 + (ratio + b)^2) >= 1 || error("root_rate")
            rr(Z) = (2 * (1 - Z)^2 + (Z + (1 - Z) * b)^2) / 3
            push!(vals, max(rr(zl), rr(zh)))
        end
        upper(Iv(maximum(vals)))
    end
end

"Geometry of a cell: a4, a5, and a6 are uniform upper bounds on [x_lo, x_hi] (maxima over at most 16 subintervals)."
function geom(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:geom_cache, Tuple{Rat,Rat}, Geometry), (x_lo, x_hi)) do
        g = geom1(x_lo, x_hi)
        n = max(1, min(16, Int(cld(numerator(x_hi - x_lo) * 128, denominator(x_hi - x_lo)))))
        sub = [geom1(x_lo + (x_hi - x_lo) * Q(i, n), x_lo + (x_hi - x_lo) * Q(i + 1, n)) for i in 0:(n - 1)]
        cap(f) = (a = maximum(f(t).h for t in sub); Iv(a, a))
        a1_fn(t) = t * t + (1 - t) * (1 - t)
        zl = lrat(g.inv_a); zh = hrat(g.inv_a)
        a1_lo = (g.inv_a.l <= fld(S, 2) <= g.inv_a.h) ? Q(1, 2) : min(a1_fn(zl), a1_fn(zh))
        a1_hi = max(a1_fn(zl), a1_fn(zh))
        a1 = interval(a1_lo, a1_hi)
        Geometry(g.x, g.inv_a, g.a0, a1, upper(imin(cap(t -> t.a4), root_rate(x_lo, x_hi))), cap(t -> t.a5), cap(t -> t.a6), g.ell)
    end
end
