# Geometry constants depending only on x = log(alpha) in an interval [x_lo, x_hi]:
#   z  = 1/alpha,  w = 1 - z,  b0 = z^2 + w^2                       (`eq: zw`)
#   b3 : upper bound of lambda_0 / (3 lambda)                        (Lemma `lem: rate`, `eq: geom consts`)
#   b4 : upper bound of lambda_0 ||R|| / 2                           (Lemma `lem: energy`, `eq: geom consts`)
#   b5 : upper bound of ||P||^2 / (2 c) = x_phi / 2                  (Lemma `lem: energy`, `eq: geom consts`)

@isdefined(Iv) || include(joinpath(@__DIR__, "interval.jl"))

const C_BLK = Q(3436071, 1000000)

struct Geometry
    x::Iv; z::Iv; w::Iv; b0::Iv; b3::Iv; b4::Iv; b5::Iv; ell::Iv
end

function geom0(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:geom0_cache, Tuple{Rat,Rat}, Geometry), (x_lo, x_hi)) do
        x = interval(x_lo, x_hi); z = iexp(-x); w = 1 - z; b5 = z * z / 2 + w * w; b0 = z * z + w * w
        b1_lo = w / power(w * w + (z + KAPPA * w)^2, 1, 2)
        b1_hi = w / power(w * w + (z + w * b1_lo)^2, 1, 2)
        b3 = imin((z * z + 2 * KAPPA * z * w + (3 + SQ5) / 2 * w * w) / 3, (2 * w * w + (z + w * b1_hi)^2) / 3)
        dn = (SQ15 * w + power(Q(3, 2) * w * w + 4 * z * power(b0, 1, 2), 1, 2))^2 / 8
        an = Q(3, 2) * w * w + z * z; dn2 = (an + power(an * an + 4 * z * z * w * w, 1, 2)) / 4
        b4 = imin(imin(b5, dn), dn2)
        a1 = Q(3, 2) * w * w; a2 = w * w + z * z; dif = a1 - a2
        dif2 = Iv((dif.l <= 0 <= dif.h) ? big(0) : fld(min(dif.l * dif.l, dif.h * dif.h), S), cld(max(dif.l * dif.l, dif.h * dif.h), S))
        b5 = imin(b5, (a1 + a2 + power(dif2 + 4 * z * z * w * w, 1, 2)) / 4)
        ell = imin((Q(5, 2) + LN2) * b3, C_BLK * power(Q(2, 3) * b4 * b3, 1, 2))
        Geometry(x, z, w, b0, b3, b4, b5, ell)
    end
end

"geom0 tightened by b2 (largest eigenvalue of the 3 x 3 resolvent matrix, by bisection)."
function geom1(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:geom1_cache, Tuple{Rat,Rat}, Geometry), (x_lo, x_hi)) do
        g = geom0(x_lo, x_hi)
        Z = hrat(g.z); W = hrat(g.w); A = Z * Z; B = W * W
        low = Q(0); high = A + Q(3, 2) * B + 2 * Z * W + 1
        for _ in 1:24
            t = (low + high) / 2
            if t > B / 2 && t > A + B + B * B / (2 * (t - B / 2)) + A * B / t
                high = t
            else
                low = t
            end
        end
        b4 = imin(g.b4, Iv(high / 2))
        ell = imin((Q(5, 2) + LN2) * g.b3, C_BLK * power(Q(2, 3) * b4 * g.b3, 1, 2))
        Geometry(g.x, g.z, g.w, g.b0, g.b3, b4, g.b5, ell)
    end
end

"Upper bound of b3 = lambda_0 / (3 lambda) from the root b1 of the rate equation at K = 0."
function root_rate(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:rate_cache, Tuple{Rat,Rat}, Iv), (x_lo, x_hi)) do
        n = max(1, min(32, Int(cld(numerator(x_hi - x_lo) * 256, denominator(x_hi - x_lo)))))
        vals = Rat[]
        for i in 0:(n - 1)
            z = iexp(-interval(x_lo + (x_hi - x_lo) * Q(i, n), x_lo + (x_hi - x_lo) * Q(i + 1, n)))
            zl = lrat(z); zh = hrat(z)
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

"Geometry of a cell: b3, b4, and b5 are uniform upper bounds on [x_lo, x_hi] (maxima over at most 16 subintervals)."
function geom(x_lo::Rat, x_hi::Rat)
    get!(tls_cache(:geom_cache, Tuple{Rat,Rat}, Geometry), (x_lo, x_hi)) do
        g = geom1(x_lo, x_hi)
        n = max(1, min(16, Int(cld(numerator(x_hi - x_lo) * 128, denominator(x_hi - x_lo)))))
        sub = [geom1(x_lo + (x_hi - x_lo) * Q(i, n), x_lo + (x_hi - x_lo) * Q(i + 1, n)) for i in 0:(n - 1)]
        cap(f) = (a = maximum(f(t).h for t in sub); Iv(a, a))
        b0_fn(t) = t * t + (1 - t) * (1 - t)
        zl = lrat(g.z); zh = hrat(g.z)
        b0_lo = (g.z.l <= fld(S, 2) <= g.z.h) ? Q(1, 2) : min(b0_fn(zl), b0_fn(zh))
        b0_hi = max(b0_fn(zl), b0_fn(zh))
        b0 = interval(b0_lo, b0_hi)
        Geometry(g.x, g.z, g.w, b0, upper(imin(cap(t -> t.b3), root_rate(x_lo, x_hi))), cap(t -> t.b4), cap(t -> t.b5), g.ell)
    end
end
