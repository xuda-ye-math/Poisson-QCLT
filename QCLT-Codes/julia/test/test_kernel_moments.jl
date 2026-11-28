# Exact check of the fourth moments of the kernels:
#   int (y - theta)^4 |d_y^j p_tau|^2 dy = P_j(tau) / (2 sqrt(pi)),  theta = 3 (j + 1/2) tau,  j = 2, ..., 5,
# and of the second moments ((4j-1)/(4j-2) + 9 (j + 1/2) tau^2) Gamma(j + 1/2) / (2 pi).
# The Fourier transform of d_y^j p_tau is g(xi) = (i xi)^j exp(-xi^2/2 - i tau xi^3). With D = i d_xi - theta,
#   D g = g u,  u = A + i B,  A = 3 tau xi^2 - theta,  B = j / xi - xi,
#   D^2 g = g (u^2 + i u'),  Re = A^2 - B^2 + j / xi^2 + 1,  Im = 2 A B + 6 tau xi.
# A polynomial is a Dict (power of xi, power of tau) => rational coefficient.
const P = Dict{Tuple{Int,Int},Rational{BigInt}}
add(a::P, b::P) = (c = copy(a); for (k, v) in b; c[k] = get(c, k, 0 // 1) + v; end; c)
scale(a::P, s) = P(k => v * s for (k, v) in a)
function mul(a::P, b::P)
    c = P()
    for (k1, v1) in a, (k2, v2) in b
        k = (k1[1] + k2[1], k1[2] + k2[2]); c[k] = get(c, k, 0 // 1) + v1 * v2
    end
    c
end
"int xi^(2n) exp(-xi^2) d xi / sqrt(pi) = (2n-1)!! / 2^n"
gm(n::Int) = prod(big(2 * i - 1) for i in 1:n; init = big(1)) // big(2)^n
"Integral of xi^(2j) exp(-xi^2) q(xi, tau) d xi / sqrt(pi), as a polynomial in tau."
function integrate(q::P, j::Int)
    out = Dict{Int,Rational{BigInt}}()
    for ((kx, kt), v) in q
        v == 0 && continue
        e = kx + 2 * j
        (iseven(e) && e >= 0) || error("odd or negative power")
        out[kt] = get(out, kt, 0 // 1) + v * gm(e ÷ 2)
    end
    out
end
for j in 2:5
    th = 3 * (big(2 * j + 1) // 2)
    A = P((2, 1) => 3 // 1, (0, 1) => -th)
    B = P((-1, 0) => big(j) // 1, (1, 0) => -1 // 1)
    second = integrate(add(mul(A, A), mul(B, B)), j)
    Re = add(add(mul(A, A), scale(mul(B, B), -1 // 1)), P((-2, 0) => big(j) // 1, (0, 0) => 1 // 1))
    Im = add(scale(mul(A, B), 2 // 1), P((1, 1) => 6 // 1))
    fourth = integrate(add(mul(Re, Re), mul(Im, Im)), j)
    g0 = gm(j)
    println("j = ", j, ": second moment / Gamma(j + 1/2) = ", second[0] / g0, " + ", second[2] / g0, " tau^2",
        "   expected ", big(4 * j - 1) // big(4 * j - 2), " + ", 9 * (big(2 * j + 1) // 2), " tau^2")
    println("        P_j = ", fourth[0], " + ", fourth[2], " tau^2 + ", fourth[4], " tau^4")
end
