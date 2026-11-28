# Lower bound of the rate lambda (display "rate lower" of Theorem "decay" of QCLT-Manifold), for m = 1:
#
#   lower(K, gamma) = m gamma / (gamma^2 + 2 sqrt((sqrt(5) - 1) / 2) gamma sqrt(m) + (3 + sqrt(5)) / 2 m + K)
#
# Output (in this folder):
#   lambda_lower_grid.csv    lower bound on the grid, row i = gamma_i, column j = K_j
#   optimal_gamma_lower.csv  columns K, gamma that maximizes the lower bound, lower bound at this gamma
#
# The grid of K and gamma is the one of rate.jl (axes.csv).  Run:  julia rate_lower.jl

using DelimitedFiles

const M = 1.0                 # Poincare constant, fixed
const K_MAX = 4.0             # range of K: [0, K_MAX]
const GAMMA_MAX = 4.0         # range of gamma: [0, GAMMA_MAX]
const N_GRID = 401            # grid points in each direction

"Lower bound of the rate lambda."
function lower_rate(K, gamma, m)
    a = 2 * sqrt((sqrt(5) - 1) / 2)
    b = (3 + sqrt(5)) / 2
    return m * gamma / (gamma^2 + a * gamma * sqrt(m) + b * m + K)
end

"The gamma in [0, GAMMA_MAX] that maximizes the lower bound for a given K: grid search, then golden section."
function optimal_gamma_lower(K, m)
    gammas = range(0.0, GAMMA_MAX; length = 4001)
    i = argmax([lower_rate(K, g, m) for g in gammas])
    lo = gammas[max(i - 1, 1)]
    hi = gammas[min(i + 1, length(gammas))]
    phi = (sqrt(5) - 1) / 2
    while hi - lo > 1e-12
        a = hi - phi * (hi - lo)
        b = lo + phi * (hi - lo)
        if lower_rate(K, a, m) < lower_rate(K, b, m)
            lo = a
        else
            hi = b
        end
    end
    g = (lo + hi) / 2
    return g, lower_rate(K, g, m)
end

Ks = collect(range(0.0, K_MAX; length = N_GRID))
gammas = collect(range(0.0, GAMMA_MAX; length = N_GRID))

lower_grid = [lower_rate(K, gamma, M) for gamma in gammas, K in Ks]
optimal = [optimal_gamma_lower(K, M) for K in Ks]

writedlm(joinpath(@__DIR__, "lambda_lower_grid.csv"), lower_grid, ',')
writedlm(joinpath(@__DIR__, "optimal_gamma_lower.csv"),
         hcat(Ks, first.(optimal), last.(optimal)), ',')

println("largest lower bound on the grid: ", maximum(lower_grid))
for K in (0.0, 1.0, 2.0, 4.0)
    g, l = optimal_gamma_lower(K, M)
    closed = sqrt((3 + sqrt(5)) / 2 * M + K)   # stationary point of the lower bound in gamma
    println("K = ", K, ": optimal gamma = ", round(g; digits = 6), " (closed form ", round(closed; digits = 6),
            "), lower bound = ", round(l; digits = 6))
end
