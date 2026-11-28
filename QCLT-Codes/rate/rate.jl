# Rate lambda of the L^2 decay (Theorem "decay" of QCLT-Manifold), for m = 1.
#
#   beta   : the positive root of  beta^2 (1 + K/m + (gamma/sqrt(m) + beta)^2) = 1
#   lambda : gamma beta^2 / (1 + beta^2)
#
# Output (in this folder):
#   lambda_grid.csv    lambda on the grid, row i = gamma_i, column j = K_j
#   axes.csv           the grid values of K (first row) and gamma (second row)
#   optimal_gamma.csv  columns K, gamma that maximizes lambda, lambda at this gamma
#
# Run:  julia rate.jl

using DelimitedFiles

const M = 1.0                 # Poincare constant, fixed
const K_MAX = 4.0             # range of K: [0, K_MAX]
const GAMMA_MAX = 4.0         # range of gamma: [0, GAMMA_MAX]
const N_GRID = 401            # grid points in each direction

"Positive root beta of beta^2 (1 + K/m + (gamma/sqrt(m) + beta)^2) = 1, by bisection on [0, 1]."
function root_beta(K, gamma, m)
    g(beta) = beta^2 * (1 + K / m + (gamma / sqrt(m) + beta)^2) - 1
    lo, hi = 0.0, 1.0         # g(0) = -1 < 0 and g(1) >= K/m + (gamma/sqrt(m) + 1)^2 > 0
    while hi - lo > 1e-15
        mid = (lo + hi) / 2
        if g(mid) < 0
            lo = mid
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

"Rate lambda = gamma beta^2 / (1 + beta^2)."
function rate(K, gamma, m)
    beta = root_beta(K, gamma, m)
    return gamma * beta^2 / (1 + beta^2)
end

"The gamma in [0, GAMMA_MAX] that maximizes lambda for a given K: grid search, then golden section."
function optimal_gamma(K, m)
    gammas = range(0.0, GAMMA_MAX; length = 4001)
    i = argmax([rate(K, g, m) for g in gammas])
    lo = gammas[max(i - 1, 1)]
    hi = gammas[min(i + 1, length(gammas))]
    phi = (sqrt(5) - 1) / 2
    while hi - lo > 1e-12
        a = hi - phi * (hi - lo)
        b = lo + phi * (hi - lo)
        if rate(K, a, m) < rate(K, b, m)
            lo = a
        else
            hi = b
        end
    end
    g = (lo + hi) / 2
    return g, rate(K, g, m)
end

Ks = collect(range(0.0, K_MAX; length = N_GRID))
gammas = collect(range(0.0, GAMMA_MAX; length = N_GRID))

lambda_grid = [rate(K, gamma, M) for gamma in gammas, K in Ks]
optimal = [optimal_gamma(K, M) for K in Ks]

writedlm(joinpath(@__DIR__, "lambda_grid.csv"), lambda_grid, ',')
writedlm(joinpath(@__DIR__, "axes.csv"), [Ks'; gammas'], ',')
writedlm(joinpath(@__DIR__, "optimal_gamma.csv"),
         hcat(Ks, first.(optimal), last.(optimal)), ',')

println("grid: ", N_GRID, " x ", N_GRID, ", K in [0, ", K_MAX, "], gamma in [0, ", GAMMA_MAX, "], m = ", M)
println("largest lambda on the grid: ", maximum(lambda_grid))
for K in (0.0, 1.0, 2.0, 4.0)
    g, l = optimal_gamma(K, M)
    println("K = ", K, ": optimal gamma = ", round(g; digits = 6), ", lambda = ", round(l; digits = 6))
end
