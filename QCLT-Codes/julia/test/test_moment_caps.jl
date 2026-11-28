# Exact verification of the lines of data/moment_caps.txt from rational dual certificates: the lines
# "LOCAL N k tmin value" (this first part of the file) and the lines "CAP N k value" (the part on the general bounds).
#
# Setting. X = f / (lambda_0 D_0), m_j = mu(|X|^j), t = 9 O s with t >= tmin and m_2 <= k. The unknowns are
#   y_j = m_j / (t D_j),  j = 2, ..., 2N,   0 <= y_j <= 1,
# with D_2 = k / tmin, D_3 = (2 + k) k / tmin, D_4 = 1, D_{2j} = prod_{a=3}^{j} (a^2 + k), D_{2j+1} = (j + 1 + k) D_{2j}.
# A certificate is a list of cuts with nonnegative weights. A cut is a linear inequality a . y <= b that holds for the
# moments: either the recurrence m_{2j} <= (j^2 + k) m_{2j-2}, or v' M(y) v >= 0 for a vector v and one of the matrices
# M(y) below, each of which is positive semidefinite for the moments (their entries are affine in y). For weights
# w_i >= 0, y_{2N} <= sum_i w_i b_i + sum_j max(0, (e_{2N} - sum_i w_i a_i)_j), since 0 <= y_j <= 1.
# The script recomputes this number for every certificate in exact rational arithmetic and compares it with the
# stored line. The files data/moment_certificates_local.json and data/moment_certificates_deficit.json are the
# collaborator's certificates (work/local_low_moment_certificates.json and work/deficit_moment_snapshot.json of the
# archive QCLT_11_80); this script does not prove that the matrices are positive semidefinite for the moments.
#
# Usage: julia test/test_moment_caps.jl
const R = Rational{BigInt}
rat(s::AbstractString) = (t = split(s, "/"); length(t) == 1 ? parse(BigInt, t[1]) // 1 : parse(BigInt, t[1]) // parse(BigInt, t[2]))
rat(x::Integer) = BigInt(x) // 1

# minimal reader of the JSON subset of the certificate files (objects, arrays, strings without escapes, integers)
function json(s::String)
    pos = Ref(1)
    ws() = while pos[] <= ncodeunits(s) && s[pos[]] in (' ', '\n', '\t', '\r'); pos[] += 1; end
    function value()
        ws(); c = s[pos[]]
        if c == '{'
            pos[] += 1; d = Dict{String,Any}(); ws()
            s[pos[]] == '}' && (pos[] += 1; return d)
            while true
                ws(); k = value(); ws(); s[pos[]] == ':' || error("json"); pos[] += 1
                d[k] = value(); ws()
                s[pos[]] == ',' ? (pos[] += 1) : (s[pos[]] == '}' ? (pos[] += 1; return d) : error("json"))
            end
        elseif c == '['
            pos[] += 1; a = Any[]; ws()
            s[pos[]] == ']' && (pos[] += 1; return a)
            while true
                push!(a, value()); ws()
                s[pos[]] == ',' ? (pos[] += 1) : (s[pos[]] == ']' ? (pos[] += 1; return a) : error("json"))
            end
        elseif c == '"'
            e = findnext('"', s, pos[] + 1); v = s[(pos[] + 1):(e - 1)]; pos[] = e + 1; return String(v)
        else
            e = pos[]
            while e <= ncodeunits(s) && (isdigit(s[e]) || s[e] == '-'); e += 1; end
            v = parse(BigInt, s[pos[]:(e - 1)]); pos[] = e; return v
        end
    end
    value()
end

fact(e) = factorial(big(e))

"The numbers D and the matrices; an entry is a vector of length 2N: coefficients of y_2, ..., y_{2N} and a constant."
function matrices(N::Int, k::R, tmin::R, deficit::Bool)
    D = Dict{Int,R}(2 => k / tmin, 3 => (2 + k) * k / tmin, 4 => R(1))
    for j in 3:N
        D[2j] = prod(R(a * a) + k for a in 3:j)
    end
    for j in 2:(N - 1)
        D[2j + 1] = D[2j] * (j + 1 + k)
    end
    n = 2N - 1
    lin(j, c) = (a = zeros(R, n + 1); a[j - 1] = D[j] * c; a)
    con(c) = (a = zeros(R, n + 1); a[n + 1] = c; a)
    # Gram matrix of the elliptic duality, tests 1 and sign(X)|X|^e
    es = vcat([1], collect(3:(N + 1))); sc = vcat([R(1)], [R(e * fact(e - 1), 2) for e in es[2:end]])
    m1 = Vector{Vector{Vector{R}}}()
    push!(m1, vcat([con(R(1, 9))], [lin(e + 1, 1 / s) for (e, s) in zip(es, sc)]))
    for (e, s) in zip(es, sc)
        push!(m1, vcat([lin(e + 1, 1 / s)], [(e == 1 && f == 1) ? con(1 / tmin) : lin(e + f - 2, R(e * f) / (s * t)) for (f, t) in zip(es, sc)]))
    end
    # Poincare inequality for the powers |X|^e
    es = collect(2:N); sc = [R(fact(e), 2) for e in es]
    m2 = [[lin(e + f - 2, (e * f + k) / (s * t)) + lin(e + f, -1 / (s * t)) for (f, t) in zip(es, sc)] for (e, s) in zip(es, sc)]
    # Hankel matrices of the moments
    es = collect(1:N); sc = [R(max(1, fact(e) ÷ 2)) for e in es]
    m3 = [[lin(e + f, 1 / (s * t)) for (f, t) in zip(es, sc)] for (e, s) in zip(es, sc)]
    es4 = collect(1:(N - 1)); sc4 = [R(max(1, fact(e) ÷ 2)) for e in es4]
    m4 = [[lin(e + f + 1, 1 / (s * t)) for (f, t) in zip(es4, sc4)] for (e, s) in zip(es4, sc4)]
    deficit || return D, [m1, m2, m3, m4]
    # Poincare deficit of the signed powers sign(X)|X|^i, with the exact first row (X is centered)
    esd = vcat([1], collect(3:N)); sd = [R(max(1, fact(e) ÷ 2)) for e in esd]
    de(i, j, a, b) = (i == 1 && j == 1) ? con(1 / tmin) + lin(2, R(-1)) :
        lin(i + j - 2, (i * j + ((i > 1 && j > 1) ? k : R(0))) / (a * b)) + lin(i + j, -1 / (a * b))
    m5 = [[de(i, j, a, b) for (j, b) in zip(esd, sd)] for (i, a) in zip(esd, sd)]
    D, [m1, m2, m3, m4, m5]
end

"The cut of an entry of a certificate: (a, b) with a . y <= b."
function cut(N, k, D, mats, entry)
    n = 2N - 1
    if entry[1] == "rec"
        j = Int(entry[2]); a = zeros(R, n); a[2j - 1] = D[2j]; a[2j - 3] = -(j * j + k) * D[2j - 2]
        d = maximum(abs.(a)); return a ./ d, R(0)
    end
    M = mats[Int(entry[2]) + 1]; v = [rat(x) for x in entry[3]]
    co = zeros(R, n + 1)
    for a in eachindex(v), b in eachindex(v)
        co .+= (v[a] * v[b]) .* M[a][b]
    end
    d = maximum(abs.(co)); d > 0 || error("zero cut")
    (-co[1:n]) ./ d, co[n + 1] / d
end

function bound(rec, deficit::Bool)
    N = Int(rec["N"]); k = rat(rec["k"]); tmin = rat(rec["tmin"])
    D, mats = matrices(N, k, tmin, deficit); n = 2N - 1
    res = zeros(R, n); res[n] = 1; b = R(0)
    for (ent, w) in rec["active"]
        w = rat(w); w >= 0 || error("negative weight")
        a, bb = cut(N, k, D, mats, ent); res .-= w .* a; b += w * bb
    end
    b += sum(max(R(0), x) for x in res)
    haskey(rec, "bound") && (b == rat(rec["bound"]) || error("the bound of the certificate file is not reproduced"))
    N, k, tmin, b
end

# General bounds (lines "CAP N k value"). Unknowns y_j = m_{2j} / (9 s D_j), j = 2, ..., N, 0 <= y_j <= 1, with
# D_j = prod_{a=3}^{j} (a^2 + k) (so that y_j <= y_{j-1} is the recurrence). Matrices: the Gram matrix of the elliptic
# duality for the odd powers, the Poincare matrices and the Hankel matrices, each for the powers of one parity.
# A certificate with the key "j" bounds y_j inside the system of size N (N is then larger than j).
function general_matrices(N::Int, k::R)
    D = Dict{Int,R}(j => prod((R(a * a) + k for a in 3:j); init = R(1)) for j in 2:N)
    size = N - 1
    lin(j, c) = (a = zeros(R, size + 1); a[j - 1] = D[j] * c; a)
    con(c) = (a = zeros(R, size + 1); a[size + 1] = c; a)
    mats = Vector{Vector{Vector{Vector{R}}}}()
    es = collect(3:2:(N + 1)); sc = [R(e * fact(e - 1), 2) for e in es]
    m = [vcat([con(R(1, 9))], [lin((e + 1) ÷ 2, 1 / s) for (e, s) in zip(es, sc)])]
    for (e, s) in zip(es, sc)
        push!(m, vcat([lin((e + 1) ÷ 2, 1 / s)], [lin((e + f - 2) ÷ 2, R(e * f) / (s * t)) for (f, t) in zip(es, sc)]))
    end
    push!(mats, m)
    for parity in (0, 1)
        es = [e for e in 3:N if e % 2 == parity]; sc = [R(fact(e), 2) for e in es]
        push!(mats, [[lin((e + f - 2) ÷ 2, (e * f + k) / (s * t)) + lin((e + f) ÷ 2, -1 / (s * t)) for (f, t) in zip(es, sc)] for (e, s) in zip(es, sc)])
    end
    for parity in (0, 1)
        es = [e for e in 2:N if e % 2 == parity]; sc = [R(fact(e), 2) for e in es]
        push!(mats, [[lin((e + f) ÷ 2, 1 / (s * t)) for (f, t) in zip(es, sc)] for (e, s) in zip(es, sc)])
    end
    [x for x in mats if !isempty(x)]
end

function general_bound(rec)
    N = Int(rec["N"]); k = rat(rec["k"]); j = haskey(rec, "j") ? Int(rec["j"]) : N
    mats = general_matrices(N, k); size = N - 1
    res = zeros(R, size); res[j - 1] = 1; b = R(0)
    for (ent, w) in rec["active"]
        w = rat(w); w >= 0 || error("negative weight")
        if ent[1] == "rec"
            i = Int(ent[2]); (1 <= i < size) || error("recurrence index")
            res[i + 1] -= w; res[i] += w
        else
            M = mats[Int(ent[2]) + 1]; v = [rat(x) for x in ent[3]]; length(v) == length(M) || error("vector length")
            co = zeros(R, size + 1)
            for a in eachindex(v), c in eachindex(v)
                co .+= (v[a] * v[c]) .* M[a][c]
            end
            d = maximum(abs.(co)); d > 0 || error("zero cut")
            res .+= w .* (co[1:size] ./ d); b += w * co[size + 1] / d
        end
    end
    b += sum(max(R(0), x) for x in res)
    b == rat(rec["bound"]) || error("the bound of the certificate file is not reproduced")
    j, k, b
end

function main_general(data)
    stored = Dict{Tuple{Int,R},R}()
    for line in eachline(joinpath(data, "moment_caps.txt"))
        t = split(line)
        (length(t) == 4 && t[1] == "CAP") || continue
        stored[(parse(Int, t[2]), rat(t[3]))] = rat(t[4])
    end
    best = Dict{Tuple{Int,R},R}(); dir = joinpath(data, "moment_certificates_general"); n = 0
    for name in sort(readdir(dir))
        endswith(name, ".json") || continue
        x = json(read(joinpath(dir, name), String))
        for rec in (x isa Vector ? x : [x])
            j, k, b = general_bound(rec); n += 1
            best[(j, k)] = haskey(best, (j, k)) ? min(best[(j, k)], b) : b
        end
    end
    println("general certificates recomputed: ", n, "; keys ", length(best), "; stored CAP lines ", length(stored)); flush(stdout)
    ok = true
    for (key, v) in stored
        if !haskey(best, key)
            println("NO CERTIFICATE for CAP ", key[1], " ", key[2]); ok = false
        elseif best[key] != v
            println("DIFFERENT: CAP ", key[1], " ", key[2], " stored ", Float64(v), " certificates ", Float64(best[key])); ok = false
        end
    end
    ok ? println("PASS: every CAP line of data/moment_caps.txt is the smallest bound of its certificates") : println("FAIL (general bounds)")
    ok
end

function main()
    data = joinpath(@__DIR__, "..", "data")
    main_general(data) || exit(1)
    stored = Dict{Tuple{Int,R,R},Vector{R}}()
    for line in eachline(joinpath(data, "moment_caps.txt"))
        t = split(line)
        (length(t) == 5 && t[1] == "LOCAL") || continue
        push!(get!(stored, (parse(Int, t[2]), rat(t[3]), rat(t[4])), R[]), rat(t[5]))
    end
    nstored = sum(length(v) for v in values(stored)); found = 0; total = 0
    for (name, deficit) in (("moment_certificates_local.json", false), ("moment_certificates_deficit.json", true))
        recs = json(read(joinpath(data, name), String))
        for rec in recs
            N, k, tmin, b = bound(rec, deficit); total += 1
            if haskey(stored, (N, k, tmin)) && b in stored[(N, k, tmin)]
                found += 1
            else
                println("NOT STORED: ", name, " N = ", N, ", k = ", k, ", tmin = ", tmin, ", bound ", Float64(b))
            end
        end
        println(name, ": ", length(recs), " certificates recomputed"); flush(stdout)
    end
    println("certificates ", total, ", equal to a stored line ", found, ", stored LOCAL lines ", nstored)
    (found == total && total == nstored) ? println("PASS: every LOCAL line of data/moment_caps.txt is the bound of a certificate") : (println("FAIL"); exit(1))
end
main()
