# Multiprocess envelope test of Cases 1..7, independent of coefficients.jl.
# Usage: JULIA_WORKERS=16 MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/test/test_heat.jl [CASE ...]
include(joinpath(@__DIR__, "..", "src", "geometry.jl"))
include(joinpath(@__DIR__, "..", "src", "heat.jl"))
using Printf

prat(s) = (t = split(s, "/"); length(t) == 1 ? Q(parse(BigInt, t[1])) : Q(parse(BigInt, t[1]), parse(BigInt, t[2])))

function ceil_dec15(v::BigInt)
    u = cld(v, big(10)^9)
    ip, fp = divrem(u, big(10)^15)
    return string(ip, ".", lpad(string(fp), 15, '0'))
end

function trim_memory()
    GC.gc(true)
    @static if Sys.islinux()
        ccall(:malloc_trim, Cint, (Csize_t,), 0)
    end
end

function run_heat_worker(cid::Int, lo::Int, hi::Int)
    pfile = joinpath(@__DIR__, "..", "data", "cases", "case$(cid)_pieces.txt")
    nbad = 0; worst = big(0); idx = 0; done = 0
    for line in eachline(pfile)
        (startswith(line, "#") || isempty(strip(line))) && continue
        idx += 1
        idx < lo && continue
        idx > hi && break
        parts = split(line, " | ")
        t = split(parts[1])
        x0 = prat(t[1]); x1 = prat(t[2]); nu = prat(t[13]); eps_idx = parse(Int, t[14]); bound = parse(BigInt, t[15])
        B = Tuple(Iv(v, v) for v in parse.(BigInt, split(parts[2])))
        E = Tuple(Iv(v, v) for v in parse.(BigInt, split(parts[3])))
        a0 = upper(1 - iexp(-x1)); a5 = geom0(x0, x1).a5
        ans = L_star_bound(nu, B, E, eps_idx, a0, a5)
        val = (ans / (1 + x0)).h
        val > worst && (worst = val)
        (val != bound || bound >= 12 * S) && (nbad += 1)
        done += 1
        done % 50 == 0 && trim_memory()
    end
    println("RESULT ", nbad, " ", worst)
    flush(stdout)
end

function verify_case_heat(cid::Int, nworkers::Int)
    pfile = joinpath(@__DIR__, "..", "data", "cases", "case$(cid)_pieces.txt")
    lines = [l for l in eachline(pfile) if !startswith(l, "#") && !isempty(strip(l))]
    n = length(lines)
    t0 = time()
    if nworkers <= 1 || n < 100
        nbad = 0; worst = big(0)
        for i in 1:n
            parts = split(lines[i], " | ")
            t = split(parts[1])
            x0 = prat(t[1]); x1 = prat(t[2]); nu = prat(t[13]); eps_idx = parse(Int, t[14]); bound = parse(BigInt, t[15])
            B = Tuple(Iv(v, v) for v in parse.(BigInt, split(parts[2])))
            E = Tuple(Iv(v, v) for v in parse.(BigInt, split(parts[3])))
            a0 = upper(1 - iexp(-x1)); a5 = geom0(x0, x1).a5
            ans = L_star_bound(nu, B, E, eps_idx, a0, a5)
            val = (ans / (1 + x0)).h
            val > worst && (worst = val)
            (val != bound || bound >= 12 * S) && (nbad += 1)
        end
    else
        nw = min(nworkers, cld(n, 40))
        julia_exe = Base.julia_cmd()[1]
        script = @__FILE__
        chunks = Tuple{Int,Int}[]
        for k in 0:(nw - 1)
            lo = div(k * n, nw) + 1
            hi = div((k + 1) * n, nw)
            lo <= hi && push!(chunks, (lo, hi))
        end
        wresults = Vector{Tuple{Int,BigInt}}(undef, length(chunks))
        @sync for (wi, (lo, hi)) in enumerate(chunks)
            @async begin
                cmd = addenv(`$julia_exe -t 1 --heap-size-hint=400M $script --worker $cid $lo $hi`, "MALLOC_ARENA_MAX" => "2")
                out = read(cmd, String)
                res_line = ""
                for ln in split(out, '\n')
                    startswith(ln, "RESULT ") && (res_line = ln)
                end
                isempty(res_line) && error("Heat worker $wi (Case $cid [$lo:$hi]) produced no RESULT: $out")
                parts = split(res_line)
                wresults[wi] = (parse(Int, parts[2]), parse(BigInt, parts[3]))
            end
        end
        nbad = sum(r[1] for r in wresults)
        worst = maximum(r[2] for r in wresults)
    end
    @printf("Case %d heat test: %5d pieces, %d failures, max <= %s (%.2fs, %d workers)\n",
            cid, n, nbad, ceil_dec15(worst), time() - t0, nworkers)
    flush(stdout)
    nbad == 0 || error("Case $cid heat test failed ($nbad failures)")
    return n, worst
end

function main()
    if length(ARGS) == 4 && ARGS[1] == "--worker"
        run_heat_worker(parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4]))
        return
    end
    cases = isempty(ARGS) ? collect(1:7) : parse.(Int, ARGS)
    nworkers = parse(Int, get(ENV, "JULIA_WORKERS", "16"))
    total = 0; gworst = big(0)
    for c in cases
        n, w = verify_case_heat(c, nworkers)
        total += n; gworst = max(gworst, w)
    end
    @printf("PASS: all %d pieces heat-verified bit-for-bit exact, global max <= %s < 12\n",
            total, ceil_dec15(gworst))
end

main()
