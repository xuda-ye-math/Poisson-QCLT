# Multiprocess / multithreaded exact fixed-point interval verifier for QCLT-Sharp (Theorem `thm: scalar`, C = 12),
# covering all 20,083 pieces in Cases 1..7 (0 <= log(alpha) <= 14) and Case 8 (log(alpha) > 14).
#
# Usage:
#   JULIA_WORKERS=16 JULIA_BATCH_SIZE=80 MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/src/verify_all.jl
#   JULIA_WORKERS=16 JULIA_BATCH_SIZE=80 MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/src/verify_all.jl 1 2 8

include(joinpath(@__DIR__, "tail.jl"))
using Printf, Dates, SHA

const CASE_SPECS = [
    (1, Q(0), Q(1, 2), "case1_pieces.txt"),
    (2, Q(1, 2), Q(1), "case2_pieces.txt"),
    (3, Q(1), Q(2), "case3_pieces.txt"),
    (4, Q(2), Q(3), "case4_pieces.txt"),
    (5, Q(3), Q(4), "case5_pieces.txt"),
    (6, Q(4), Q(8), "case6_pieces.txt"),
    (7, Q(8), Q(14), "case7_pieces.txt"),
]

struct Piece
    box::NTuple{8,Rat}
    p0::Int; p1::Int
    q0::Rat; q1::Rat; nu::Rat
    eps_idx::Int
    bound::BigInt
    B::NTuple{5,BigInt}
    E::NTuple{7,BigInt}
end

prat(s::AbstractString) = (t = split(s, "/"); length(t) == 1 ? Q(parse(BigInt, t[1])) : Q(parse(BigInt, t[1]), parse(BigInt, t[2])))

"Exact 15-decimal upward-rounded ceiling string for a BigInt scaled by S = 10^24."
function ceil_dec15(v::BigInt)
    u = cld(v, big(10)^9)
    ip, fp = divrem(u, big(10)^15)
    return string(ip, ".", lpad(string(fp), 15, '0'))
end

function parse_piece(line::AbstractString)
    parts = split(line, " | ")
    t = split(parts[1])
    box = ntuple(i -> prat(t[i]), 8)
    p0 = parse(Int, t[9]); p1 = parse(Int, t[10])
    q0 = prat(t[11]); q1 = prat(t[12]); nu = prat(t[13])
    eps_idx = parse(Int, t[14]); bound = parse(BigInt, t[15])
    B = ntuple(i -> parse(BigInt, split(parts[2])[i]), 5)
    E = ntuple(i -> parse(BigInt, split(parts[3])[i]), 7)
    Piece(box, p0, p1, q0, q1, nu, eps_idx, bound, B, E)
end

function read_pieces(path::AbstractString)
    out = Piece[]
    for line in eachline(path)
        startswith(line, "#") && continue
        isempty(strip(line)) && continue
        push!(out, parse_piece(line))
    end
    out
end

function read_pieces_range(path::AbstractString, lo::Int, hi::Int)
    out = Piece[]
    idx = 0
    for line in eachline(path)
        startswith(line, "#") && continue
        isempty(strip(line)) && continue
        idx += 1
        idx < lo && continue
        idx > hi && break
        push!(out, parse_piece(line))
    end
    out
end

function check_cover(pieces::Vector{Piece}, xa::Rat, xb::Rat)
    cells = Dict{NTuple{6,Rat},Vector{Tuple{Rat,Rat}}}()
    for p in pieces
        key = p.box[1:6]
        push!(get!(cells, key, Tuple{Rat,Rat}[]), (p.box[7], p.box[8]))
    end
    for (key, subints) in cells
        sort!(subints)
        last = Q(0)
        for (a, b) in subints
            (a == last && a < b) || error("subinterval gap/overlap at $key")
            last = b
        end
        last == 1 || error("subintervals do not reach 1 at $key")
    end
    boxes = collect(keys(cells))
    xs = sort(unique(vcat([b[1] for b in boxes], [b[2] for b in boxes])))
    ys = sort(unique(vcat([b[3] for b in boxes], [b[4] for b in boxes])))
    (xs[1] == xa && xs[end] == xb && ys[1] == 0 && ys[end] == 1) || error("cell domain mismatch")
    for i in 1:(length(xs) - 1)
        active = [b for b in boxes if b[1] <= xs[i] && xs[i + 1] <= b[2]]
        for j in 1:(length(ys) - 1)
            iv = sort([(b[5], b[6]) for b in active if b[3] <= ys[j] && ys[j + 1] <= b[4]])
            last = Q(0)
            for (a, b) in iv
                a == last || error("cover gap/overlap at x=[$(xs[i]),$(xs[i+1])], xc=[$(ys[j]),$(ys[j+1])]")
                last = b
            end
            last == 1 || error("cover does not reach omega=1")
        end
    end
    return length(cells)
end

function eval_piece(p::Piece)
    x0, x1, xc0, xc1, om0, om1, e0, e1 = p.box
    M, C, E = coefficients(x0, x1, xc0, xc1, p.p0, p.p1, p.q0, p.q1, om0, om1, e0, e1)
    B = (upper(C[1] * M^2), upper(C[2] * M^3), upper(C[3] * M^2), upper(C[4] * M), upper(C[5]))
    a0 = upper(1 - iexp(-x1)); a5 = geom0(x0, x1).a5
    ans = L_star_bound(p.nu, B, E, p.eps_idx, a0, a5)
    ans === nothing && error("L_star_bound returned nothing")
    val = (ans / (1 + x0)).h
    return val, ntuple(i -> B[i].h, 5), ntuple(i -> E[i].h, 7)
end

function current_rss_mb()
    try
        s = split(read("/proc/self/statm", String))
        return parse(Int, s[2]) * 4096 / 1048576.0
    catch
        return -1.0
    end
end

function trim_memory()
    GC.gc(true)
    @static if Sys.islinux()
        ccall(:malloc_trim, Cint, (Csize_t,), 0)
    end
end

function run_worker(cid::Int, lo::Int, hi::Int)
    spec = CASE_SPECS[cid]
    pfile = joinpath(@__DIR__, "..", "data", "cases", spec[4])
    pieces = read_pieces_range(pfile, lo, hi)
    nfail = 0; nmis = 0; worst = big(0); widx = lo
    done = 0
    for (k, p) in enumerate(pieces)
        idx = lo + k - 1
        val, B, E = eval_piece(p)
        if val > worst
            worst = val; widx = idx
        end
        if val >= 12 * S
            nfail += 1
        end
        if val != p.bound || B != p.B || E != p.E
            nmis += 1
        end
        done += 1
        if done % 5 == 0
            trim_memory()
        end
    end
    println("RESULT ", nfail, " ", nmis, " ", worst, " ", widx)
    flush(stdout)
end

function verify_finite_case(cid::Int, xa::Rat, xb::Rat, fname::String, nworkers::Int)
    t0 = time()
    pfile = joinpath(@__DIR__, "..", "data", "cases", fname)
    pieces = read_pieces(pfile)
    ncells = check_cover(pieces, xa, xb)
    n = length(pieces)
    # Free parsed pieces in parent before spawning workers
    pieces = nothing
    trim_memory()
    if nworkers <= 1 || n < 40
        local_pieces = read_pieces(pfile)
        nfail = 0; nmis = 0; worst_val = big(0); worst_idx = 1
        for idx in 1:n
            p = local_pieces[idx]
            val, B, E = eval_piece(p)
            if val > worst_val
                worst_val = val; worst_idx = idx
            end
            val >= 12 * S && (nfail += 1)
            (val != p.bound || B != p.B || E != p.E) && (nmis += 1)
            idx % 5 == 0 && trim_memory()
        end
    else
        # Recycle each single-threaded worker process every BATCH_SIZE pieces so the OS
        # reclaims 100% of GMP/glibc memory and resets Julia's BigInt gc_live_bytes counter.
        batch_size = parse(Int, get(ENV, "JULIA_BATCH_SIZE", "80"))
        julia_exe = Base.julia_cmd()[1]
        script = @__FILE__
        chunks = Tuple{Int,Int}[]
        lo = 1
        while lo <= n
            hi = min(n, lo + batch_size - 1)
            push!(chunks, (lo, hi))
            lo = hi + 1
        end
        nb = length(chunks)
        nw = min(nworkers, nb)
        wresults = Vector{Tuple{Int,Int,BigInt,Int}}(undef, nb)
        next_batch = Threads.Atomic{Int}(1)
        done_batches = Threads.Atomic{Int}(0)
        @sync for _ in 1:nw
            @async begin
                while true
                    bi = Threads.atomic_add!(next_batch, 1)
                    bi > nb && break
                    clo, chi = chunks[bi]
                    cmd = addenv(`$julia_exe -t 1 --heap-size-hint=512M $script --worker $cid $clo $chi`, "MALLOC_ARENA_MAX" => "2")
                    out = read(cmd, String)
                    res_line = ""
                    for ln in split(out, '\n')
                        startswith(ln, "RESULT ") && (res_line = ln)
                    end
                    isempty(res_line) && error("Worker batch $bi (Case $cid [$clo:$chi]) produced no RESULT: $out")
                    parts = split(res_line)
                    wresults[bi] = (parse(Int, parts[2]), parse(Int, parts[3]), parse(BigInt, parts[4]), parse(Int, parts[5]))
                    db = Threads.atomic_add!(done_batches, 1) + 1
                    if nb >= 20 && (db % 16 == 0 || db == nb)
                        @printf(stderr, "  [Case %d] batches %d / %d (%.1fs)\n", cid, db, nb, time() - t0)
                        flush(stderr)
                    end
                end
            end
        end
        nfail = sum(r[1] for r in wresults)
        nmis = sum(r[2] for r in wresults)
        worst_val = big(0); worst_idx = 1
        for r in wresults
            if r[3] > worst_val
                worst_val = r[3]; worst_idx = r[4]
            end
        end
    end
    elapsed = time() - t0
    @printf("Case %d [%s, %s]: %5d cells, %5d pieces | cover OK | failures=%d, mismatches=%d | max=%s (piece %d) | %.2fs\n",
            cid, string(xa), string(xb), ncells, n, nfail, nmis, ceil_dec15(worst_val), worst_idx, elapsed)
    flush(stdout)
    (nfail == 0 && nmis == 0) || error("Case $cid failed: failures=$nfail, mismatches=$nmis")
    return (cid = cid, ncells = ncells, npieces = n, worst = worst_val, worst_idx = worst_idx, elapsed = elapsed)
end

function verify_case8()
    t0 = time()
    kappa_t = tail_prerequisites()
    worst = big(0); rows = 0
    for line in eachline(joinpath(DATA, "tail.txt"))
        startswith(line, "#") && continue
        t = split(line); n = parse(Int, t[1]); c = parse(Int, t[2]); v = parse(BigInt, t[3])
        rows += 1; n == 32 + rows || error("intervals of the tail")
        ratio, M_star, cs = n < 85 ? tail_finite(n) : tail_infinite(n)
        actual = (ratio * tail_envelope(Q(c, 100), M_star, cs)).h
        (actual == v && actual < 12 * S) || error("Case 8 interval n=$n failed: actual=$actual recorded=$v")
        worst = max(worst, actual)
    end
    rows == 53 || error("53 intervals expected")
    elapsed = time() - t0
    @printf("Case 8 (14, inf): %d intervals (52 finite + uniform n >= 85) | kappa_t=%.9f < 2.3 | failures=0, mismatches=0 | max=%s | %.2fs\n",
            rows, Float64(hrat(kappa_t)), ceil_dec15(worst), elapsed)
    flush(stdout)
    return (cid = 8, ncells = 0, npieces = rows, worst = worst, worst_idx = 0, elapsed = elapsed)
end

function write_checksums(logdir::String)
    root = joinpath(@__DIR__, "..")
    files = String[]
    for (dir, _, fs) in walkdir(root)
        startswith(dir, logdir) && continue
        for f in fs
            push!(files, relpath(joinpath(dir, f), root))
        end
    end
    sort!(files)
    open(joinpath(logdir, "sha256.txt"), "w") do io
        for rel in files
            h = open(bytes2hex ∘ sha256, joinpath(root, rel))
            println(io, h, "  ", rel)
        end
    end
end

function main()
    if length(ARGS) == 4 && ARGS[1] == "--worker"
        run_worker(parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4]))
        return
    end
    t_all = time()
    wanted = isempty(ARGS) ? collect(1:8) : parse.(Int, ARGS)
    nworkers = parse(Int, get(ENV, "JULIA_WORKERS", "16"))
    @printf("QCLT-Sharp Constant C = 12 Exact Interval Verification (Julia %s, %d worker processes)\n",
            string(VERSION), nworkers)
    @printf("Start: %s\n", Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))
    flush(stdout)

    results = NamedTuple[]
    for (cid, xa, xb, fname) in CASE_SPECS
        cid in wanted || continue
        push!(results, verify_finite_case(cid, xa, xb, fname, nworkers))
    end
    if 8 in wanted
        push!(results, verify_case8())
    end

    gworst = maximum(r.worst for r in results)
    total_elapsed = time() - t_all
    @printf("\nALL REQUESTED CASES PASSED in %.2fs | global max = %s / 10^24 (ceil <= %s < 12)\n",
            total_elapsed, string(gworst), ceil_dec15(gworst))

    logdir = joinpath(@__DIR__, "..", "logs")
    mkpath(logdir)
    if sort(wanted) == collect(1:8)
        open(joinpath(logdir, "verify_all_summary.txt"), "w") do io
            @printf(io, "QCLT-Sharp C = 12 Complete Exact Interval Verification\n")
            @printf(io, "Julia %s, %d worker processes, finished %s (%.2fs)\n\n",
                    string(VERSION), nworkers, Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), total_elapsed)
            for r in results
                @printf(io, "Case %d: pieces=%5d, cells=%4d, max=%s / 10^24 (ceil <= %s), time=%.2fs, PASS\n",
                        r.cid, r.npieces, r.ncells, string(r.worst), ceil_dec15(r.worst), r.elapsed)
            end
            @printf(io, "\nGlobal maximum: %s / 10^24 (ceil <= %s < 12)\n", string(gworst), ceil_dec15(gworst))
        end
        write_checksums(logdir)
    end
end

main()
