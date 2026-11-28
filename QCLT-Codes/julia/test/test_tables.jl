# The table of the joint terminal integral (data/joint_terminal_table.txt) is recomputed from its definition
# and compared entry by entry. Usage: julia test_tables.jl
include(joinpath(@__DIR__, "..", "src", "heat.jl"))

function main()
    bad = 0
    for m in 0:2
        t = build_joint_table(m)
        same = t == JOINT_TABLE[m]
        println("joint terminal table, m = ", m, ": ", length(t), " entries, ", same ? "identical" : "DIFFERENT")
        same || (bad += 1)
    end
    bad == 0 || exit(1)
    println("PASS")
end

main()
