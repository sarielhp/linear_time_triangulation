using QuickEnv # silent
using Printf, Statistics

const METHODS = [
    "centroid" => "Centroid", "di" => "Dallant--Iacono",
    "chazelle" => "Chazelle",
    "sweep" => "Sweep", "auto" => "Auto", "seidel" => "Seidel",
    "ear_cut" => "Ear clipping", "ear_cut_u_kd_tree" => "Ear clipping, Kd-tree",
    "sweep_exact" => "Sweep, exact kernel",
    "triage_julia" => "Julia, default", "bounded_julia" => "Julia, bounded",
    "triage_cpp" => "C++, default", "bounded_cpp" => "C++, bounded"
]

function read_samples()
    cases = [ (f,t) for f in ("comb","spiral","star") for t in (256,1024,2048) ]
    vertices = Dict{Tuple{String,Int},Int}()
    times = Dict{Tuple{String,String,Int},Dict{Int,Float64}}()
    for file in ("timings.csv","libraries.csv")
        lines = readlines(joinpath(@__DIR__, "..", "data", file))
        header = split(first(lines), ',')
        for line in Iterators.drop(lines, 1)
            row = Dict(zip(header,split(line, ',')))
            get(row,"task","polygon") == "polygon" || continue
            family, target = row["family"], parse(Int,row["target"])
            n = parse(Int,row["vertices"])
            @assert get!(vertices, (family,target), n) == n
            group = get!(times,(row["method"],family,target),Dict{Int,Float64}())
            rep = parse(Int,row["repeat"])
            @assert !haskey(group,rep)
            group[rep] = parse(Float64,row["seconds"]) * 1000
        end
    end
    @assert length(times) == length(METHODS) * length(cases)
    @assert all(g -> Set(keys(g)) == Set(1:4), values(times))
    medians = Dict(k => median(collect(values(g))) for (k,g) in times)
    cases, vertices, medians
end

function write_table(io)
    cases, vertices, medians = read_samples()
    println(io, raw"\begin{tabular}{@{}l *{9}{r}@{}}")
    println(io, raw"\toprule")
    println(io, raw" & \multicolumn{3}{c}{Comb} & \multicolumn{3}{c}{Double spiral} & \multicolumn{3}{c}{Star} ", raw"\tabularnewline")
    println(io, raw"\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(l){8-10}")
    println(io, "Vertices & ", join([vertices[c] for c in cases], " & "), raw" ", raw"\tabularnewline")
    headings = Dict("centroid"=>"Linear-time algorithms (Julia) -- running times in ms",
                    "sweep"=>"BasicCompGeometry (Julia) -- running times in ms",
                    "triage_julia"=>"Triage -- running times in ms")
    for (method,label) in METHODS
        if haskey(headings,method)
            println(io, raw"\midrule")
            println(io, raw"\multicolumn{10}{@{}l}{\textit{", headings[method], raw"}} ", raw"\tabularnewline")
        end
        cells = map(cases) do (family,target)
            ms = medians[(method,family,target)]
            ms >= 100 && return @sprintf("%.0f",ms)
            ms >= 10 && return @sprintf("%.1f",ms)
            @sprintf("%.3f",ms)
        end
        println(io, label, " & ", join(cells, " & "), raw" ", raw"\tabularnewline")
    end
    println(io, raw"\bottomrule")
    println(io, raw"\end{tabular}")
end

write_table(stdout)
