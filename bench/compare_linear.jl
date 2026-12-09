using QuickEnv # silent
using Random
include("../src/LinearTimeTriangulations.jl")
include("validate.jl")
include("polygons.jl")

const DI = LinearTimeTriangulations.DI
const CT = LinearTimeTriangulations.Chazelle
const HP = DI.S

# Keep the earliest vertices in array order when jitter leaves a collinear
# triple. Every triple is checked as its third vertex is considered.
function instance(family, n)
    points = HardPolygons.FAMILIES[family](n, MersenneTwister(142 + n))
    kept = eltype(points)[]
    directions = Set{Rational{Int}}()
    for p in points
        empty!(directions)
        collinear = false
        for q in kept
            slope = (p[2] - q[2]) // (p[1] - q[1])
            if slope in directions
                collinear = true
                break
            end
            push!(directions, slope)
        end
        collinear || push!(kept, p)
    end
    HardPolygons.check(kept; monotone_ok=true)
    kept
end

function run_method(method, task, p, frame)
    if task === :polygon
        if method === :centroid
            return HP.triangulate(p; strategy=:centroid)
        elseif method === :di
            return DI.triangulate(p; K=16)
        elseif method === :chazelle
            return CT.triangulate(p; beta=1//5, base_size=8)
        end
    else
        if method === :centroid
            return HP.decompose_chain(p; frame, strategy=:centroid)
        elseif method === :di
            return DI.decompose_chain(p; frame, K=16)
        elseif method === :chazelle
            return CT.decompose_chain(p; frame, beta=1//5, base_size=8)
        end
    end
    error("unknown method $method")
end

function chain_signature(out)
    hits = map(h -> (h.point, h.carrier), out.hits)
    faces = map(out.faces) do face
        darts = [(out.points[e.from], out.points[e.to], e.carrier, e.source) for e in face]
        circshift(darts, 1 - argmin(darts))
    end
    hits, sort!(faces)
end

function measure_case(io, family, n, repeats)
    p = instance(family, n)
    lo, hi = extrema(first, p)
    bottom, top = extrema(last, p)
    frame = (lo - 1, bottom - 1, hi + 1, top + 1)
    methods = [:centroid, :di, :chazelle]
    for task in (:polygon, :chain)
        for rep in 1:repeats
            previous = nothing
            for method in circshift(methods, rep - 1)
                GC.gc()
                timed = @timed run_method(method, task, p, frame)
                out = timed.value
                if task === :polygon
                    LinearValidation.check(p, out.triangles)
                else
                    signature = chain_signature(out)
                    isnothing(previous) || previous == signature ||
                        error("chain outputs differ for $family $n $method")
                    previous = signature
                end
                println(io, join((family, n, length(p), task, method, rep,
                                  timed.time, timed.bytes), ','))
                flush(io)
            end
        end
    end
end

function benchmark(io, sizes)
    println(io, "family,target,vertices,task,method,repeat,seconds,allocated_bytes")
    flush(io)
    for family in ("comb", "spiral", "star")
        measure_case(devnull, family, 64, 1)
        for n in sizes
            measure_case(io, family, n, 4)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark(stdout, isempty(ARGS) ? [256, 1024, 2048] : parse.(Int, ARGS))
end
