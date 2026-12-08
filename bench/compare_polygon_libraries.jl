using QuickEnv # silent
using Random
import BasicCompGeometry as BCG
include("compare_centroid_di.jl")
include(joinpath(ENV["TRIAGE_ROOT"], "julia", "src", "Triage.jl"))

const TRIAGE_TIMER = abspath(ENV["TRIAGE_TIMER"])
const LIBRARY_METHODS = (:sweep, :sweep_exact, :auto, :seidel, :ear_cut, :ear_cut_u_kd_tree,
                         :triage_julia, :bounded_julia, :triage_cpp, :bounded_cpp)

function time_cpp(points, bounded)
    triangles = Vector{NTuple{3,Cint}}(undef, length(points)-2)
    seconds = ccall((:time_triage, TRIAGE_TIMER), Cdouble,
                    (Ptr{NTuple{2,Float64}}, Cint, Cint, Ptr{NTuple{3,Cint}}),
                    points, length(points), bounded, triangles)
    seconds >= 0 || error("Triage C++ failed")
    seconds, triangles
end

function time_library(method, polygon, points, bcg_points, seed)
    if method in (:triage_cpp, :bounded_cpp)
        return time_cpp(points, method === :bounded_cpp)
    elseif method in (:triage_julia, :bounded_julia)
        call = method === :triage_julia ? Triage.triangulate : Triage.triangulate_bounded
        stats = @timed call(points)
        return stats.time, stats.value
    end
    if method === :sweep_exact
        stats = @timed begin
            exact = [BCG.Point{2,Rational{BigInt}}(p...) for p in polygon]
            BCG.triangulate_polygon(exact; algorithm=:sweep, kernel=BCG.ExactKernel())
        end
        return stats.time, stats.value.triangles
    end
    rng = MersenneTwister(seed)
    stats = @timed BCG.triangulate_polygon(bcg_points; algorithm=method, rng)
    stats.time, stats.value.triangles
end

function library_case(io, family, target, repeats)
    polygon = instance(family, target)
    points = Triage.Point.(polygon)
    bcg_points = [BCG.Point{2,Float64}(p...) for p in polygon]
    for rep in 1:repeats
        methods = isodd(rep) ? LIBRARY_METHODS : reverse(LIBRARY_METHODS)
        for method in methods
            GC.gc()
            seconds, triangles = time_library(method, polygon, points, bcg_points, rep)
            LinearValidation.check(polygon, triangles)
            println(io, join((family,target,length(polygon),method,rep,seconds), ','))
            flush(io)
        end
    end
end

function benchmark_libraries(io)
    println(io, "family,target,vertices,method,repeat,seconds")
    for family in ("comb","spiral","star")
        library_case(devnull, family, 192, 1)
        for target in (256,1024,2048)
            library_case(io, family, target, 4)
        end
    end
end

benchmark_libraries(stdout)
