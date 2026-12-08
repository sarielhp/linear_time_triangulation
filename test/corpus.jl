module Corpus
using Random
include("../bench/polygons.jl")
function cases()
    polygons = Pair{String,Vector{NTuple{2,Rational{BigInt}}}}[]
    for line in Iterators.drop(readlines(joinpath(@__DIR__,"fixtures","polygons.tsv")),1)
        name,x,y = split(line,'\t')
        if isempty(polygons) || first(last(polygons)) != name
            push!(polygons,name => NTuple{2,Rational{BigInt}}[])
        end
        push!(last(last(polygons)),(parse(Rational{BigInt},x),parse(Rational{BigInt},y)))
    end
    polygons
end
end
