module ExactOracle
using Random
const Rat = Rational{BigInt}
const XY = Tuple{Rat,Rat}
xy(x,y) = (Rat(x),Rat(y))
vec(a,b) = (a[1]-b[1],a[2]-b[2])
cross(a,b) = a[1]*b[2]-a[2]*b[1]
orient(a,b,c) = cross(vec(b,a),vec(c,a))
area2(p) = sum(cross(p[i],p[mod1(i+1,length(p))]) for i in eachindex(p))
between(p,a,b) = orient(a,b,p)==0 && min(a[1],b[1])<=p[1]<=max(a[1],b[1]) && min(a[2],b[2])<=p[2]<=max(a[2],b[2])
edge(a,b) = isless(a,b) ? (a,b) : (b,a)
chain_edges(p) = [(p[i],p[i+1]) for i in 1:length(p)-1]
polygon_edges(p) = vcat(chain_edges(p),[(p[end],p[1])])
function angleless(a,b)
    ha=(a[2]>0 || (a[2]==0 && a[1]>=0)) ? 0 : 1
    hb=(b[2]>0 || (b[2]==0 && b[1]>=0)) ? 0 : 1
    ha!=hb ? ha<hb : cross(a,b)>0
end

function embedding(segments)
    points=unique([p for e in segments for p in e])
    edges=Set{Tuple{XY,XY}}()
    for (a,b) in segments
        on=sort(filter(p->between(p,a,b),points))
        for i in 1:length(on)-1
            push!(edges,edge(on[i],on[i+1]))
        end
    end
    ordered=sort(collect(edges))
    neighbors=Dict{XY,Vector{XY}}()
    for (a,b) in ordered
        push!(get!(neighbors,a,XY[]),b)
        push!(get!(neighbors,b,XY[]),a)
    end
    for (a,list) in neighbors
        sort!(list,lt=(b,c)->angleless(vec(b,a),vec(c,a)))
    end
    dartface=Dict{Tuple{XY,XY},Int}();cycles=Vector{XY}[]
    for (a,b) in ordered, start in ((a,b),(b,a))
        haskey(dartface,start) && continue
        cycle=XY[];darts=Tuple{XY,XY}[];current=start
        while isempty(darts) || current!=start
            @assert !(current in darts)
            push!(darts,current)
            u,v=current;push!(cycle,u)
            list=neighbors[v];index=findfirst(==(u),list)
            current=(v,list[mod1(index-1,length(list))])
        end
        label=0
        if area2(cycle)>0
            push!(cycles,cycle);label=length(cycles)
        end
        for dart in darts
            dartface[dart]=label
        end
    end
    (;cycles,dartface,edges=ordered)
end

function radial(n,seed)
    rng = MersenneTwister(seed)
    return [begin
        a = 2pi*(i+0.137)/n
        radius = rand(rng,100:400)
        xy(round(Int,radius*cos(a))+i//(10n^3),round(Int,radius*sin(a))+i^2//(10n^3))
    end for i in 1:n]
end

# Exhaustive horizontal visibility in the independent oracle's rotated frame.
function shoot(r,lo,hi,p,d)
    best = d > 0 ? maximum(first,r.box) : minimum(first,r.box)
    for i in lo:hi-1
        a,b = r.points[i],r.points[i+1]
        min(a[2],b[2]) <= p[2] <= max(a[2],b[2]) || continue
        a[2] == b[2] && continue
        x = a[1] + (p[2]-a[2])*(b[1]-a[1])/(b[2]-a[2])
        0 < d*(x-p[1]) < d*(best-p[1]) && (best=x)
    end
    xy(best,p[2])
end
end
