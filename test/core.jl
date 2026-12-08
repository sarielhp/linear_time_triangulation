function oracle_block_ray(g,b,p,d)
    x,y = p
    height = g.frame[d == -1 ? 1 : 3][2]
    parameter = nothing
    for edge in b.lo+1:b.hi
        u,v = g.vertices[edge],g.vertices[edge+1]
        min(u[1],v[1]) <= x <= max(u[1],v[1]) || continue
        t = (x-u[1])/(v[1]-u[1])
        hit = (1-t)*u[2]+t*v[2]
        if 0 < d*(hit-y) < d*(height-y)
            height = hit
            parameter = edge-1+t
        end
    end
    (x,height),parameter
end

function check_block_ray(h,id,p,d,generator)
    b = h.blocks[id]
    hit = DI.shoot(h,id,p,d,generator)
    point,parameter = oracle_block_ray(h.geometry,b,p,d)
    @test hit.point == point
    if isnothing(parameter)
        @test hit.carrier == (d == -1 ? -1 : -3)
    else
        @test hit.parameter == parameter
        @test b.lo+1 <= hit.carrier <= b.hi
    end
end

function check_wall_twins(subdivision)
    twins = [S.Entry[] for _ in subdivision.chords]
    for f in subdivision.cells, e in f.entries
        e.kind == S.WALL && push!(twins[e.id],e)
    end
    for pair in twins
        @test length(pair) == 2
        @test pair[1].a == pair[2].b
        @test pair[1].b == pair[2].a
    end
end

@testset "DI group routing, chord-count splits and a second search round" begin
    input = Corpus.HardPolygons.star(257,Corpus.MersenneTwister(18))
    p = S.point.(input)
    g = S.Geometry(p,S.enclosing_frame(p),false)
    shrinks = []
    audit = function (event,data)
        if event == :round
            push!(shrinks,data)
        elseif event == :split
            trial = data.trial
            if data.by_count
                @test data.cell.sides == 6
                @test all(f -> f.sides <= 5,trial.parts)
            else
                @test 4maximum(trial.weights) <= 3data.weight
            end
            @test sum(trial.weights) == data.weight-Int(trial.anchored)
        end
    end
    out = DI.compute_hits(g,16;audit)
    h = out.hierarchy
    @test out.stats.rough_blocks > 0
    @test out.stats.recursive_shoots > 0
    @test out.stats.group_routes > 0
    @test out.stats.chord_splits > 0
    @test out.stats.multiround_searches > 0
    @test out.stats.max_rounds >= 2
    @test length(shrinks) == out.stats.rounds-out.stats.searches
    for data in shrinks
        longest(f) = maximum(e -> e.kind == S.BANK ? length(S.edge_span(e)) : 0,f.entries)
        @test longest(data.next) < longest(data.current)
        @test data.next.sides <= 21data.current.sides
    end
    for (id,map) in pairs(h.maps)
        isnothing(map) && continue
        b = h.blocks[id]
        @test all(f -> DI.cell_weight(h,f) <= (b.hi-b.lo)÷16,map.subdivision.cells)
        @test all(f -> f.sides <= 5,map.subdivision.cells)
        @test all(group -> length(group)^3 <= length(map.subdivision.cells)^2,map.groups)
        check_wall_twins(map.subdivision)
        for i in eachindex(p), d in (-1,1)
            check_block_ray(h,id,p[i],d,i)
        end
        # Interior origins on actual guide chords exercise both arrival sides.
        for chord in map.subdivision.chords, d in (-1,1)
            a,z = chord.gap.a.point,chord.gap.b.point
            middle = (a[1],(a[2]+z[2])/2)
            check_block_ray(h,id,middle,d,chord.generator)
        end
    end
    @test out.stats.generator_hits > 0
    @test all(f -> iszero(DI.cell_weight(h,f)),out.root.cells)
    check_wall_twins(out.root)
    for i in eachindex(p), d in (-1,1)
        expected,_ = oracle_block_ray(g,h.blocks[1],p[i],d)
        @test out.hits[i,(d+3)÷2].point == expected
    end
end

@testset "Unanchored chords preserve missing-ray weight and stay auxiliary" begin
    input = Corpus.HardPolygons.spiral(257,Corpus.MersenneTwister(11))
    p = S.point.(input)
    g = S.Geometry(p,S.enclosing_frame(p),false)
    out = DI.compute_hits(g,16)
    @test out.stats.unanchored_splits > 0
    @test length(out.root.chords) > 2length(p)
    check_wall_twins(out.root)
    for i in eachindex(p), d in (-1,1)
        expected,_ = oracle_block_ray(g,out.hierarchy.blocks[1],p[i],d)
        @test out.hits[i,(d+3)÷2].point == expected
    end
    small = DI.compute_hits(g,big(2)^258)
    @test small.stats.rough_blocks == 0
    signature(hit) = (hit.point,hit.carrier,hit.parameter)
    @test signature.(small.hits) == signature.(out.hits)
end
