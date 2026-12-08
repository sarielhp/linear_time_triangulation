# A cycle starts at its lexicographically smallest directed dart. Carrier
# and generator IDs are part of the signature, including on the frame.
function cycle_signatures(out)
    map(out.faces) do face
        sequence = [(out.points[e.from],out.points[e.to],e.carrier,e.source) for e in face]
        i = argmin(sequence)
        Tuple([sequence[i:end];sequence[1:i-1]])
    end |> Set
end

function check_chain(input)
    vertices = S.point.(input)
    lo,_,hi,_ = S.enclosing_frame(vertices)
    frame = (lo...,hi...)
    expected = S.decompose_chain(input;frame)
    actual = DI.decompose_chain(input;frame)
    @test actual.vertices == vertices
    @test size(actual.hits) == (length(vertices),2)
    for i in eachindex(actual.hits)
        a,b = actual.hits[i],expected.hits[i]
        @test (a.point,a.carrier,a.parameter) == (b.point,b.carrier,b.parameter)
    end
    @test length(actual.faces) == length(expected.faces)
    @test cycle_signatures(actual) == cycle_signatures(expected)
    actual
end

@testset "Open chain contacts, complete face walks and original carriers" begin
    for p in ([(1,2),(3,-1)],[(0,0),(2,0),(1,3),(4,4)],
              Corpus.HardPolygons.polygon("spiral",64),
              Corpus.HardPolygons.polygon("comb",256))
        check_chain(p)
        check_chain(reverse(p))
    end
    @test_throws ArgumentError DI.decompose_chain([(1,0),(2,3)];frame=(1,-1,3,4))
end

@testset "Polygon corpus and input indexing" begin
    for (name,p) in Corpus.cases()
        @testset "$name" begin
            for poly in (p,reverse(p))
                out = DI.triangulate(poly)
                @test out.vertices == poly
                @test Validation.check(poly,out.triangles,out.diagonals)
            end
        end
    end
    @test_throws ArgumentError DI.triangulate([(0,0),(0,1),(1,1)])
end

@testset "Restoring the closing edge across consecutive trapezoids" begin
    p = S.point.([(0,51),(1,1),(2,4),(3,9),(4,16),(5,25),(6,36),(7,49),(8,72)])
    g = S.Geometry(p,S.enclosing_frame(p),false)
    run = DI.compute_hits(g,16)
    data = DI.ordered_contacts(g,run.root,run.hits)
    subdivision = DI.chain_faces(g,data)
    crossed = DI.closing_report(g,run.hits,subdivision.faces,subdivision.points)
    @test crossed.report == collect(length(p)-1:-1:2)
    @test all(==(2),crossed.crossed[2:end-1])
    poly = DI.triangulate(p)
    @test Validation.check(p,poly.triangles,poly.diagonals)
end

@testset "Practical K and the direct-guide threshold" begin
    # A polygon with n vertices has n-1 edges after removal of a boundary edge.
    triangle = [(0,0),(2,1),(1,3)]
    @test length(DI.triangulate(triangle;K=big(2)^258).triangles) == 1
    for bad in (0,8,17,16.0)
        @test_throws ArgumentError DI.triangulate(triangle;K=bad)
    end
    for n in (128,129,130,513)
        p = Corpus.HardPolygons.star(n,Corpus.MersenneTwister(951+n))
        result = DI.triangulate(p)
        @test LinearValidation.check(p,result.triangles)
        @test length(p) == n
        if n == 128
            @test result.stats.searches == 0
        elseif n == 129
            @test result.stats.searches > 0 && result.stats.rough_blocks == 0
        elseif n == 130
            @test result.stats.rough_blocks == 1
        elseif n == 513
            @test result.stats.rough_blocks > 0
            @test result.stats.recursive_shoots > 0
        end
    end
end

include("core.jl")
