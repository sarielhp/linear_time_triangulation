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
    actual = CT.decompose_chain(input;frame)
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

@testset "Chazelle: open chain contacts, complete face walks and original carriers" begin
    for p in ([(1,2),(3,-1)],[(0,0),(2,0),(1,3),(4,4)],
              Corpus.HardPolygons.polygon("spiral",64),
              Corpus.HardPolygons.polygon("comb",256))
        check_chain(p)
        check_chain(reverse(p))
    end
    @test_throws ArgumentError CT.decompose_chain([(1,0),(2,3)];frame=(1,-1,3,4))
end

@testset "Chazelle: polygon corpus and input indexing" begin
    for (name,p) in Corpus.cases()
        @testset "$name" begin
            for poly in (p,reverse(p))
                out = CT.triangulate(poly)
                @test out.vertices == poly
                @test Validation.check(poly,out.triangles,out.diagonals)
            end
        end
    end
    @test_throws ArgumentError CT.triangulate([(0,0),(0,1),(1,1)])
end

@testset "Chazelle: restoring the closing edge across consecutive trapezoids" begin
    p = S.point.([(0,51),(1,1),(2,4),(3,9),(4,16),(5,25),(6,36),(7,49),(8,72)])
    g = S.Geometry(p,S.enclosing_frame(p),false)
    run = CT.compute_hits(g;beta=1//5,base_size=8)
    data = CT.ordered_contacts(g,run.root,run.hits)
    subdivision = CT.chain_faces(g,data)
    crossed = CT.closing_report(g,run.hits,subdivision.faces,subdivision.points)
    @test crossed.report == collect(length(p)-1:-1:2)
    @test all(==(2),crossed.crossed[2:end-1])
    poly = CT.triangulate(p)
    @test Validation.check(p,poly.triangles,poly.diagonals)
end

@testset "Chazelle: multi-step down-phase (base_size=2 forces gamma=4 > 2)" begin
    for (name,p) in (("spiral64",Corpus.HardPolygons.polygon("spiral",64)),
                     ("comb128",Corpus.HardPolygons.polygon("comb",128)),
                     ("star128",Corpus.HardPolygons.star(128,Corpus.MersenneTwister(951+128))))
        out = CT.triangulate(p;base_size=2)
        @test out.vertices == p
        @test out.stats.down_refinements >= 2
        @test out.stats.merges > 0
        @test out.stats.oracle_builds > 0
        @test out.stats.oracle_queries > 0
        @test LinearValidation.check(p,out.triangles)
    end
end

@testset "Chazelle: larger polygons (n = 256 and n = 513)" begin
    cases = Tuple{String,Any}[
        ("comb256",Corpus.HardPolygons.polygon("comb",256)),
        ("spiral256",Corpus.HardPolygons.polygon("spiral",256)),
        ("star256",Corpus.HardPolygons.star(256,Corpus.MersenneTwister(951+256))),
        ("comb513",Corpus.HardPolygons.polygon("comb",513)),
        ("spiral513",Corpus.HardPolygons.polygon("spiral",513)),
        ("star513",Corpus.HardPolygons.star(513,Corpus.MersenneTwister(951+513))),
    ]
    for (name,p) in cases
        @testset "$name" begin
            out = CT.triangulate(p)
            @test out.vertices == p
            @test LinearValidation.check(p,out.triangles)
        end
    end
end
