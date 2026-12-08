@testset "Polygon regression corpus and reversed input IDs" begin
    for (name,vertices) in Corpus.cases()
        @testset "$name" begin
            for p in (vertices,reverse(vertices)), strategy in (:online,:batch,:centroid)
                out = S.triangulate(p;strategy)
                @test out.vertices == p
                @test Validation.check(p,out.triangles,out.diagonals)
            end
        end
    end
end
