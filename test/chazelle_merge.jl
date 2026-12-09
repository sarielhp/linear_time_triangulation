
using .ChazelleTriangulations
using .ChazelleTriangulations: CentroidNode, Submap, Statistics, Oracle,
    Hierarchy, canonical_gamma, arc_weight, region_weight, rebuild_wall_adj,
    coalesce_entries, merge_two_faces, coarsen_submap!, build_centroid_tree,
    direct_submap, layout_hierarchy, build_oracle, shoot_subchain, ArcCut,
    arc_cut, shoot_arc, local_shoot_face,
    perimeter_key, build_submap_from_chords, fuse_submaps, fuse_one_way!,
    restore_conformality!, merge_submaps, point_in_submap_region,
    find_chord_between_arcs

using Test

const S = ChazelleTriangulations.S

# ---------------------------------------------------------------------------
# Synthetic general-position geometry (distinct vertex abscissas, no
# vertical edges).  Coordinates are exact rationals.
# ---------------------------------------------------------------------------

pt(x, y) = (S.Scalar(x), S.Scalar(y))

function make_geometry(points; closed::Bool=false)
    verts = S.Point[pt(p[1], p[2]) for p in points]
    xs = [v[1] for v in verts]
    ys = [v[2] for v in verts]
    frame = (pt(minimum(xs) - 1, minimum(ys) - 1),
             pt(maximum(xs) + 1, minimum(ys) - 1),
             pt(maximum(xs) + 1, maximum(ys) + 1),
             pt(minimum(xs) - 1, maximum(ys) + 1))
    return S.Geometry(verts, frame, closed)
end

"""x-monotone comb/zigzag chain with `n` edges."""
function comb_geometry(n::Int)
    pts = Tuple{Int,Int}[]
    for i in 0:n
        y = iseven(i) ? ((i ÷ 2) % 3) : (9 + ((i ÷ 2) % 2))
        push!(pts, (i, y))
    end
    return make_geometry(pts)
end

"""Square-spiral open chain with `n` edges and perturbed abscissas."""
function spiral_geometry(n::Int)
    raw = [(0, 0)]
    x, y = 0, 0
    dirs = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    seg = 0
    while length(raw) <= n
        dx, dy = dirs[mod1(seg + 1, 4)]
        len = seg ÷ 2 + 1
        for _ in 1:len
            length(raw) > n && break
            x += dx
            y += dy
            push!(raw, (x, y))
        end
        seg += 1
    end
    pts = [(Rational{Int}(px) + Rational{Int}(i, 10_000), py)
           for (i, (px, py)) in pairs(raw)]
    return make_geometry(pts)
end

"""Star-shaped closed polygon with `m` vertices/edges."""
function star_geometry(m::Int)
    ts = [Rational{Int}(6j, m - 1) - 3 for j in 0:(m - 1)]
    circle = [((1 - t^2) / (1 + t^2), (2t) / (1 + t^2)) for t in ts]
    order = sortperm(1:m; by=i -> atan(Float64(circle[i][2]), Float64(circle[i][1])))
    pts = Tuple{Rational{Int},Rational{Int}}[]
    for (rank, idx) in pairs(order)
        scale = iseven(rank - 1) ? 10 : 5
        cx, cy = circle[idx]
        push!(pts, (20 + scale * cx + Rational{Int}(rank, 100_000),
                    20 + scale * cy))
    end
    push!(pts, pts[1])
    return make_geometry(pts; closed=true)
end

function argmax_x(g, lo::Int, hi::Int)
    best = lo
    for t in (lo + 1):hi
        if S.vertex(g, t)[1] > S.vertex(g, best)[1]
            best = t
        end
    end
    return best
end

# ---------------------------------------------------------------------------
# Submap validation helpers (same conventions as test_core.jl)
# ---------------------------------------------------------------------------

function wall_entry(cell, wall_id::Int)
    for e in cell.entries
        e.kind == S.WALL && e.id == wall_id && return e
    end
    return nothing
end

function component_cells(sub, within::Set{Int}, banned_wall::Int, start::Int)
    adj = Dict{Int,Vector{Int}}(u => Int[] for u in within)
    for (wid, (c1, c2)) in pairs(sub.wall_adj)
        wid == banned_wall && continue
        if c1 in within && c2 in within
            push!(adj[c1], c2)
            push!(adj[c2], c1)
        end
    end
    seen = Set{Int}([start])
    stack = [start]
    while !isempty(stack)
        u = pop!(stack)
        for v in adj[u]
            if !(v in seen)
                push!(seen, v)
                push!(stack, v)
            end
        end
    end
    return seen
end

function check_centroid(node, sub, expected::Set{Int}, leaves, walls)
    if node.is_leaf
        @test node.wall_id == 0
        @test node.cell_id > 0
        @test length(expected) == 1
        @test node.cell_id in expected
        push!(leaves, node.cell_id)
        return Set{Int}([node.cell_id])
    end
    @test node.cell_id == 0
    @test node.wall_id > 0
    @test !isnothing(node.left) && !isnothing(node.right)
    push!(walls, node.wall_id)
    fwd_root, rev_root = sub.wall_adj[node.wall_id]
    fwd = component_cells(sub, expected, node.wall_id, fwd_root)
    rev = setdiff(expected, fwd)
    @test rev_root in rev
    left_set = check_centroid(node.left, sub, fwd, leaves, walls)
    right_set = check_centroid(node.right, sub, rev, leaves, walls)
    @test left_set == fwd
    @test right_set == rev
    k = length(expected)
    @test max(length(left_set), length(right_set)) <= ceil(Int, 3k / 4)
    return union(left_set, right_set)
end

function check_centroid_tree(sub)
    @test sub.tree !== nothing
    sub.tree === nothing && return
    leaves = Int[]
    walls = Int[]
    seen = check_centroid(sub.tree, sub, Set(1:length(sub.cells)), leaves, walls)
    @test seen == Set(1:length(sub.cells))
    @test sort(leaves) == collect(1:length(sub.cells))
    @test sort(walls) == collect(1:length(sub.walls))
end

function check_submap(sub, g=nothing)
    @test sub.lo <= sub.extreme <= sub.hi
    @test length(sub.wall_adj) == length(sub.walls)
    @test sub.wall_adj == rebuild_wall_adj(sub.cells, sub.walls)

    for f in sub.cells
        @test f.sides <= 4
        @test f.sides == count(e -> e.kind == S.WALL, f.entries)
        if sub.gamma == 1
            if g !== nothing
                @test isempty(S.inward_rays(S.expand(g, f)))
            end
        else
            @test region_weight(f) <= sub.gamma
        end
        entries = f.entries
        @test all(i -> entries[i].b.point == entries[mod1(i + 1, length(entries))].a.point,
                  1:length(entries))
    end

    for (k, (c1, c2)) in pairs(sub.wall_adj)
        @test c1 != c2
        wall = sub.walls[k]
        fwd = wall_entry(sub.cells[c1], k)
        rev = wall_entry(sub.cells[c2], k)
        @test fwd !== nothing && rev !== nothing
        if fwd !== nothing && rev !== nothing
            @test fwd.a.point == wall.a.point && fwd.b.point == wall.b.point
            @test rev.a.point == wall.b.point && rev.b.point == wall.a.point
        end
    end

    if sub.gamma > 1
        for (k, (c1, c2)) in pairs(sub.wall_adj)
            min(sub.cells[c1].sides, sub.cells[c2].sides) < 3 || continue
            merged = merge_two_faces(sub.cells[c1], sub.cells[c2], k)
            @test region_weight(merged) > sub.gamma
        end
    end

    check_centroid_tree(sub)
end

# ---------------------------------------------------------------------------
# Exact brute-force helpers
# ---------------------------------------------------------------------------

function same_hit(a, b)
    (a === nothing || b === nothing) && return a === b
    a.point == b.point || return false
    a.parameter == b.parameter || return false
    a.carrier == b.carrier && return true
    if S.on_chain(a) && S.on_chain(b) && isinteger(a.parameter) && isinteger(b.parameter)
        kk = Int(a.parameter)
        return (a.carrier == kk || a.carrier == kk + 1) &&
               (b.carrier == kk || b.carrier == kk + 1)
    end
    return false
end

function brute_block(g, b, p, d)
    best = S.frame_exit(g, p, d)
    for i in (b.lo + 1):b.hi
        best = S.take_nearer(best, S.original_edge_hit(g, i, p, d), d)
    end
    ev = S.vertex(g, b.extreme)
    if p[1] == ev[1] && d * (ev[2] - p[2]) > 0
        hit = S.chain_contact(g, b.extreme, clamp(b.extreme + 1, b.lo + 1, b.hi))
        best = S.take_nearer(best, hit, d)
    end
    return best
end

function edge_midpoint(g, i::Int)
    a = S.vertex(g, i - 1)
    b = S.vertex(g, i)
    return pt((a[1] + b[1]) / 2, (a[2] + b[2]) / 2)
end

function ray_origins(g, lo::Int, hi::Int)
    origins = S.Point[]
    for t in lo:hi
        push!(origins, S.vertex(g, t))
    end
    for i in (lo + 1):hi
        push!(origins, edge_midpoint(g, i))
    end
    ymin = minimum(v[2] for v in g.vertices)
    ymax = maximum(v[2] for v in g.vertices)
    for t in lo:hi
        x = S.vertex(g, t)[1]
        push!(origins, pt(x, ymin - 1 // 2), pt(x, ymax + 1 // 2))
        if t > lo
            xm = x + (S.vertex(g, t - 1)[1] - x) / 3
            push!(origins, pt(xm, ymin - 1), pt(xm, ymax + 1),
                  pt(xm, (ymin + ymax) / 2))
        end
    end
    return origins
end

function brute_face(g, f, p, d)
    portions = S.Portion[]
    for e in f.entries
        if e.kind == S.WALL
            continue
        elseif e.kind == S.FRAME
            push!(portions, S.Portion(e.a, e.b, -e.id))
        else
            lo_e, hi_e = minmax(e.a.parameter, e.b.parameter)
            for i in (floor(Int, lo_e) + 1):ceil(Int, hi_e)
                a = max(lo_e, S.Scalar(i - 1))
                b = min(hi_e, S.Scalar(i))
                a < b || continue
                push!(portions,
                      S.Portion(S.chain_contact(g, a, i), S.chain_contact(g, b, i), i))
            end
        end
    end
    return S.direct_hit(g, portions, p, d; inclusive=false)
end

"""Anchored vertex hit of a submap: follow a collinear wall from the
vertex when one exists, otherwise shoot inside the incident cell
selected by `S.locate`; fall back to the frame exit along the
extreme frame line.  Compared by point between two submaps."""
function anchored_hit(sub, g, t::Int, d::Int)
    p = t == 0 ? S.chain_contact(g, 0, 1) :
        S.chain_contact(g, t, min(t, S.edge_count(g)))
    cur_pt = p.point
    for _ in 1:24
        found = nothing
        for gap in sub.walls
            if gap.a.point == cur_pt && (gap.b.point[2] - gap.a.point[2]) * d > 0
                found = gap.b
                break
            elseif gap.b.point == cur_pt && (gap.a.point[2] - gap.b.point[2]) * d > 0
                found = gap.a
                break
            end
        end
        found === nothing && break
        if (S.on_chain(found) && sub.lo <= found.parameter <= sub.hi) ||
           found.carrier < 0
            return found
        end
        cur_pt = found.point
    end
    for cell in sub.cells
        v = try
            S.locate(g, cell, p, d)
        catch
            nothing
        end
        v === nothing && continue
        hit = brute_face(g, cell, p.point, d)
        hit !== nothing && return hit
    end
    return S.frame_exit(g, p.point, d)
end

function check_anchored_equal(sub_a, sub_b, g, lo::Int, hi::Int)
    count = 0
    for t in lo:hi, d in (-1, 1)
        ha = anchored_hit(sub_a, g, t, d)
        hb = anchored_hit(sub_b, g, t, d)
        @test ha.point == hb.point
        count += 1
    end
    @test count == 2 * (hi - lo + 1)
    return count
end

"""Every wall is a vertical visibility chord of the union chain
(endpoints on the chain/frame, no chain crossing in its interior),
and no two walls overlap collinearly with positive length."""
function check_walls_visibility(sub, g, lo::Int, hi::Int)
    for gap in sub.walls
        @test gap.a.point[1] == gap.b.point[1]
        for c in (gap.a, gap.b)
            @test (S.on_chain(c) && lo <= c.parameter <= hi) || c.carrier < 0
        end
        x = gap.a.point[1]
        ylo, yhi = minmax(gap.a.point[2], gap.b.point[2])
        for i in (lo + 1):hi
            v1 = S.vertex(g, i - 1)
            v2 = S.vertex(g, i)
            if min(v1[1], v2[1]) <= x <= max(v1[1], v2[1]) && v1[1] != v2[1]
                yc = v1[2] + (x - v1[1]) * (v2[2] - v1[2]) / (v2[1] - v1[1])
                @test !(ylo < yc < yhi)
            end
        end
    end
    for i in 1:length(sub.walls), j in (i + 1):length(sub.walls)
        a, b = sub.walls[i], sub.walls[j]
        a.a.point[1] == b.a.point[1] || continue
        lo1, hi1 = minmax(a.a.point[2], a.b.point[2])
        lo2, hi2 = minmax(b.a.point[2], b.b.point[2])
        @test min(hi1, hi2) <= max(lo1, lo2)
    end
end

function populate_hierarchy!(h, g, gamma::Int; max_block_width::Int=8)
    for bid in 1:length(h.blocks)
        blk = h.blocks[bid]
        blk === nothing && continue
        blk.hi <= S.edge_count(g) || continue
        blk.width <= max_block_width || continue
        s = try
            direct_submap(g, blk.lo, blk.hi, gamma, Statistics())
        catch
            continue
        end
        h.submaps[bid] = s
        h.oracles[bid] = build_oracle(g, blk, s, h.stats)
    end
    return h
end

function check_oracle_on_merged(h, g, merged, lo::Int, hi::Int)
    blk = S.Block(lo, hi, hi - lo, merged.extreme)
    if length(merged.cells) <= 1 || (hi - lo) <= 8
        return 0
    end
    stats = Statistics()
    oracle = build_oracle(g, blk, merged, stats)
    @test oracle.map !== nothing
    oracle.map === nothing && return 0
    origins = ray_origins(g, lo, hi)
    count = 0
    for p in origins, d in (-1, 1)
        expected = brute_block(g, blk, p, d)
        hit = S.physical_query(g, S.Supplier(blk, S.Gap[], oracle.map), p, d,
                               stats.qstats)
        @test same_hit(hit, expected)
        count += 1
    end
    @test count >= 200
    return count
end

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

@testset "perimeter_key and build_submap_from_chords" begin
    for (g, lo, hi) in ((comb_geometry(16), 0, 16),
                        (spiral_geometry(16), 0, 16),
                        (comb_geometry(8), 0, 8))
        direct = direct_submap(g, lo, hi, 1)
        ext = direct.extreme
        root = S.open_root(g, lo, hi, ext)
        # Keys exist for every vertex in both directions (reflex
        # corners included: valleys/peaks get both an up and a down
        # chord in the direct map), and repeated calls agree.
        keys = []
        for t in lo:hi, d in (-1, 1)
            p = t == 0 ? S.chain_contact(g, 0, 1) :
                S.chain_contact(g, t, min(t, S.edge_count(g)))
            k = perimeter_key(g, root, p, d)
            @test perimeter_key(g, root, p, d) == k
            push!(keys, k)
        end
        @test length(unique(keys)) == length(keys)

        # Rebuild from the direct walls (plus a duplicate and a chord
        # on the extreme frame line, which must be skipped): the
        # wall set, faces and anchored hits must be reproduced.
        ext_contact = S.chain_contact(g, ext, min(max(ext, 1), S.edge_count(g)))
        top_y = g.frame[3][2]
        ext_chord = S.Gap(ext_contact, S.frame_contact(pt(ext_contact.point[1], top_y), 3))
        chords = vcat(direct.walls, direct.walls[1:min(2, length(direct.walls))],
                      [ext_chord])
        built = build_submap_from_chords(g, lo, hi, ext, chords, 1)
        pairset = ws -> Set((min(w.a.point, w.b.point),
                             max(w.a.point, w.b.point)) for w in ws)
        @test pairset(built.walls) == pairset(direct.walls)
        @test length(built.cells) == length(direct.cells)
        built.tree = build_centroid_tree(built)
        check_submap(built, g)
        check_anchored_equal(built, direct, g, lo, hi)
        check_walls_visibility(built, g, lo, hi)
    end

    # Empty chord set: the root itself is the single cell.
    g = comb_geometry(8)
    built = build_submap_from_chords(g, 0, 8, argmax_x(g, 0, 8), S.Gap[], 1)
    @test length(built.cells) == 1
    @test isempty(built.walls)
    @test built.wall_adj == rebuild_wall_adj(built.cells, built.walls)
end

@testset "fuse_submaps and restore_conformality! pipeline" begin
    g = comb_geometry(16)
    h = populate_hierarchy!(layout_hierarchy(g), g, 1)
    s1 = direct_submap(g, 0, 8, 1, Statistics())
    s2 = direct_submap(g, 8, 16, 1, Statistics())
    fused = fuse_submaps(h, s1, s2; max_width=8)
    @test fused.lo == 0 && fused.hi == 16
    @test fused.extreme == argmax_x(g, 0, 16)
    @test fused.wall_adj == rebuild_wall_adj(fused.cells, fused.walls)
    check_walls_visibility(fused, g, 0, 16)
    @test h.stats.fusion_steps > 0
    before = h.stats.conformality_splits
    restore_conformality!(h, fused; max_width=8)
    @test all(f -> f.sides <= 4, fused.cells)
    fused.tree = build_centroid_tree(fused)
    check_submap(fused, g)
    direct = direct_submap(g, 0, 16, 1)
    check_anchored_equal(fused, direct, g, 0, 16)
    println("fuse+restore comb16: fusion_steps=", h.stats.fusion_steps,
            " conformality_splits_delta=", h.stats.conformality_splits - before,
            " shielding_steps=", h.stats.shielding_steps)
end

@testset "merge_submaps: comb, spiral, star at all granularities" begin
    cases = Tuple{Any,Int,Int,Int}[
        (comb_geometry(16), 0, 8, 16),          # 8 + 8
        (spiral_geometry(32), 0, 16, 32),       # 16 + 16
        (star_geometry(32), 2, 10, 18),         # 16 + 16
        (comb_geometry(64), 0, 32, 64),         # 32 + 32
    ]
    total_fusion = 0
    for (g, lo, mid, hi) in cases
        for gamma in (1, 2, 4, 8)
            h = populate_hierarchy!(layout_hierarchy(g), g, gamma)
            s1 = direct_submap(g, lo, mid, gamma, Statistics())
            s2 = direct_submap(g, mid, hi, gamma, Statistics())
            before_fusion = h.stats.fusion_steps
            merged = merge_submaps(h, s1, s2, gamma; max_width=8)
            delta_fusion = h.stats.fusion_steps - before_fusion
            total_fusion += delta_fusion
            if gamma == 1
                @test delta_fusion > 0
            end
            @test merged.lo == lo && merged.hi == hi
            @test merged.extreme == argmax_x(g, lo, hi)
            @test merged.gamma == gamma
            @test merged.tree !== nothing
            @test h.stats.merges >= 1
            check_submap(merged, g)
            check_walls_visibility(merged, g, lo, hi)
            if gamma == 1
                direct = direct_submap(g, lo, hi, 1)
                check_anchored_equal(merged, direct, g, lo, hi)
            end
            check_oracle_on_merged(h, g, merged, lo, hi)
            println("merge lo=$lo hi=$hi gamma=$gamma cells=", length(merged.cells),
                    " fusionΔ=", delta_fusion,
                    " conf_splits=", h.stats.conformality_splits,
                    " shielding=", h.stats.shielding_steps)
        end
    end
    @test total_fusion > 0
end

@testset "merge_submaps with default max_width" begin
    g = spiral_geometry(32)
    h = populate_hierarchy!(layout_hierarchy(g), g, 2)
    s1 = direct_submap(g, 0, 16, 2, Statistics())
    s2 = direct_submap(g, 16, 32, 2, Statistics())
    merged = merge_submaps(h, s1, s2, 2)
    @test merged.gamma == 2
    check_submap(merged, g)
    check_walls_visibility(merged, g, 0, 32)
    check_oracle_on_merged(h, g, merged, 0, 32)
end

@testset "restore_conformality! exercises shielding splits" begin
    g = star_geometry(64)
    lo, mid, hi = 3, 19, 35
    # Rich (grade-1) dyadic trees so the centroid descent in
    # find_chord_between_arcs visits internal nodes.
    h = populate_hierarchy!(layout_hierarchy(g), g, 1)
    s1 = direct_submap(g, lo, mid, 2, Statistics())
    s2 = direct_submap(g, mid, hi, 2, Statistics())

    # First check full fusion + merge on star64 (valid non-crossing chords).
    raw = fuse_submaps(h, s1, s2; max_width=8)
    # If fusion happened to already be conformal, create a genuine valid
    # >=5-sided cell by removing one wall between two cells with sides >= 3
    # (or 2 + 4 = 4 -> 5+ sides via two contractions) so Lemma 2.4 shielding
    # is guaranteed to execute on valid non-crossing chords.
    if !any(f -> f.sides > 4, raw.cells)
        keep_walls = copy(raw.walls)
        for (wid, (c1, c2)) in enumerate(raw.wall_adj)
            if raw.cells[c1].sides + raw.cells[c2].sides - 2 > 4
                deleteat!(keep_walls, wid)
                raw = build_submap_from_chords(g, lo, hi, raw.extreme, keep_walls, 2)
                break
            end
        end
    end
    @test any(f -> f.sides > 4, raw.cells)
    n_nonconf = count(f -> f.sides > 4, raw.cells)
    conf0 = h.stats.conformality_splits
    sh0 = h.stats.shielding_steps
    restore_conformality!(h, raw; max_width=8)
    conf_delta = h.stats.conformality_splits - conf0
    sh_delta = h.stats.shielding_steps - sh0
    @test conf_delta > 0
    @test sh_delta > 0
    @test all(f -> f.sides <= 4, raw.cells)
    coarsen_submap!(raw, 2, h.stats)
    raw.tree = build_centroid_tree(raw)
    check_submap(raw, g)
    check_walls_visibility(raw, g, lo, hi)
    println("shielding restore: nonconformal_cells=", n_nonconf,
            " conformality_splits_delta=", conf_delta,
            " shielding_steps_delta=", sh_delta)

    # The same merge through the full pipeline.
    sh1 = h.stats.shielding_steps
    merged = merge_submaps(h, s1, s2, 2; max_width=8)
    check_submap(merged, g)
    check_walls_visibility(merged, g, lo, hi)
    check_oracle_on_merged(h, g, merged, lo, hi)
    println("star64 merge: shielding_steps_total=", h.stats.shielding_steps,
            " (delta ", h.stats.shielding_steps - sh1, "), fusion_steps=",
            h.stats.fusion_steps)
end

println("test_merge.jl finished")
