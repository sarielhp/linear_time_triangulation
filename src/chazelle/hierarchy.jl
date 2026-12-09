# ---------------------------------------------------------------------------
# Hierarchy construction, canonical submaps, and the down-phase
# (Chazelle 1991, Sections 4.1-4.2, Lemmas 4.1-4.2)
#
# Up-Phase (Section 4.1): build_hierarchy processes the dyadic block heap
# bottom-up.  A block of at most base_size edges is built directly;
# otherwise its two child submaps are fused (merge_submaps) at the
# canonical granularity 2^ceil(beta * lambda) for a block of 2^lambda
# edges, and a ray-shooting oracle is attached to every non-root block.
#
# canonical_submap (Lemma 4.1) assembles the submap of an arbitrary
# vertex-to-vertex piece [lo, hi] at a requested granularity from the
# aligned dyadic blocks covering it, coarsening copies of the stored
# block submaps upward to the target granularity and merging the pieces
# in a balanced binary tree.  Stored hierarchy submaps are never mutated:
# every piece that will be coarsened or merged is a shallow copy
# (_copy_submap) of the stored vector containers.
#
# Down-Phase (Section 4.2, Lemma 4.2): refine_down starts from the root
# submap at its canonical granularity gamma > 1 and repeatedly refines
# it.  In each genuine refinement step (gamma > base_size) every heavy
# cell is split by projecting the walls of the canonical submaps of its
# heavy bank arcs (Lemma 4.1) into the cell, heavy arcs are split near
# their midpoints, conformality is restored, and the result is coarsened
# to the next canonical granularity.  Once gamma <= base_size every cell
# is completed exactly by direct inward-ray splitting, yielding the full
# visibility map V(P) at granularity 1.
# ---------------------------------------------------------------------------

"""
    _copy_submap(sub) -> Submap

Shallow-copy the cell/wall container vectors of `sub` into a fresh
`Submap`, so that coarsening or otherwise mutating the copy (pushing
walls, replacing cells) never mutates a stored hierarchy submap.
"""
_copy_submap(sub::Submap)::Submap =
    Submap(sub.lo, sub.hi, sub.extreme, sub.gamma, copy(sub.cells),
           copy(sub.walls), copy(sub.wall_adj), sub.tree)

"""
    build_hierarchy(g; beta=1//5, base_size=8) -> Hierarchy

Chazelle Section 4.1 Up-Phase: layout the dyadic block heap over
`0:S.edge_count(g)`, then fill submaps bottom-up by decreasing block id
(children have larger heap ids than parents).  Blocks of at most
`base_size` edges are built by `direct_submap`; a partial rightmost
block with only a left child copies that child (coarsened upward);
otherwise the two child submaps are merged at the block's canonical
granularity.  Every non-root block then receives a ray-shooting oracle
built from its submap.
"""
function build_hierarchy(g::S.Geometry; beta::Rational{Int}=1//5,
                         base_size::Int=8)::Hierarchy
    (beta > 0 && beta < 1//4) ||
        throw(ArgumentError("build_hierarchy: beta must satisfy 0 < beta < 1//4"))
    base_size >= 2 ||
        throw(ArgumentError("build_hierarchy: base_size must be at least 2"))
    h = layout_hierarchy(g; beta=beta, base_size=base_size)
    for id in length(h.blocks):-1:1
        b = h.blocks[id]
        b === nothing && continue
        m = b.hi - b.lo
        lambda = m <= 1 ? 0 : ceil(Int, log2(m))
        gamma = canonical_gamma(lambda, h.beta)
        sub = if m <= h.base_size
            direct_submap(g, b.lo, b.hi, gamma, h.stats)
        elseif 2id + 1 > length(h.blocks) || h.blocks[2id + 1] === nothing
            # Partial rightmost block with only a left child.
            child = h.submaps[2id]
            child === nothing &&
                error("build_hierarchy: block $id has no left-child submap")
            s = _copy_submap(child)
            if gamma > s.gamma
                coarsen_submap!(s, gamma, h.stats)
                s.tree = build_centroid_tree(s)
            end
            s
        else
            left = h.submaps[2id]
            right = h.submaps[2id + 1]
            (left === nothing || right === nothing) &&
                error("build_hierarchy: block $id is missing a child submap")
            max_w = max(1, min(gamma, b.width ÷ 2))
            merge_submaps(h, left, right, gamma; max_width=max_w)
        end
        h.submaps[id] = sub
        if id > 1
            h.oracles[id] = build_oracle(g, b, sub, h.stats)
        end
    end
    return h
end

"""
    canonical_submap(h, lo, hi; target_gamma=nothing) -> Submap

Chazelle Lemma 4.1: the submap of the vertex-to-vertex piece `[lo, hi]`
at granularity `target_gamma` (the canonical granularity of the piece
when not given).  Pieces of at most `base_size` edges are built
directly.  Otherwise `[lo, hi)` is decomposed by `arc_cut` into aligned
dyadic blocks of width at most `prevpow(2, hi - lo)`; a single stored
block submap is copied (and coarsened upward if needed), while several
blocks are copied, coarsened upward to the target granularity, and
merged pairwise in a balanced binary tree.
"""
function canonical_submap(h::Hierarchy, lo::Int, hi::Int;
                          target_gamma::Union{Nothing,Int}=nothing)::Submap
    m = hi - lo
    m >= 1 ||
        throw(ArgumentError("canonical_submap: need hi > lo, got [$lo, $hi]"))
    g = h.geometry
    lambda = m <= 1 ? 0 : ceil(Int, log2(m))
    gamma = target_gamma === nothing ? canonical_gamma(lambda, h.beta) :
            target_gamma
    if m <= h.base_size
        return direct_submap(g, lo, hi, gamma, h.stats)
    end
    entry = S.Entry(S.BANK, 1, _vertex_contact(g, lo), _vertex_contact(g, hi))
    cut = arc_cut(h, entry; max_width=prevpow(2, m))
    if length(cut.block_ids) == 1
        stored = h.submaps[cut.block_ids[1]]
        stored === nothing &&
            error("canonical_submap: block $(cut.block_ids[1]) has no submap")
        sub = _copy_submap(stored)
        if gamma > sub.gamma
            coarsen_submap!(sub, gamma, h.stats)
            sub.tree = build_centroid_tree(sub)
        end
        return sub
    end
    isempty(cut.block_ids) &&
        error("canonical_submap: arc_cut produced no blocks for [$lo, $hi]")
    pieces = Submap[]
    for bid in cut.block_ids
        stored = h.submaps[bid]
        stored === nothing && error("canonical_submap: block $bid has no submap")
        push!(pieces, _copy_submap(stored))
    end
    for p in pieces
        if p.gamma < gamma
            coarsen_submap!(p, gamma, h.stats)
            p.tree = build_centroid_tree(p)
        end
    end
    merge_width = max(1, min(gamma, h.padded ÷ 2))
    while length(pieces) > 1
        nxt = Submap[]
        i = 1
        while i <= length(pieces)
            if i == length(pieces)
                push!(nxt, pieces[i])
                break
            end
            push!(nxt, merge_submaps(h, pieces[i], pieces[i + 1], gamma;
                                     max_width=merge_width))
            i += 2
        end
        pieces = nxt
    end
    return pieces[1]
end

"""
    _finish_cell_direct!(g, cell, walls) -> Vector{S.Face}

Complete one bounded-size cell to full visibility by the same loop as
`direct_submap`: expand the pending face, take its first inward vertical
ray, shoot it with `direct_hit`, and split with `split_face`, appending
every new wall to `walls` (with id `length(walls)` after the push, as in
`direct_submap`).  Returns the completed faces.
"""
function _finish_cell_direct!(g::S.Geometry, cell::S.Face,
                              walls::Vector{S.Gap})::Vector{S.Face}
    pending = S.Face[cell]
    leaves = S.Face[]
    while !isempty(pending)
        f = pop!(pending)
        segments = S.expand(g, f)
        rays = S.inward_rays(segments)
        if isempty(rays)
            push!(leaves, f)
        else
            p, d = first(rays)
            hit = S.direct_hit(g, segments, p.point, d)
            hit === nothing &&
                error("_finish_cell_direct!: inward ray from $(p.point) misses the face")
            gap = S.Gap(p, hit)
            push!(walls, gap)
            c1, c2 = S.split_face(g, f, gap, length(walls))
            push!(pending, c1, c2)
        end
    end
    return leaves
end

"""
    refine_down(h, root_sub) -> Submap

Chazelle Section 4.2 Down-Phase (Lemma 4.2): refine a copy of the root
submap from its canonical granularity down to gamma == 1, the full
visibility map.  While `gamma > base_size`, each step computes
`next_gamma = canonical_gamma(round(log2(gamma)))` (strictly smaller),
projects into every heavy cell the walls of `canonical_submap`s of its
heavy bank arcs, splits heavy arcs and non-conformal cells, and
coarsens to `next_gamma`.  Once `gamma <= base_size`, every cell is
finished exactly by `_finish_cell_direct!`.
"""
function refine_down(h::Hierarchy, root_sub::Submap)::Submap
    g = h.geometry
    cur = _copy_submap(root_sub)
    iterations = 0
    while cur.gamma > 1
        iterations += 1
        iterations <= 64 ||
            error("refine_down: more than 64 refinement steps (gamma stuck at $(cur.gamma))")
        h.stats.down_refinements += 1
        if cur.gamma <= h.base_size
            new_cells = S.Face[]
            for cell in cur.cells
                append!(new_cells, _finish_cell_direct!(g, cell, cur.walls))
            end
            cur.wall_adj = rebuild_wall_adj(new_cells, cur.walls)
            cur.cells = new_cells
            cur.gamma = 1
            cur.tree = nothing
            break
        end
        # Genuine multi-step Lemma 4.2 refinement.
        k = max(1, round(Int, log2(cur.gamma)))
        next_gamma = canonical_gamma(k, h.beta)
        if next_gamma >= cur.gamma
            next_gamma = max(1, cur.gamma ÷ 2)
        end
        new_cells = S.Face[]
        for R in cur.cells
            if region_weight(R) <= next_gamma
                push!(new_cells, R)
                continue
            end
            frags = S.Face[R]
            candidates = S.Gap[]
            seen_gaps = Set{Tuple{S.Point,S.Point}}()
            for e in R.entries
                (e.kind == S.BANK && S.edge_mass(e) > next_gamma) || continue
                lo_e, hi_e = minmax(e.a.parameter, e.b.parameter)
                a = ceil(Int, lo_e)
                b = floor(Int, hi_e)
                b > a || continue
                sub_e = canonical_submap(h, a, b; target_gamma=next_gamma)
                for w in sub_e.walls, (c, other) in ((w.a, w.b), (w.b, w.a))
                    S.on_chain(c) || continue
                    (lo_e <= c.parameter <= hi_e) || continue
                    c.point[2] == other.point[2] && continue
                    cR = _resolve_contact_on_face(R, c)
                    cR === nothing && continue
                    d0 = other.point[2] > c.point[2] ? 1 : -1
                    gap = nothing
                    for d in (d0, -d0)
                        _locate_try(g, R, cR, d) === nothing && continue
                        hit = local_shoot_face(h, R, cR.point, d;
                                               max_width=cur.gamma)
                        hit === nothing && continue
                        hit_c = _resolve_contact_on_face(R, hit)
                        hit_c === nothing && (hit_c = hit)
                        hit_c.point == cR.point && continue
                        _locate_try(g, R, hit_c, -d) === nothing && continue
                        collinear = false
                        for ee in R.entries
                            ee.kind == S.WALL || continue
                            if _segments_overlap_collinear_positive(
                                    cR.point, hit_c.point, ee.a.point, ee.b.point)
                                collinear = true
                                break
                            end
                        end
                        collinear && continue
                        gap = S.Gap(cR, hit_c)
                        break
                    end
                    gap === nothing && continue
                    key = (min(gap.a.point, gap.b.point),
                           max(gap.a.point, gap.b.point))
                    key in seen_gaps && continue
                    push!(seen_gaps, key)
                    push!(candidates, gap)
                end
            end
            sort!(candidates;
                  by=gap -> (min(gap.a.point, gap.b.point),
                             max(gap.a.point, gap.b.point)))
            # Insert the projected chords into R one at a time, always
            # splitting the current fragment that owns both endpoints.
            # Endpoints already split away or collinearly covered by an
            # inserted wall are skipped.
            for gap in candidates
                for idx in eachindex(frags)
                    frag = frags[idx]
                    ca = _resolve_contact_on_face(frag, gap.a)
                    cb = _resolve_contact_on_face(frag, gap.b)
                    (ca === nothing || cb === nothing) && continue
                    ca.point == cb.point && continue
                    bad = false
                    for ee in frag.entries
                        ee.kind == S.WALL || continue
                        if ((ee.a.point == ca.point && ee.b.point == cb.point) ||
                            (ee.a.point == cb.point && ee.b.point == ca.point) ||
                            _segments_overlap_collinear_positive(
                                ca.point, cb.point, ee.a.point, ee.b.point))
                            bad = true
                            break
                        end
                    end
                    bad && continue
                    ngap = S.Gap(ca, cb)
                    new_id = length(cur.walls) + 1
                    split = try
                        S.split_face(g, frag, ngap, new_id)
                    catch
                        nothing
                    end
                    split === nothing && continue
                    push!(cur.walls, ngap)
                    frags[idx] = split[1]
                    push!(frags, split[2])
                    break
                end
            end
            append!(new_cells, frags)
        end
        cur.cells = new_cells
        cur.wall_adj = rebuild_wall_adj(cur.cells, cur.walls)
        _split_heavy_arcs!(h, cur, next_gamma; max_width=cur.gamma)
        restore_conformality!(h, cur; max_width=cur.gamma)
        coarsen_submap!(cur, next_gamma, h.stats)
        cur.gamma = next_gamma
    end
    return cur
end

"""
    compute_hits(g; beta=1//5, base_size=8) -> (; hits, stats, hierarchy, root)

Build the hierarchy, refine the root submap to the full visibility map,
and extract the exact `n x 2` matrix of vertical hits: `hits[i, 1]` is
the downward hit from vertex `i - 1` and `hits[i, 2]` the upward hit.
Only anchored walls (at least one endpoint an original vertex) record a
hit, checking both endpoints of every wall; augmented walls with no
vertex endpoint are ignored.  The extreme vertex has no walls: its two
hits are the frame exits, since `open_root` clips the root at
`root.extreme` with `FRAME(2)` on its vertical line.
"""
function compute_hits(g::S.Geometry; beta::Rational{Int}=1//5,
                      base_size::Int=8)
    h = build_hierarchy(g; beta=beta, base_size=base_size)
    root_stored = h.submaps[1]
    root_stored === nothing && error("compute_hits: hierarchy has no root submap")
    root = refine_down(h, root_stored)
    n = length(g.vertices)
    tmp = Matrix{Union{Nothing,S.Contact}}(nothing, n, 2)
    for w in root.walls
        for (src, dst) in ((w.a, w.b), (w.b, w.a))
            S.is_vertex(src) || continue
            idx = Int(src.parameter) + 1
            (1 <= idx <= n) ||
                error("compute_hits: vertex parameter $(src.parameter) out of range")
            dst.point[2] == src.point[2] && continue
            d = dst.point[2] > src.point[2] ? 1 : -1
            col = d > 0 ? 2 : 1
            cur_hit = tmp[idx, col]
            if cur_hit === nothing
                tmp[idx, col] = dst
            elseif cur_hit.point != dst.point
                nearer = S.take_nearer(cur_hit, dst, d)
                nearer === nothing || (tmp[idx, col] = nearer)
            end
        end
    end
    v_ext = S.vertex(g, root.extreme)
    tmp[root.extreme + 1, 1] = S.frame_exit(g, v_ext, -1)
    tmp[root.extreme + 1, 2] = S.frame_exit(g, v_ext, 1)
    missing = Tuple{Int,Int}[]
    for i in 1:n, col in 1:2
        tmp[i, col] === nothing && push!(missing, (i, col))
    end
    isempty(missing) ||
        error("compute_hits: missing anchored hits at $(missing)")
    hits = Matrix{S.Contact}(undef, n, 2)
    for i in eachindex(tmp)
        hits[i] = tmp[i]
    end
    return (; hits, stats=h.stats, hierarchy=h, root)
end
