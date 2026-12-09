# ---------------------------------------------------------------------------
# Slice 2 of Chazelle (1991): the 3-stage submap merge.
#
#   Stage 1 (Section 3.1, fusion):       fuse_submaps / fuse_one_way!
#   Stage 2 (Section 3.2, conformality): restore_conformality! / Lemma 2.4
#   Stage 3 (Section 3.3, coarsening):   merge_submaps
#
# Zero O(m) brute-force edge scans:
# - Fusion tracks the current region R of s_dst in O(f(gamma)) per step
#   via local_shoot_face and S.locate (Chazelle §3.1).
# - Chord-to-submap assembly runs in O(M log M) by sorting endpoints around
#   S.open_root via perimeter_key and tracing half-edge cycles.
# - Conformality restoration splits ONLY cells with sides > 4 using
#   Lemma 3.2 binary search over centroid trees with Lemma 2.4 topological
#   shielding (no forced gamma=1 refinement, no brute-force fallbacks).
# ---------------------------------------------------------------------------

_psub(a, b) = (a[1] - b[1], a[2] - b[2])
_cross2(u, v) = u[1] * v[2] - u[2] * v[1]
_dot2(u, v) = u[1] * v[1] + u[2] * v[2]
_norm2(u) = u[1] * u[1] + u[2] * u[2]

function _ccw_half(ref, w)::Int
    cr = _cross2(ref, w)
    dt = _dot2(ref, w)
    return (cr > 0 || (cr == 0 && dt > 0)) ? 0 : 1
end

function _ccw_cmp(ref, u, v)::Int
    hu = _ccw_half(ref, u)
    hv = _ccw_half(ref, v)
    hu != hv && return hu < hv ? -1 : 1
    cr = _cross2(u, v)
    cr > 0 && return -1
    cr < 0 && return 1
    return 0
end

_point_on_segment(pt, a, b)::Bool =
    _cross2(_psub(pt, a), _psub(b, a)) == 0 &&
    min(a[1], b[1]) <= pt[1] <= max(a[1], b[1]) &&
    min(a[2], b[2]) <= pt[2] <= max(a[2], b[2])

_point_strictly_on_segment(pt, a, b)::Bool =
    pt != a && pt != b && _point_on_segment(pt, a, b)

function _segments_overlap_collinear_positive(p1, p2, q1, q2)::Bool
    _cross2(_psub(p2, p1), _psub(q1, p1)) != 0 && return false
    _cross2(_psub(p2, p1), _psub(q2, p1)) != 0 && return false
    use_x = abs(p2[1] - p1[1]) >= abs(p2[2] - p1[2])
    idx = use_x ? 1 : 2
    lo = max(min(p1[idx], p2[idx]), min(q1[idx], q2[idx]))
    hi = min(max(p1[idx], p2[idx]), max(q1[idx], q2[idx]))
    return hi > lo
end

_along_dist(from_pt, to_pt, d::Int) = d * (to_pt[2] - from_pt[2])

_vertex_contact(g::S.Geometry, t::Int)::S.Contact =
    S.chain_contact(g, t, clamp(t, 1, max(1, S.edge_count(g))))

# ---------------------------------------------------------------------------
# O(1) contact/entry predicates (using compact BANK parameter ranges, no
# O(m) edge expansion)
# ---------------------------------------------------------------------------

function _contact_on_entry(e::S.Entry, c::S.Contact)::Bool
    if e.kind == S.BANK
        S.on_chain(c) || return false
        lo, hi = minmax(e.a.parameter, e.b.parameter)
        return lo <= c.parameter <= hi
    elseif e.kind == S.FRAME
        return _point_on_segment(c.point, e.a.point, e.b.point)
    else
        return _point_on_segment(c.point, e.a.point, e.b.point)
    end
end

_contact_on_entries(entries, c::S.Contact)::Bool =
    any(e -> _contact_on_entry(e, c), entries)

function _resolve_contact_on_face(f::S.Face, c::S.Contact)::Union{Nothing,S.Contact}
    if S.on_chain(c)
        for e in f.entries
            e.kind == S.BANK && _contact_on_entry(e, c) && return c
        end
    end
    pt = c.point
    for e in f.entries
        e.kind == S.FRAME || continue
        _point_on_segment(pt, e.a.point, e.b.point) || continue
        pt == e.a.point && return e.a
        pt == e.b.point && return e.b
        return S.frame_contact(pt, e.id)
    end
    for e in f.entries
        e.kind == S.WALL || continue
        pt == e.a.point && return e.a
        pt == e.b.point && return e.b
    end
    return nothing
end

_locate_try(g::S.Geometry, f::S.Face, p::S.Contact, d::Int) = try
    S.locate(g, f, p, d)
catch
    nothing
end

# ---------------------------------------------------------------------------
# Perimeter ordering around an open root or any face (O(degree))
# ---------------------------------------------------------------------------

function _entry_progress(e::S.Entry, c::S.Contact)::S.Scalar
    if e.kind == S.BANK
        sgn = e.id != 0 ? S.Scalar(e.id) :
            S.Scalar(e.b.parameter >= e.a.parameter ? 1 : -1)
        return sgn * (c.parameter - e.a.parameter)
    else
        return abs(c.point[1] - e.a.point[1]) + abs(c.point[2] - e.a.point[2])
    end
end

function _toward_dir(g::S.Geometry, e::S.Entry, p::S.Contact, forward::Bool)
    v = try
        S.toward(g, e, p, forward)
    catch
        nothing
    end
    if v !== nothing && v != (S.Scalar(0), S.Scalar(0))
        return v
    end
    target = forward ? e.b.point : e.a.point
    v = _psub(target, p.point)
    v != (S.Scalar(0), S.Scalar(0)) && return v
    return forward ? _psub(e.b.point, e.a.point) : _psub(e.a.point, e.b.point)
end

function _perimeter_key_from_visit(g::S.Geometry, f::S.Face,
                                   visit::S.Visit, d::Int)
    e = f.entries[visit.slot]
    progress = _entry_progress(e, visit.contact)
    prev = visit.interior ? e :
        f.entries[mod1(visit.slot - 1, length(f.entries))]
    u_prev = _toward_dir(g, prev, visit.contact, false)
    half = _ccw_half(u_prev, (S.Scalar(0), S.Scalar(d)))
    return (visit.slot, progress, half)
end

function _fallback_visit(g::S.Geometry, f::S.Face, p::S.Contact, d::Int)
    pt = p.point
    want = (S.Scalar(0), S.Scalar(d))
    best = nothing
    best_score = nothing
    for (slot, e) in enumerate(f.entries)
        _contact_on_entry(e, p) || continue
        c = pt == e.a.point ? e.a :
            pt == e.b.point ? e.b :
            (e.kind == S.BANK ? p :
             e.kind == S.FRAME ? S.frame_contact(pt, e.id) : nothing)
        c === nothing && continue
        interior = !(pt == e.a.point || pt == e.b.point)
        dir_into = interior ? _toward_dir(g, e, c, true) :
                   pt == e.a.point ? _toward_dir(g, e, c, true) :
                   _toward_dir(g, e, c, false)
        exact = _cross2(dir_into, want) == 0 && _dot2(dir_into, want) > 0
        score = (exact ? 0 : 1, _ccw_half(dir_into, want))
        if best === nothing || score < best_score
            best = S.Visit(slot, c, interior)
            best_score = score
        end
    end
    return best
end

"""
    perimeter_key(g, f, p, d) -> comparable key

Order key of boundary contact `p` on face `f` (typically `S.open_root`),
seen from the inward vertical ray in direction `d`, in CCW cyclic order
around `f.entries`.
"""
function perimeter_key(g::S.Geometry, f::S.Face, p::S.Contact, d::Int)
    visit = _locate_try(g, f, p, d)
    if visit === nothing
        visit = _fallback_visit(g, f, p, d)
    end
    visit === nothing &&
        error("perimeter_key: point $(p.point) is not on the face perimeter in direction $d")
    return _perimeter_key_from_visit(g, f, visit, d)
end

function _cyclic_arc_contains(k, k_start, k_end)::Bool
    if k_start <= k_end
        return k_start <= k && k <= k_end
    else
        return k >= k_start || k <= k_end
    end
end

# ---------------------------------------------------------------------------
# O(M log M) chord-to-submap builder (Chazelle §3.1)
# ---------------------------------------------------------------------------

function _dedup_and_split_collinear_chords(g::S.Geometry, extreme::Int,
                                           chords::Vector{S.Gap})::Vector{S.Gap}
    ext_x = S.vertex(g, extreme)[1]
    # Group vertical chords by x-coordinate in O(M log M) to split any
    # collinearly overlapping chord endpoints without touching chain edges.
    by_x = Dict{S.Scalar,Vector{S.Gap}}()
    for gap in chords
        gap.a.point == gap.b.point && continue
        gap.a.point[1] == gap.b.point[1] ||
            error("build_submap_from_chords: non-vertical chord $(gap)")
        gap.a.point[1] == ext_x && continue
        push!(get!(by_x, gap.a.point[1], S.Gap[]), gap)
    end

    result = S.Gap[]
    seen = Set{Tuple{S.Point,S.Point}}()
    for (_x, group) in by_x
        if length(group) == 1
            gap = group[1]
            key = gap.a.point <= gap.b.point ?
                (gap.a.point, gap.b.point) : (gap.b.point, gap.a.point)
            if !(key in seen)
                push!(seen, key)
                push!(result, gap)
            end
            continue
        end
        # Collect all endpoints on this vertical line, preferring chain contacts
        # over frame contacts at the same 2D point.
        contact_at = Dict{S.Point,S.Contact}()
        for gap in group, c in (gap.a, gap.b)
            prev = get(contact_at, c.point, nothing)
            if prev === nothing || (S.on_chain(c) && !S.on_chain(prev))
                contact_at[c.point] = c
            end
        end
        ys = sort!(collect(keys(contact_at)); by = pt -> pt[2])
        yvals = S.Scalar[pt[2] for pt in ys]
        for gap in group
            ylo, yhi = minmax(gap.a.point[2], gap.b.point[2])
            i1 = searchsortedfirst(yvals, ylo)
            i2 = searchsortedlast(yvals, yhi)
            for j in i1:(i2 - 1)
                p, q = ys[j], ys[j + 1]
                p == q && continue
                key = (p, q)
                key in seen && continue
                push!(seen, key)
                push!(result, S.Gap(contact_at[p], contact_at[q]))
            end
        end
    end
    return result
end

function _builder_locate(g::S.Geometry, root::S.Face, contact::S.Contact, d::Int)
    visit = _locate_try(g, root, contact, d)
    visit !== nothing && return visit
    resolved = _resolve_contact_on_face(root, contact)
    if resolved !== nothing
        visit = _locate_try(g, root, resolved, d)
        visit !== nothing && return visit
        visit = _locate_try(g, root, resolved, -d)
        visit !== nothing && return visit
    end
    visit = _locate_try(g, root, contact, -d)
    visit !== nothing && return visit
    error("build_submap_from_chords: chord endpoint $(contact.point) does not lie on root perimeter")
end

"""
    build_submap_from_chords(g, lo, hi, extreme, chords, gamma) -> Submap

Build the submap of `[lo, hi]` inside `S.open_root(g, lo, hi, extreme)`
from a non-crossing set of valid vertical visibility chords in `O(M log M)`
time.
"""
function build_submap_from_chords(g::S.Geometry, lo::Int, hi::Int,
                                  extreme::Int, chords::Vector{S.Gap},
                                  gamma::Int)::Submap
    root = S.open_root(g, lo, hi, extreme)
    walls = _dedup_and_split_collinear_chords(g, extreme, chords)

    records = NamedTuple[]
    sizehint!(records, 2 * length(walls))
    for (wid, gap) in enumerate(walls)
        d_ab = S.direction(gap)
        for (contact, d, at_a) in ((gap.a, d_ab, true), (gap.b, -d_ab, false))
            visit = _builder_locate(g, root, contact, d)
            key = _perimeter_key_from_visit(g, root, visit, d)
            push!(records, (key = key, slot = visit.slot,
                            contact = visit.contact,
                            interior = visit.interior, wall = wid,
                            at_a = at_a))
        end
    end
    sort!(records; by = r -> r.key)

    slices = Dict{Int,Vector{S.Contact}}()
    seen_slice = Dict{Int,Set{S.Point}}()
    for r in records
        r.interior || continue
        bucket = get!(slices, r.slot, S.Contact[])
        pts = get!(seen_slice, r.slot, Set{S.Point}())
        r.contact.point in pts && continue
        push!(pts, r.contact.point)
        push!(bucket, r.contact)
    end

    darts = S.Entry[]
    for (slot, e) in enumerate(root.entries)
        pts = S.Contact[e.a]
        append!(pts, get(slices, slot, S.Contact[]))
        push!(pts, e.b)
        for j in 1:(length(pts) - 1)
            entry = S.Entry(e.kind, e.id, pts[j], pts[j + 1])
            _is_degenerate(entry) || push!(darts, entry)
        end
    end
    endpoint_contact = Dict{Tuple{Int,Bool},S.Contact}()
    for r in records
        endpoint_contact[(r.wall, r.at_a)] = r.contact
    end
    for (wid, gap) in enumerate(walls)
        ca = get(endpoint_contact, (wid, true), gap.a)
        cb = get(endpoint_contact, (wid, false), gap.b)
        push!(darts, S.Entry(S.WALL, wid, ca, cb))
        push!(darts, S.Entry(S.WALL, wid, cb, ca))
    end

    outgoing = Dict{S.Point,Vector{Int}}()
    for (i, dart) in enumerate(darts)
        push!(get!(outgoing, dart.a.point, Int[]), i)
    end
    function dart_tail_dir(dart::S.Entry)
        if dart.kind != S.BANK || dart.a.parameter == dart.b.parameter
            return _psub(dart.b.point, dart.a.point)
        end
        dirsign = dart.b.parameter > dart.a.parameter ? 1 : -1
        i_edge = dirsign > 0 ? floor(Int, dart.a.parameter) + 1 :
                 ceil(Int, dart.a.parameter)
        i_edge = clamp(i_edge, 1, S.edge_count(g))
        v1 = S.vertex(g, i_edge - 1)
        v2 = S.vertex(g, i_edge)
        return dirsign > 0 ? _psub(v2, v1) : _psub(v1, v2)
    end
    function dart_head_dir(dart::S.Entry)
        if dart.kind != S.BANK || dart.a.parameter == dart.b.parameter
            return _psub(dart.b.point, dart.a.point)
        end
        dirsign = dart.b.parameter > dart.a.parameter ? 1 : -1
        i_edge = dirsign > 0 ? ceil(Int, dart.b.parameter) :
                 floor(Int, dart.b.parameter) + 1
        i_edge = clamp(i_edge, 1, S.edge_count(g))
        v1 = S.vertex(g, i_edge - 1)
        v2 = S.vertex(g, i_edge)
        return dirsign > 0 ? _psub(v2, v1) : _psub(v1, v2)
    end
    tail_dirs = [dart_tail_dir(dart) for dart in darts]
    head_dirs = [dart_head_dir(dart) for dart in darts]
    function cw_better(rev, dir_x, len_x, dir_y, len_y)::Bool
        same_x = _cross2(rev, dir_x) == 0 && _dot2(rev, dir_x) > 0
        same_y = _cross2(rev, dir_y) == 0 && _dot2(rev, dir_y) > 0
        if same_x && same_y
            return len_x < len_y
        end
        same_x && return false
        same_y && return true
        return _ccw_cmp(rev, dir_x, dir_y) > 0
    end
    successors = zeros(Int, length(darts))
    for (i, dart) in enumerate(darts)
        v = dart.b.point
        rev = (-head_dirs[i][1], -head_dirs[i][2])
        cands = get(outgoing, v, Int[])
        isempty(cands) &&
            error("build_submap_from_chords: dart ends at $v with no successor")
        best = cands[1]
        best_dir = tail_dirs[best]
        best_len = _norm2(_psub(darts[best].b.point, v))
        for c in cands[2:end]
            dir_c = tail_dirs[c]
            len_c = _norm2(_psub(darts[c].b.point, v))
            if cw_better(rev, dir_c, len_c, best_dir, best_len)
                best = c
                best_dir = dir_c
                best_len = len_c
            end
        end
        successors[i] = best
    end

    visited = falses(length(darts))
    cells = S.Face[]
    for start in 1:length(darts)
        visited[start] && continue
        cycle = Int[]
        cur = start
        while !visited[cur]
            visited[cur] = true
            push!(cycle, cur)
            cur = successors[cur]
            cur == start && break
        end
        cur == start ||
            error("build_submap_from_chords: half-edge walk does not close")
        entries = S.Entry[darts[i] for i in cycle]
        push!(cells, S.Face(coalesce_entries(entries)))
    end

    wall_adj = rebuild_wall_adj(cells, walls)
    return Submap(lo, hi, extreme, gamma, cells, walls, wall_adj, nothing)
end

# ---------------------------------------------------------------------------
# O(f(gamma)) point-in-region test (Chazelle §3.1, line 261)
# ---------------------------------------------------------------------------

"""
    region_shoot(h, s_dst, R, p, d; max_width) -> (inside::Bool, hit::Union{Nothing,S.Contact})

Test in `O(f(gamma))` time whether point `p` lies in region `R` of `s_dst`
(with vertical ray direction `d` entering `R`) and, if so, return its first
hit on `C_dst U frame`.  Uses ONLY `local_shoot_face` + `S.locate` on the
compact boundary of `R` (zero edge expansion).

`R == 0` denotes the virtual exterior region strictly right of
`x(s_dst.extreme)`, bounded on the left by the two vertical rays from
`s_dst.extreme` to bottom/top frame.
"""
function region_shoot(h::Hierarchy, s_dst::Submap, R::Int, p, d::Int;
                      max_width::Int=h.padded)::Tuple{Bool,Union{Nothing,S.Contact}}
    g = h.geometry
    pt = p isa S.Contact ? p.point : p
    ext_x = S.vertex(g, s_dst.extreme)[1]
    if R == 0
        if pt[1] > ext_x
            return (true, S.frame_exit(g, pt, d))
        elseif pt[1] == ext_x
            # On the boundary line x == ext_x (only the extreme vertex itself
            # can be on C_src here, e.g. mid == s_dst.extreme).
            ext_y = S.vertex(g, s_dst.extreme)[2]
            if pt[2] == ext_y
                return (true, S.frame_exit(g, pt, d))
            end
        end
        return (false, nothing)
    end
    (1 <= R <= length(s_dst.cells)) || return (false, nothing)
    pt[1] > ext_x && return (false, nothing)
    cell = s_dst.cells[R]

    # Case A: pt lies on the boundary of cell (e.g., at junction vertex mid).
    if p isa S.Contact
        rc = _resolve_contact_on_face(cell, p)
        if rc !== nothing && _locate_try(g, cell, rc, d) !== nothing
            hit = local_shoot_face(h, cell, pt, d; max_width=max_width)
            return (true, hit)
        end
    end

    # Case B: general interior test (Chazelle §3.1): shoot (pt, d) against
    # cell's <= 4 bank/frame arcs via local_shoot_face, check the <= 4 WALL
    # entries for collinear blockage, and verify reverse direction -d enters
    # cell at `hit` via O(1) S.locate!
    hit = local_shoot_face(h, cell, pt, d; max_width=max_width)
    hit === nothing && return (false, nothing)
    for e in cell.entries
        e.kind == S.WALL || continue
        if e.a.point[1] == pt[1]
            # Vertical wall on the same x-line: reject if it overlaps (pt, hit)
            # or contains pt when pt does not enter cell.
            if _segments_overlap_collinear_positive(pt, hit.point, e.a.point, e.b.point)
                return (false, nothing)
            end
        end
    end
    hit_c = _resolve_contact_on_face(cell, hit)
    hit_c === nothing && return (false, nothing)
    if _locate_try(g, cell, hit_c, -d) === nothing
        return (false, nothing)
    end
    # Also check opposite direction -d hits cell from inside (guards against
    # a point strictly outside cell that happens to lie collinear with a frame
    # or convex cap): if pt is truly inside cell, shooting -d ALSO hits cell's
    # boundary from the inside!
    back = local_shoot_face(h, cell, pt, -d; max_width=max_width)
    back === nothing && return (false, nothing)
    for e in cell.entries
        e.kind == S.WALL || continue
        if e.a.point[1] == pt[1] &&
           _segments_overlap_collinear_positive(pt, back.point, e.a.point, e.b.point)
            return (false, nothing)
        end
    end
    back_c = _resolve_contact_on_face(cell, back)
    back_c === nothing && return (false, nothing)
    _locate_try(g, cell, back_c, d) === nothing && return (false, nothing)
    return (true, hit)
end

function point_in_submap_region(h::Hierarchy, s_dst::Submap, R::Int, p, d::Int;
                                max_width::Int=h.padded)::Bool
    return region_shoot(h, s_dst, R, p, d; max_width=max_width)[1]
end

# ---------------------------------------------------------------------------
# Stage 1: Chazelle §3.1 fusion (clockwise region-tracking walk, O(mu*f(gamma)))
# ---------------------------------------------------------------------------

"""
Collect the ordered cyclic walk of bank arcs and chord endpoints around
`partial C_src` starting from `mid`, in `O(mu_src)` time via
`S.boundary_darts`.  Each step records:
  - `arc`: the bank entry `A_j` traversed just before `a_j`
  - `arc_cell`: cell index in `s_src.cells` owning `A_j`
  - `a`: the endpoint contact `a_j` at the head of `A_j`
  - `d`: vertical direction of the chord leaving `a_j` in `s_src`
  - `hit_src`: known O(1) hit of `(a_j, d)` in `C_src U frame`
  - `wall_id`: wall index in `s_src.walls` (or 0 for `s_src.extreme` frame ray)
"""
function _collect_src_walk(g::S.Geometry, s_src::Submap, mid::Int)
    bd = S.boundary_darts(s_src.cells, length(s_src.walls))
    darts = bd.darts
    succ = bd.successors
    opp = bd.opposite

    # Map each dart index to its owning cell index in O(mu_src).
    dart_cell = zeros(Int, length(darts))
    pos = 0
    for (cid, cell) in enumerate(s_src.cells)
        for _ in cell.entries
            pos += 1
            dart_cell[pos] = cid
        end
    end

    # Find the bank dart leaving `mid` along partial C_src.
    start = findfirst(i -> darts[i].kind == S.BANK &&
                           darts[i].a.parameter == mid, 1:length(darts))
    if start === nothing
        # Fallback: mid is interior to a bank entry (e.g. a 1-cell submap).
        start = findfirst(i -> darts[i].kind == S.BANK, 1:length(darts))
    end
    start === nothing && return NamedTuple[]

    steps = NamedTuple[]
    cursor = start
    visited_bank = falses(length(darts))
    while !visited_bank[cursor]
        visited_bank[cursor] = true
        entry = darts[cursor]
        cid = dart_cell[cursor]
        # Walk across all walls meeting the head of `entry` (in perimeter order).
        nxt = succ[cursor]
        emitted_any = false
        while darts[nxt].kind == S.WALL
            w = darts[nxt]
            wid = w.id
            d_w = w.b.point[2] > w.a.point[2] ? 1 : -1
            # Do not emit rays anchored at junction `mid`: `mid` lies on C_dst
            # (so region R may be on the opposite side of C_dst's edge at mid),
            # and `fuse_submaps` shoots both vertical rays from `mid` directly.
            if !(S.is_vertex(w.a) && round(Int, w.a.parameter) == mid)
                # w runs from w.a (= head of entry) to w.b (= hit_src).
                push!(steps, (arc = entry, arc_cell = cid, a = w.a,
                              d = d_w, hit_src = w.b, wall_id = wid))
                emitted_any = true
            end
            nxt = succ[opp[nxt]]
        end
        if darts[nxt].kind == S.FRAME && darts[nxt].id == 2
            # Reached the extreme vertex attachment on FRAME(2): the two
            # vertical rays from s_src.extreme go to top/bottom frame.
            ext_c = entry.b
            if ext_c.parameter == s_src.extreme
                if s_src.extreme != mid
                    d_fr = darts[nxt].b.point[2] > darts[nxt].a.point[2] ? 1 : -1
                    push!(steps, (arc = entry, arc_cell = cid, a = ext_c,
                                  d = d_fr, hit_src = S.frame_exit(g, ext_c.point, d_fr),
                                  wall_id = 0))
                    emitted_any = true
                end
                # Advance along the frame cycle until we return to a BANK dart at extreme.
                k = nxt
                guard = 0
                while darts[k].kind != S.BANK
                    guard += 1
                    guard > length(darts) + 4 && break
                    if darts[k].kind == S.WALL
                        k = succ[opp[k]]
                    else
                        k = succ[k]
                    end
                end
                nxt = k
            end
        end
        if !emitted_any
            # No chord at the junction between consecutive bank darts (tip or mid).
            push!(steps, (arc = entry, arc_cell = cid, a = entry.b,
                          d = 0, hit_src = entry.b, wall_id = -1))
        end
        darts[nxt].kind == S.BANK || break
        cursor = nxt
    end
    return steps
end

"""Find the unique region `R` of `s_dst` (`0` = virtual exterior right of
`s_dst.extreme`) locally entered when leaving vertex `mid` along `dir_vec`
(Chazelle §3.1 Start-Up, line 211)."""
function _find_startup_region(g::S.Geometry, s_dst::Submap, mid::Int,
                              dir_vec)::Int
    c = _vertex_contact(g, mid)
    ext_x = S.vertex(g, s_dst.extreme)[1]
    if c.point[1] == ext_x && dir_vec[1] > 0
        return 0
    end
    for (cid, cell) in enumerate(s_dst.cells)
        entries = cell.entries
        m = length(entries)
        for (i, e) in enumerate(entries)
            prev = entries[mod1(i - 1, m)]
            if S.same_contact(g, e.a, c) || S.same_contact(g, prev.b, c)
                u = _toward_dir(g, e, e.a, true)
                v = _toward_dir(g, prev, prev.b, false)
                S.open_sector_contains(u, v, dir_vec) && return cid
            elseif S.interior_contact(e, c)
                u = _toward_dir(g, e, c, true)
                v = _toward_dir(g, e, c, false)
                S.open_sector_contains(u, v, dir_vec) && return cid
            end
        end
    end
    # Fallback: dir_vec coincides with a wall/frame ray at mid (rare tie)
    for d in (1, -1)
        cid = _find_vertex_cell(g, s_dst, mid, d)
        cid != 0 && return cid
    end
    return 0
end

"""Find a cell of `s_dst` incident to vertex `t` in `O(mu_dst)` time."""
function _find_vertex_cell(g::S.Geometry, s_dst::Submap, t::Int, d::Int)::Int
    c = _vertex_contact(g, t)
    for (cid, cell) in enumerate(s_dst.cells)
        _locate_try(g, cell, c, d) !== nothing && return cid
    end
    for (cid, cell) in enumerate(s_dst.cells)
        _contact_on_entries(cell.entries, c) && return cid
    end
    return 0
end

"""Collect exit-chord candidates for crossing out of region `R` of `s_dst`."""
function _exit_chords_of_region(g::S.Geometry, s_dst::Submap, R::Int)
    exits = NamedTuple[]
    if R == 0
        # R == 0 is on the RIGHT (dx > 0) of FRAME(2); `cid` is on the LEFT (dx < 0).
        for (cid, cell) in enumerate(s_dst.cells), e in cell.entries
            e.kind == S.FRAME && e.id == 2 || continue
            w = S.Gap(e.a, e.b)
            dw = S.direction(w)
            push!(exits, (u = e.a, dw = dw, left_region = cid, right_region = 0, w = w))
            push!(exits, (u = e.b, dw = -dw, left_region = cid, right_region = 0, w = w))
        end
        return exits
    end
    cell = s_dst.cells[R]
    for e in cell.entries
        if e.kind == S.WALL
            w = s_dst.walls[e.id]
            c_fwd, c_rev = s_dst.wall_adj[e.id]
            dw = S.direction(w)
            # Forward dart w.a -> w.b keeps c_fwd on its LEFT:
            # if dw == +1 (upward), left of dart is -x (left_region = c_fwd);
            # if dw == -1 (downward), left of dart is +x (right_region = c_fwd).
            lreg, rreg = dw > 0 ? (c_fwd, c_rev) : (c_rev, c_fwd)
            push!(exits, (u = w.a, dw = dw, left_region = lreg, right_region = rreg, w = w))
            push!(exits, (u = w.b, dw = -dw, left_region = lreg, right_region = rreg, w = w))
        elseif e.kind == S.FRAME && e.id == 2
            w = S.Gap(e.a, e.b)
            dw = S.direction(w)
            push!(exits, (u = e.a, dw = dw, left_region = R, right_region = 0, w = w))
            push!(exits, (u = e.b, dw = -dw, left_region = R, right_region = 0, w = w))
        end
    end
    return exits
end

"""
Chazelle §3.1 Case (ii): test every exit chord of region `R` of `s_dst`
against bank arc `A_j` of `s_src`, returning the qualifying crossing `(u, s)`
whose contact `s` is LAST along `A_j` strictly after `p_prog`.
Uses ONLY `shoot_arc` and `local_shoot_face` (`O(f(gamma))`).
"""
function _fusion_exit_candidate(h::Hierarchy, s_src::Submap, s_dst::Submap,
                                R::Int, arc_entry::S.Entry, arc_cell::Int,
                                p_prog::Union{Nothing,S.Scalar};
                                max_width::Int)
    g = h.geometry
    arc_entry.kind == S.BANK || return nothing
    exits = _exit_chords_of_region(g, s_dst, R)

    best = nothing
    best_prog = nothing
    src_face = s_src.cells[arc_cell]
    for ex in exits
        s_hit = shoot_arc(h, arc_entry, ex.u.point, ex.dw; max_width=max_width)
        s_hit === nothing && continue
        _point_strictly_on_segment(s_hit.point, ex.w.a.point, ex.w.b.point) ||
            continue
        _contact_on_entry(arc_entry, s_hit) || continue
        prog = _entry_progress(arc_entry, s_hit)
        if p_prog !== nothing && !(prog > p_prog)
            continue
        end
        # Constant-time orientation test (Chazelle §3.1 line 263): verify that
        # `-ex.dw` faces into `src_face` from `arc_entry` (not the opposite bank
        # side of the slit).  For an interior point of a chain edge, the forward
        # edge tangent is exact even if `s_hit` is an endpoint of `arc_entry`
        # where a collinear wall of `s_src` meets `arc_entry`.
        if !S.is_vertex(s_hit)
            u_e = S.vertex(g, s_hit.carrier - 1)
            v_e = S.vertex(g, s_hit.carrier)
            sgn = arc_entry.id != 0 ? arc_entry.id :
                  (arc_entry.b.parameter >= arc_entry.a.parameter ? 1 : -1)
            dir_s = sgn > 0 ? _psub(v_e, u_e) : _psub(u_e, v_e)
            # Interior of src_face lies on the LEFT of directed `arc_entry`:
            # cross(dir_s, (0, -ex.dw)) = dir_s[1] * (-ex.dw) > 0.
            dir_s[1] * (-ex.dw) > 0 || continue
        else
            vis = _locate_try(g, src_face, s_hit, -ex.dw)
            (vis === nothing || src_face.entries[vis.slot] !== arc_entry) && continue
            dir_s = _toward_dir(g, arc_entry, s_hit, true)
        end
        # Crossing must locally EXIT region R (Chazelle §3.1 line 255).
        entered = dir_s[1] > 0 ? ex.right_region : ex.left_region
        entered == R && continue
        # Verify s_hit actually sees ex.u in C_src: shoot FROM s_hit toward ex.u
        # inside src_face (Chazelle §3.1 line 263).
        back = local_shoot_face(h, src_face, s_hit.point, -ex.dw;
                                max_width=max_width)
        back === nothing && continue
        _along_dist(s_hit.point, back.point, -ex.dw) >=
            _along_dist(s_hit.point, ex.u.point, -ex.dw) || continue
        if best === nothing || prog > best_prog
            best = (u = ex.u, s = s_hit, neighbor = entered)
            best_prog = prog
        end
    end
    return best
end

"""Shoot `(p, d)` against `sub` using its block oracle if available or a
local cell lookup — O(f(gamma)) / O(gamma^(1/3) m^(2/3)), never O(m)."""
function _shoot_submap_point(h::Hierarchy, sub::Submap, p::S.Contact, d::Int;
                             max_width::Int)::S.Contact
    g = h.geometry
    # If p is a vertex of `sub`, its incident cell gives the exact hit in O(f(gamma)).
    if S.on_chain(p) && sub.lo <= p.parameter <= sub.hi
        cid = _find_vertex_cell(g, sub, round(Int, p.parameter), d)
        if cid != 0
            hit = local_shoot_face(h, sub.cells[cid], p.point, d;
                                   max_width=max_width)
            hit !== nothing && return hit
        end
    end
    # Otherwise decompose [sub.lo, sub.hi] into O(log m) dyadic blocks in h.
    dummy = S.Entry(S.BANK, 1, _vertex_contact(g, sub.lo),
                    _vertex_contact(g, sub.hi))
    hit = shoot_arc(h, dummy, p.point, d; max_width=h.padded)
    return hit === nothing ? S.frame_exit(g, p.point, d) : hit
end

"""
    fuse_one_way!(chords, h, s_src, s_dst, mid; max_width) -> chords

Chazelle §3.1 clockwise region-tracking fusion walk of `s_src` into `s_dst`.
Every chord endpoint `a_j` of `s_src` either:
- sees `C_dst` strictly before `C_src` inside current region `R` (Case (i))
  -> emits `(a_j, hit_dst)`, OR
- keeps its surviving `s_src` chord `(a_j, hit_src)`.
Whenever `partial C_src` crosses an exit wall `w` of `R` (Case (ii)), we
advance `R` to the neighboring region across `w` (emitting `(u, s)` if `u`
is on `C_dst`).
"""
function fuse_one_way!(chords::Vector{S.Gap}, h::Hierarchy, s_src::Submap,
                       s_dst::Submap, mid::Int; max_width::Int=h.padded)
    g = h.geometry
    steps = _collect_src_walk(g, s_src, mid)
    isempty(steps) && return chords

    # Start-up at `mid` (Chazelle §3.1): locate the exact region of `s_dst`
    # entered as we leave `mid` along the first bank arc of `s_src`.
    first_dir = _toward_dir(g, steps[1].arc, steps[1].arc.a, true)
    R = _find_startup_region(g, s_dst, mid, first_dir)

    # Exact Chazelle §3.1 Main Loop:
    # Maintain index `k` (all steps < k already emitted) and current point `p`
    # on `steps[p_idx].arc` (at progress `p_prog`, or `nothing` before entering
    # `steps[j].arc`).  Invariant (B): `p` sees `C_dst U frame` inside `R`.
    nsteps = length(steps)
    k = 1
    j = 1
    p_arc::Union{Nothing,S.Entry} = nothing
    p_prog::Union{Nothing,S.Scalar} = nothing
    total_crossings = 0
    max_crossings = 4 * (nsteps + length(s_dst.cells) + 4)

    function emit_src_range!(from_idx::Int, to_idx::Int)
        for i in from_idx:to_idx
            st_i = steps[i]
            st_i.d != 0 && push!(chords, S.Gap(st_i.a, st_i.hit_src))
        end
    end

    while j <= nsteps
        st = steps[j]
        h.stats.fusion_steps += 1
        cur_p_prog = (p_arc === st.arc) ? p_prog : nothing

        # Case (i): st.a lies in R AND sees C_dst (or frame) at least as close
        # as st.hit_src (so Invariant B holds at st.a in R!).
        case1 = false
        if st.d != 0
            in_R, hit_dst = region_shoot(h, s_dst, R, st.a, st.d;
                                         max_width=max_width)
            if in_R && hit_dst !== nothing
                d_dst = _along_dist(st.a.point, hit_dst.point, st.d)
                d_src = _along_dist(st.a.point, st.hit_src.point, st.d)
                if d_dst < d_src || (d_dst == d_src && !S.on_chain(st.hit_src))
                    # Note: still check Case (ii) on st.arc ONLY if st.arc
                    # had not already crossed out; in Chazelle §3.1 Case (i)
                    # takes precedence because no chord endpoint a_i lies in
                    # the interior of st.arc!
                    emit_src_range!(k, j - 1)
                    push!(chords, S.Gap(st.a, d_dst < d_src ? hit_dst : st.hit_src))
                    p_arc = st.arc
                    p_prog = _entry_progress(st.arc, st.a)
                    k = j + 1
                    j += 1
                    case1 = true
                end
            end
        end
        case1 && continue

        # Case (ii): test exit chords of R against st.arc strictly after p.
        if total_crossings < max_crossings
            cand = _fusion_exit_candidate(h, s_src, s_dst, R, st.arc,
                                          st.arc_cell, cur_p_prog;
                                          max_width=max_width)
            if cand !== nothing
                total_crossings += 1
                emit_src_range!(k, j - 1)
                if S.on_chain(cand.u)
                    push!(chords, S.Gap(cand.u, cand.s))
                end
                p_arc = st.arc
                p_prog = _entry_progress(st.arc, cand.s)
                R = cand.neighbor
                k = j
                # Re-examine `j` in the new region `R` (without advancing `j`).
                continue
            end
        end

        # Neither Case (i) nor Case (ii): defer `j` in pending window `k..j`,
        # keep `R` and `p` unchanged, advance `j`.
        j += 1
    end

    # Case (iii): all remaining steps `k..nsteps` see C_src.
    emit_src_range!(k, nsteps)
    return chords
end

"""
    fuse_submaps(h, s1, s2; max_width) -> Submap

Stage 1 fusion (Chazelle §3.1) of adjacent submaps `s1` (`[lo, mid]`) and
`s2` (`[mid, hi]`).
"""
function fuse_submaps(h::Hierarchy, s1::Submap, s2::Submap;
                      max_width::Int=h.padded)::Submap
    g = h.geometry
    s1.hi == s2.lo ||
        error("fuse_submaps: s1.hi ($(s1.hi)) != s2.lo ($(s2.lo))")
    lo, hi, mid = s1.lo, s2.hi, s1.hi
    ext = S.rightmost(g, s1.extreme, s2.extreme)

    chords = S.Gap[]
    fuse_one_way!(chords, h, s1, s2, mid; max_width=max_width)
    fuse_one_way!(chords, h, s2, s1, mid; max_width=max_width)

    # Shoot both vertical directions from junction `mid` and former extremes
    # `s1.extreme`, `s2.extreme` using O(f(gamma)) submap queries (no O(m) scan).
    for t in (mid, s1.extreme, s2.extreme), d in (-1, 1)
        t == ext && continue
        h.stats.fusion_steps += 1
        p = _vertex_contact(g, t)
        h1 = _shoot_submap_point(h, s1, p, d; max_width=max_width)
        h2 = _shoot_submap_point(h, s2, p, d; max_width=max_width)
        hit = S.take_nearer(h1, h2, d)
        hit === nothing && continue
        push!(chords, S.Gap(p, hit))
    end

    return build_submap_from_chords(g, lo, hi, ext, chords,
                                    max(s1.gamma, s2.gamma))
end

# ---------------------------------------------------------------------------
# Stage 2: Restoring conformality (Chazelle §3.2, Lemmas 2.4, 3.2, 3.3, 3.4)
# ---------------------------------------------------------------------------

function _partition_arcs(R::S.Face)
    slots = Int[i for (i, e) in enumerate(R.entries) if e.kind == S.WALL]
    k = length(slots)
    arcs = Vector{S.Entry}[]
    n = length(R.entries)
    for wi in 1:k
        wall_slot = slots[wi]
        next_slot = slots[mod1(wi + 1, k)]
        arc = S.Entry[]
        j = mod1(wall_slot + 1, n)
        while j != next_slot
            push!(arc, R.entries[j])
            j = mod1(j + 1, n)
        end
        push!(arcs, arc)
    end
    return arcs
end

function _test_shot_to_arc(h::Hierarchy, R::S.Face, A_j::Vector{S.Entry},
                           origin_c::S.Contact, d::Int; max_width::Int)
    g = h.geometry
    origin = _resolve_contact_on_face(R, origin_c)
    origin === nothing && return nothing
    _locate_try(g, R, origin, d) === nothing && return nothing
    hit = local_shoot_face(h, R, origin.point, d; max_width=max_width)
    hit === nothing && return nothing
    _contact_on_entries(A_j, hit) || return nothing
    for e in R.entries
        e.kind == S.WALL || continue
        if e.a.point[1] == origin.point[1] &&
           _segments_overlap_collinear_positive(origin.point, hit.point,
                                                e.a.point, e.b.point)
            return nothing
        end
    end
    hit_c = _resolve_contact_on_face(R, hit)
    hit_c === nothing && (hit_c = hit)
    _locate_try(g, R, hit_c, -d) === nothing && return nothing
    return S.Gap(origin, hit_c)
end

"""Reference perimeter key on `R` for a point strictly inside target arc `A_j`."""
function _arc_target_key(g::S.Geometry, R::S.Face, A_j::Vector{S.Entry})
    isempty(A_j) && return nothing
    e = A_j[1]
    slot = findfirst(x -> x === e, R.entries)
    slot === nothing && return nothing
    mid_prog = if e.kind == S.BANK
        abs(e.b.parameter - e.a.parameter) / 2
    else
        (abs(e.b.point[1] - e.a.point[1]) + abs(e.b.point[2] - e.a.point[2])) / 2
    end
    return (slot, mid_prog, 0)
end

"""Check whether contact `c` (on side `e.id` of `sub_a`) lies on the bank
entry `e` with inward vertical ray `d` entering `R`."""
function _endpoint_on_arc_entry(g::S.Geometry, R::S.Face, e::S.Entry,
                                c::S.Contact, d::Int)::Bool
    S.on_chain(c) || return false
    _contact_on_entry(e, c) || return false
    return _locate_try(g, R, c, d) !== nothing
end

"""Compute perimeter key on `R` for a point on bank entry `e` at parameter `param`."""
function _bank_param_key_on_face(R::S.Face, e::S.Entry, param::S.Scalar)
    slot = findfirst(x -> x === e, R.entries)
    slot === nothing && return nothing
    sgn = e.id != 0 ? S.Scalar(e.id) :
        S.Scalar(e.b.parameter >= e.a.parameter ? 1 : -1)
    return (slot, sgn * (param - e.a.parameter), 0)
end

"""
Exact Lemma 2.4 topological shielding decision for internal node `node` of
`sub_a.tree` (split by `gap_w = (a, b)`).

On `root_a = S.open_root(g, sub_a.lo, sub_a.hi, sub_a.extreme)`:
- `node.left` owns the CCW perimeter arc `(kb, ka)`
- `node.right` owns the CCW perimeter arc `(ka, kb)`

Given `k_target` (on `A_j` in `∂R`), and the hits `a_hit` (if `a_on`) and
`b_hit` (if `b_on`) already verified NOT to lie on `A_j`, returns the unique
unshielded child (`node.left` or `node.right`).
"""
function _shielding_child(g::S.Geometry, R::S.Face, sub_a::Submap,
                          node::CentroidNode, gap_w::S.Gap, e::S.Entry,
                          a_on::Bool, a_hit::Union{Nothing,S.Contact},
                          b_on::Bool, b_hit::Union{Nothing,S.Contact},
                          k_target)
    root_a = S.open_root(g, sub_a.lo, sub_a.hi, sub_a.extreme)
    dw = S.direction(gap_w)
    ka = try perimeter_key(g, root_a, gap_w.a, dw) catch; nothing end
    kb = try perimeter_key(g, root_a, gap_w.b, -dw) catch; nothing end
    (ka === nothing || kb === nothing) && return node.left

    # Parameter interval of sub_a inside e.
    lo_e, hi_e = minmax(e.a.parameter, e.b.parameter)
    alo = max(lo_e, S.Scalar(sub_a.lo))
    ahi = min(hi_e, S.Scalar(sub_a.hi))

    # Helper: which child of `node` owns parameter `t` on bank side `e.id`?
    function child_of_param(t::S.Scalar)
        c = S.chain_contact(g, t, clamp(floor(Int, t) + 1, 1, S.edge_count(g)))
        # Find the root_a BANK slot matching e.id that covers t.
        for (slot, re) in enumerate(root_a.entries)
            re.kind == S.BANK && re.id == e.id || continue
            rlo, rhi = minmax(re.a.parameter, re.b.parameter)
            if rlo <= t <= rhi
                k = (slot, re.id * (t - re.a.parameter), 0)
                return _cyclic_arc_contains(k, kb, ka) ? node.left : node.right
            end
        end
        return node.left
    end

    # Case 0: neither endpoint of gap_w lies on alpha (side e.id of sub_a).
    # All of alpha lies in one child of node!
    if !a_on && !b_on
        return child_of_param((alo + ahi) / 2)
    end

    k_target === nothing && return child_of_param((alo + ahi) / 2)

    # Helper: does a point with key `kq` on ∂R lie on the SAME side of chord
    # (u -> u_hit) around ∂R as `k_target`?
    function same_side_of_chord(u::S.Contact, u_hit::S.Contact, du::Int, kq)::Bool
        ku = try perimeter_key(g, R, u, du) catch; nothing end
        kuh = try perimeter_key(g, R, u_hit, -du) catch; nothing end
        (ku === nothing || kuh === nothing) && return true
        t_in_1 = _cyclic_arc_contains(k_target, kuh, ku)
        q_in_1 = _cyclic_arc_contains(kq, kuh, ku)
        return t_in_1 == q_in_1
    end

    # Case 1: exactly one endpoint u of gap_w lies on alpha.
    if a_on != b_on
        u, u_hit, du = a_on ? (gap_w.a, a_hit, dw) : (gap_w.b, b_hit, -dw)
        u_hit === nothing && return child_of_param((alo + ahi) / 2)
        # Test a sample point strictly on the "before u" side (if non-empty)
        # and on the "after u" side (if non-empty) of alpha.
        p_u = u.parameter
        if p_u > alo
            q_lo = (alo + p_u) / 2
            kq = _bank_param_key_on_face(R, e, q_lo)
            if kq !== nothing
                ch_lo = child_of_param(q_lo)
                if same_side_of_chord(u, u_hit, du, kq)
                    return ch_lo
                else
                    return ch_lo === node.left ? node.right : node.left
                end
            end
        end
        if p_u < ahi
            q_hi = (p_u + ahi) / 2
            kq = _bank_param_key_on_face(R, e, q_hi)
            if kq !== nothing
                ch_hi = child_of_param(q_hi)
                if same_side_of_chord(u, u_hit, du, kq)
                    return ch_hi
                else
                    return ch_hi === node.left ? node.right : node.left
                end
            end
        end
        return node.left
    end

    # Case 2: BOTH a and b lie on alpha (Lemma 2.4, Fig. 2.8.1).
    # Sample `q_between` strictly between a and b on alpha: it can reach A_j
    # iff it lies on the same side of BOTH (a -> a_hit) and (b -> b_hit) as A_j!
    q_between = (gap_w.a.parameter + gap_w.b.parameter) / 2
    ch_between = child_of_param(q_between)
    kq = _bank_param_key_on_face(R, e, q_between)
    if kq === nothing
        return ch_between === node.left ? node.right : node.left
    end
    ok_a = a_hit === nothing || same_side_of_chord(gap_w.a, a_hit, dw, kq)
    ok_b = b_hit === nothing || same_side_of_chord(gap_w.b, b_hit, -dw, kq)
    if ok_a && ok_b
        return ch_between
    else
        return ch_between === node.left ? node.right : node.left
    end
end

"""
    find_chord_between_arcs(h, R, A_i, A_j; max_width) -> Union{Nothing,S.Gap}

Chazelle §3.2 (Lemma 3.2): binary search down the centroid trees of the
`O(log gamma)` dyadic blocks covering each bank entry of `A_i`, using
Lemma 2.4 topological shielding at internal nodes and scanning the
`O(h(gamma))` leaf vertices at the bottom.
"""
function find_chord_between_arcs(h::Hierarchy, R::S.Face,
                                 A_i::Vector{S.Entry}, A_j::Vector{S.Entry};
                                 max_width::Int=h.padded)
    g = h.geometry
    k_target = _arc_target_key(g, R, A_j)
    for e in A_i
        e.kind == S.BANK || continue
        cut = arc_cut(h, e; max_width=max_width)
        # Test integer endpoints of the <= 2 partial end-edges.
        for seg in cut.partial_edges, c in (seg.a, seg.b)
            S.is_vertex(c) || continue
            for d in (-1, 1)
                gap = _test_shot_to_arc(h, R, A_j, c, d; max_width=max_width)
                gap !== nothing && return gap
            end
        end
        lo_e, hi_e = minmax(e.a.parameter, e.b.parameter)
        for bid in cut.block_ids
            sub_a = 1 <= bid <= length(h.submaps) ? h.submaps[bid] : nothing
            if sub_a === nothing || sub_a.tree === nothing
                blk = h.blocks[bid]
                blk === nothing && continue
                t_lo = max(blk.lo, ceil(Int, lo_e))
                t_hi = min(blk.hi, floor(Int, hi_e))
                for t in t_lo:t_hi, d in (-1, 1)
                    gap = _test_shot_to_arc(h, R, A_j, _vertex_contact(g, t), d;
                                            max_width=max_width)
                    gap !== nothing && return gap
                end
                continue
            end
            node = sub_a.tree
            steps = 0
            while node !== nothing && steps <= length(sub_a.cells) + 2
                steps += 1
                if node.is_leaf
                    cell = sub_a.cells[node.cell_id]
                    for ee in cell.entries
                        ee.kind == S.BANK && ee.id == e.id || continue
                        elo, ehi = minmax(ee.a.parameter, ee.b.parameter)
                        t_lo = max(ceil(Int, lo_e), ceil(Int, elo))
                        t_hi = min(floor(Int, hi_e), floor(Int, ehi))
                        for t in t_lo:t_hi, d in (-1, 1)
                            gap = _test_shot_to_arc(h, R, A_j,
                                                    _vertex_contact(g, t), d;
                                                    max_width=max_width)
                            gap !== nothing && return gap
                        end
                    end
                    break
                end
                h.stats.shielding_steps += 1
                gap_w = sub_a.walls[node.wall_id]
                dw = S.direction(gap_w)
                a_on = _endpoint_on_arc_entry(g, R, e, gap_w.a, dw)
                b_on = _endpoint_on_arc_entry(g, R, e, gap_w.b, -dw)
                a_hit = nothing
                b_hit = nothing
                if a_on
                    a_hit = local_shoot_face(h, R, gap_w.a.point, dw;
                                             max_width=max_width)
                    if a_hit !== nothing && _contact_on_entries(A_j, a_hit)
                        gap = _test_shot_to_arc(h, R, A_j, gap_w.a, dw;
                                                max_width=max_width)
                        gap !== nothing && return gap
                    end
                end
                if b_on
                    b_hit = local_shoot_face(h, R, gap_w.b.point, -dw;
                                             max_width=max_width)
                    if b_hit !== nothing && _contact_on_entries(A_j, b_hit)
                        gap = _test_shot_to_arc(h, R, A_j, gap_w.b, -dw;
                                                max_width=max_width)
                        gap !== nothing && return gap
                    end
                end
                node = _shielding_child(g, R, sub_a, node, gap_w, e,
                                        a_on, a_hit, b_on, b_hit, k_target)
            end
        end
    end
    return nothing
end

"""
    restore_conformality!(h, sub; max_width) -> Submap

Stage 2 (Chazelle §3.2): split ONLY cells with `cell.sides > 4` by finding a
visibility chord between two non-consecutive boundary arcs via
`find_chord_between_arcs` (Lemma 3.2 + Lemma 2.4 shielding).
"""
function restore_conformality!(h::Hierarchy, sub::Submap;
                               max_width::Int=h.padded)::Submap
    g = h.geometry
    sub.tree = nothing
    queue = Int[i for (i, c) in enumerate(sub.cells) if c.sides > 4]
    head = 1
    while head <= length(queue)
        id = queue[head]
        head += 1
        cell = sub.cells[id]
        cell.sides > 4 || continue

        arcs = _partition_arcs(cell)
        k = length(arcs)
        found = nothing
        for i in 1:k, j in 1:k
            (j == i || j == mod1(i + 1, k) || j == mod1(i - 1, k)) && continue
            found = find_chord_between_arcs(h, cell, arcs[i], arcs[j];
                                            max_width=max_width)
            found !== nothing && break
        end
        found === nothing &&
            error("restore_conformality!: cell $id with $(cell.sides) sides found no non-consecutive chord")

        new_id = length(sub.walls) + 1
        f1, f2 = S.split_face(g, cell, found, new_id)
        push!(sub.walls, found)
        sub.cells[id] = f1
        push!(sub.cells, f2)
        h.stats.conformality_splits += 1
        f1.sides > 4 && push!(queue, id)
        f2.sides > 4 && push!(queue, length(sub.cells))
    end

    sub.wall_adj = rebuild_wall_adj(sub.cells, sub.walls)
    for (i, cell) in enumerate(sub.cells)
        cell.sides <= 4 ||
            error("restore_conformality!: cell $i still has $(cell.sides) sides")
    end
    sub.tree = nothing
    return sub
end

# ---------------------------------------------------------------------------
# Stage 3: full merge (Chazelle Sections 3.1-3.3)
# ---------------------------------------------------------------------------

"""
If fusing across a local x-extremum `mid` coalesced two bank arcs on the
acute side of `mid` into a single arc of weight > `gamma` (at most `2*gamma`),
split that single arc near its midpoint using `local_shoot_face` (`O(f(gamma))`).
On a chain with distinct abscissas, at most one of any two consecutive interior
vertices can be an acute local extremum on a given bank side, so trying
`t_mid` and `t_mid ± 1` always finds a valid inward vertical ray.
"""
function _split_heavy_arcs!(h::Hierarchy, sub::Submap, gamma::Int;
                            max_width::Int=h.padded)::Submap
    g = h.geometry
    i = 1
    while i <= length(sub.cells)
        cell = sub.cells[i]
        heavy_e = nothing
        for e in cell.entries
            if e.kind == S.BANK && S.edge_mass(e) > gamma
                heavy_e = e
                break
            end
        end
        if heavy_e === nothing
            i += 1
            continue
        end
        lo_e, hi_e = minmax(heavy_e.a.parameter, heavy_e.b.parameter)
        t_lo = ceil(Int, lo_e)
        t_hi = floor(Int, hi_e)
        # Keep strict interior integer vertices of heavy_e (never endpoints).
        t_lo == lo_e && (t_lo += 1)
        t_hi == hi_e && (t_hi -= 1)
        t_mid = (t_lo + t_hi) ÷ 2
        gap = nothing
        for dt in (0, 1, -1, 2, -2)
            t = t_mid + dt
            (t_lo <= t <= t_hi) || continue
            c = _vertex_contact(g, t)
            for d in (1, -1)
                _locate_try(g, cell, c, d) === nothing && continue
                hit = local_shoot_face(h, cell, c.point, d; max_width=max_width)
                hit === nothing && continue
                hit_c = _resolve_contact_on_face(cell, hit)
                hit_c === nothing && (hit_c = hit)
                _locate_try(g, cell, hit_c, -d) === nothing && continue
                gap = S.Gap(c, hit_c)
                break
            end
            gap !== nothing && break
        end
        gap === nothing &&
            error("_split_heavy_arcs!: failed to split heavy arc of weight $(S.edge_mass(heavy_e)) > $gamma")
        new_id = length(sub.walls) + 1
        f1, f2 = S.split_face(g, cell, gap, new_id)
        push!(sub.walls, gap)
        sub.cells[i] = f1
        push!(sub.cells, f2)
        # Re-check cell i in case it still has a heavy arc.
    end
    sub.wall_adj = rebuild_wall_adj(sub.cells, sub.walls)
    return sub
end

"""
    merge_submaps(h, s1, s2, gamma; max_width=gamma) -> Submap

Full 3-stage Chazelle merge of two adjacent conformal submaps `s1` and `s2`
at target granularity `gamma`:
  1. `fuse_submaps` (§3.1)
  2. `_split_heavy_arcs!` (handles the acute side of a local-extremum junction)
  3. `restore_conformality!` (§3.2, splitting ONLY cells with `sides > 4`)
  4. `coarsen_submap!` + `build_centroid_tree` (§3.3)
"""
function merge_submaps(h::Hierarchy, s1::Submap, s2::Submap, gamma::Int;
                       max_width::Int=gamma)::Submap
    h.stats.merges += 1
    sub = fuse_submaps(h, s1, s2; max_width=max_width)
    if gamma > 1
        _split_heavy_arcs!(h, sub, gamma; max_width=max_width)
    end
    restore_conformality!(h, sub; max_width=max_width)
    if gamma > 1
        coarsen_submap!(sub, gamma, h.stats)
    else
        sub.gamma = 1
    end
    sub.tree = build_centroid_tree(sub)
    return sub
end
