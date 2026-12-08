module HardPolygons
# Large simple polygons that are hard to triangulate, in general position:
# integer coordinates below 2^25, distinct abscissae, no three collinear
# (with overwhelming probability, from random jitter; consecutive triples are
# checked exactly), counterclockwise, and neither x- nor y-monotone.
# Each family takes a target size n and returns about n vertices.

using Random
import DataStructures as DS

const SCALE = 2^24   # coordinates < 2^25: Float64 orientation tests are exact

# Map float points into [0, SCALE]^2, rotate slightly, add integer jitter of
# up to `jitter` units, and make abscissae distinct.
function integerize(pts, rng; jitter=8)
    xs = first.(pts); ys = last.(pts)
    lo = min(minimum(xs), minimum(ys)); hi = max(maximum(xs), maximum(ys))
    θ = 0.0137
    c, s = cos(θ), sin(θ)
    out = Tuple{Int,Int}[]
    for (x, y) in pts
        u, v = (x-lo)/(hi-lo), (y-lo)/(hi-lo)
        u, v = c*u - s*v, s*u + c*v
        push!(out, (round(Int, u*SCALE*0.9 + SCALE*0.05) + rand(rng, -jitter:jitter),
                    round(Int, v*SCALE*0.9 + SCALE*0.05) + rand(rng, -jitter:jitter)))
    end
    finish!(out)
end

# Make abscissae distinct, repair consecutive collinear triples by unit moves,
# and orient counterclockwise.
function finish!(out)
    seen = Set{Int}()
    for i in eachindex(out)
        x, y = out[i]
        while x in seen; x += 1; end
        push!(seen, x); out[i] = (x, y)
    end
    n = length(out)
    for i in 1:n
        while orient(out[mod1(i-1,n)], out[i], out[mod1(i+1,n)]) == 0
            out[i] = (out[i][1], out[i][2] + 1)
        end
    end
    area2(out) < 0 && reverse!(out)
    out
end

area2(p) = sum(widemul(p[i][1], p[mod1(i+1,length(p))][2]) -
               widemul(p[i][2], p[mod1(i+1,length(p))][1]) for i in eachindex(p))

# Noisy star: integer points sorted exactly by angle about the origin, with
# radii varying over two orders of magnitude (deep, narrow spikes).
function star(n, rng)
    pts = Tuple{Int,Int}[]
    seen = Set{Tuple{Int,Int}}(); xs = Set{Int}()
    while length(pts) < n
        r = SCALE/4 * exp(-4.6rand(rng)); t = 2pi*rand(rng)
        q = (round(Int, r*cos(t)), round(Int, r*sin(t)))
        q == (0, 0) && continue
        g = gcd(q...)   # one point per direction from the origin
        d = (q[1] ÷ g, q[2] ÷ g)
        (d in seen || q[1] in xs) && continue   # distinct directions and abscissae
        push!(seen, d); push!(xs, q[1]); push!(pts, q)
    end
    half(q) = q[2] > 0 || (q[2] == 0 && q[1] > 0)
    sort!(pts, lt = (a, b) -> half(a) != half(b) ? half(a) : orient((0,0), a, b) > 0)
    # Drop (rather than move) vertices of consecutive collinear triples, so the
    # exact angular order, and hence simplicity, is preserved.
    changed = true
    while changed
        changed = false
        keep = trues(length(pts))
        for i in eachindex(pts)
            a, b = pts[mod1(i-1,length(pts))], pts[mod1(i+1,length(pts))]
            keep[mod1(i-1,length(pts))] || continue
            orient(a, pts[i], b) == 0 && (keep[i] = false; changed = true)
        end
        pts = pts[keep]
    end
    [(x + SCALE÷2, y + SCALE÷2) for (x, y) in pts]
end

# Thick double spiral: out along one arm, back along the other; many turns.
function spiral(n, rng)
    turns = max(3, round(Int, sqrt(n)/4))
    m = n ÷ 2
    outer = Tuple{Float64,Float64}[]; inner = Tuple{Float64,Float64}[]
    for k in 0:m-1
        t = 2π*turns*k/(m-1)
        r = 1 + t
        push!(outer, (r*cos(t), r*sin(t)))
        ri = r + 2π*0.5
        push!(inner, (ri*cos(t), ri*sin(t)))
    end
    integerize(vcat(outer, reverse(inner)), rng)
end

# Comb: leaning teeth of random heights, alternately up and down (Theta(n)
# cusps; the lean makes it monotone in neither direction).
function comb(n, rng)
    teeth = max(2, n ÷ 4)
    top = Tuple{Float64,Float64}[]; bottom = Tuple{Float64,Float64}[]
    for k in 0:teeth-1
        h = teeth * (0.2 + 0.8rand(rng))   # tall, narrow teeth: the comb is about square
        x = 4.0k
        if isodd(k)
            append!(top, [(x, 1.0), (x-1.5, 1+h), (x-0.5, 1+h*0.97), (x+3, 1.0)])
        else
            append!(bottom, [(x, -1.0), (x-1.5, -1-h), (x-0.5, -1-h*0.97), (x+3, -1.0)])
        end
    end
    w = 4.0teeth
    pts = vcat([(-1.0, -1.0)], bottom, [(w, -1.0), (w, 1.0)], reverse(top), [(-1.0, 1.0)])
    integerize(pts, rng; jitter=1)
end

# Koch snowflake with a random bend per segment, about n vertices.
function koch(n, rng)
    pts = [(0.0, 0.0), (1.0, 0.0), (0.5, -sqrt(3)/2)]
    while 4length(pts) <= 2n   # nearest size on a log scale
        nxt = Tuple{Float64,Float64}[]
        for i in eachindex(pts)
            (ax, ay), (bx, by) = pts[i], pts[mod1(i+1,length(pts))]
            dx, dy = (bx-ax)/3, (by-ay)/3
            h = (0.8 + 0.4rand(rng)) * sqrt(3)/2
            px, py = ax+dx, ay+dy
            qx, qy = ax+2dx, ay+2dy
            tip = (px + dx/2 - h*dy, py + dy/2 + h*dx)
            append!(nxt, [(ax, ay), (px, py), tip, (qx, qy)])
        end
        pts = nxt
    end
    integerize(pts, rng; jitter=2)
end

# Corridor around a Hilbert curve: a space-filling, deeply nested polygon.
function hilbert(n, rng)
    order = 1
    while 1.6*4^(order+1) <= 2n; order += 1; end   # about 1.6*4^order vertices
    cells = [hilbert_point(order, d) for d in 0:4^order-1]
    turns = [1; [i for i in 2:length(cells)-1 if turn(cells, i)]; length(cells)]
    path = [Float64.(cells[i]) for i in turns]
    w = 0.3
    left = Tuple{Float64,Float64}[]; right = Tuple{Float64,Float64}[]
    for i in eachindex(path)
        a = i == 1 ? path[1] .- (path[2] .- path[1]) : path[i-1]
        b = i == length(path) ? path[end] .+ (path[end] .- path[end-1]) : path[i+1]
        n1 = normal(path[i] .- a); n2 = normal(b .- path[i])
        miter = n1 .+ n2
        k = w / (miter[1]*n1[1] + miter[2]*n1[2])
        push!(left, Tuple(path[i] .+ k .* miter)); push!(right, Tuple(path[i] .- k .* miter))
    end
    integerize(vcat(left, reverse(right)), rng; jitter=4)
end

normal(v) = (-v[2], v[1]) ./ hypot(v...)
turn(c, i) = (c[i] .- c[i-1]) != (c[i+1] .- c[i])

function hilbert_point(order, d)
    x = y = 0; t = d; s = 1
    while s < 2^order
        rx = 1 & (t ÷ 2); ry = 1 & (t ⊻ rx)
        if ry == 0
            if rx == 1; x, y = s-1-x, s-1-y; end
            x, y = y, x
        end
        x += s*rx; y += s*ry; t ÷= 4; s *= 2
    end
    (x, y)
end

# Strictly convex polygon (no reflex vertices) by Jarnik's construction: the
# edges are distinct primitive integer vectors sorted by angle. Coordinates
# grow like n^1.5, so n is limited to about 10^5 below 2^25. Vertical edges
# are excluded and duplicate abscissae removed (dropping a vertex of a strictly
# convex polygon keeps it strictly convex). It is x- and y-monotone, so
# BasicCompGeometry's entry points take their stack shortcut on it.
function convex(n, rng)
    k = 1
    dirs = Tuple{Int,Int}[]
    while length(dirs) < n
        k += 1
        dirs = [(a, b) for a in -k:k for b in -k:k if a != 0 && gcd(a, b) == 1]
    end
    sort!(dirs, by = d -> atan(d[2], d[1]))
    keep = sort(randperm(rng, length(dirs))[1:n])   # n directions, angular order
    pts = Tuple{Int,Int}[]; x = y = 0
    for i in keep
        push!(pts, (x, y)); x += dirs[i][1]; y += dirs[i][2]
    end
    # The kept edges need not close the polygon; close it with one extra edge
    # by projecting onto the hull of the open chain (still strictly convex).
    pts = convex_hull_ccw(pts)
    seen = Set{Int}(); out = Tuple{Int,Int}[]
    for q in pts
        q[1] in seen && continue
        push!(seen, q[1]); push!(out, q)
    end
    cx = (minimum(first.(out)) + maximum(first.(out))) ÷ 2
    cy = (minimum(last.(out)) + maximum(last.(out))) ÷ 2
    out = [(a - cx + SCALE ÷ 2, b - cy + SCALE ÷ 2) for (a, b) in out]
    maximum(max(abs(a), abs(b)) for (a, b) in out) < 2SCALE ||
        throw(ArgumentError("convex polygon with $n vertices exceeds the coordinate bound"))
    out
end

# Monotone-chain convex hull, counterclockwise, strictly convex (exact).
function convex_hull_ccw(pts)
    p = sort(unique(pts))
    lower = Tuple{Int,Int}[]; upper = Tuple{Int,Int}[]
    for q in p
        while length(lower) >= 2 && orient(lower[end-1], lower[end], q) <= 0; pop!(lower); end
        push!(lower, q)
    end
    for q in reverse(p)
        while length(upper) >= 2 && orient(upper[end-1], upper[end], q) <= 0; pop!(upper); end
        push!(upper, q)
    end
    vcat(lower[1:end-1], upper[1:end-1])
end

# Convex polygon with two V-shaped notches, cut into the top and the right
# side: a handful of reflex vertices, and monotone in neither direction.
# Needs n >= 150 (smaller polygons have their top and right extremes too close).
function notched(n, rng)
    p = convex(n, rng); m = length(p)
    c = (sum(first.(p)) ÷ m, sum(last.(p)) ÷ m)
    top, right = argmax(last.(p)), argmax(first.(p))
    gap = min(mod(right - top, m), mod(top - right, m))
    w = max(1, min(m ÷ 50, (gap - 2) ÷ 2))   # disjoint windows around both
    gap > 2w || throw(ArgumentError("polygon too small to notch"))
    # Replace the open window around each extreme vertex by one tip halfway
    # to the centroid; the tips go below (top) and left of (right) their windows.
    tips = Dict{Int,Tuple{Int,Int}}()
    drop = falses(m)
    for t in (top, right)
        i, j = mod1(t - w, m), mod1(t + w, m)
        a, b = p[i], p[j]
        tips[t] = (((a[1] + b[1]) ÷ 2 + c[1]) ÷ 2, ((a[2] + b[2]) ÷ 2 + c[2]) ÷ 2)
        for s in -w+1:w-1; drop[mod1(t + s, m)] = true; end
    end
    q = Tuple{Int,Int}[]
    for k in 1:m
        haskey(tips, k) && (push!(q, tips[k]); continue)
        drop[k] || push!(q, p[k])
    end
    xs = Set{Int}(); out = Tuple{Int,Int}[]
    for v in q
        x = v[1]; while x in xs; x += 1; end
        push!(xs, x); push!(out, (x, v[2]))
    end
    out
end

const FAMILIES = Dict("star" => star, "spiral" => spiral, "comb" => comb,
                      "koch" => koch, "hilbert" => hilbert,
                      "convex" => convex, "notched" => notched)

polygon(family, n; seed=1) = FAMILIES[family](n, MersenneTwister(hash((family, n, seed))))

# Exact checks: distinct x, consecutive triples not collinear, and simplicity
# by a Shamos-Hoey sweep (O(n log n) exact predicates).
orient(a, b, c) = sign(widemul(b[1]-a[1], c[2]-a[2]) - widemul(b[2]-a[2], c[1]-a[1]))

function crosses(a, b, c, d)
    o1, o2, o3, o4 = orient(a,b,c), orient(a,b,d), orient(c,d,a), orient(c,d,b)
    o1*o2 < 0 && o3*o4 < 0 && return true
    # touching or collinear contact
    (o1 == 0 && onseg(a,b,c)) || (o2 == 0 && onseg(a,b,d)) ||
        (o3 == 0 && onseg(c,d,a)) || (o4 == 0 && onseg(c,d,b))
end
onseg(a, b, p) = min(a[1],b[1]) <= p[1] <= max(a[1],b[1]) && min(a[2],b[2]) <= p[2] <= max(a[2],b[2])

function check(p; star=false, monotone_ok=false)
    n = length(p)
    length(Set(first.(p))) == n || error("repeated abscissa")
    for i in 1:n
        orient(p[mod1(i-1,n)], p[i], p[mod1(i+1,n)]) != 0 || error("collinear at $i")
    end
    area2(p) > 0 || error("not counterclockwise")
    simple(p) || error("polygon is not simple")
    star && return star_check(p)
    monotone_ok && return true
    monotone(p, 1) && error("x-monotone")
    monotone(p, 2) && error("y-monotone")
    true
end

# Sweep status order: compare two active, noncrossing edges at the larger of
# their left abscissae (shared left endpoints compare by the other endpoint).
struct SweepOrder <: Base.Order.Ordering
    p::Vector{Tuple{Int,Int}}
    l::Vector{Int}
    r::Vector{Int}
end
function Base.Order.lt(o::SweepOrder, s::Int, t::Int)
    s == t && return false
    a, b, c, d = o.p[o.l[s]], o.p[o.r[s]], o.p[o.l[t]], o.p[o.r[t]]
    if a[1] >= c[1]
        k = orient(c, d, a)          # a above t means s is above t
        return k != 0 ? k < 0 : orient(c, d, b) < 0
    else
        k = orient(a, b, c)          # c above s means s is below t
        return k != 0 ? k > 0 : orient(a, b, d) > 0
    end
end

function simple(p)
    n = length(p)
    l = [p[i][1] < p[mod1(i+1,n)][1] ? i : mod1(i+1,n) for i in 1:n]
    r = [p[i][1] < p[mod1(i+1,n)][1] ? mod1(i+1,n) : i for i in 1:n]
    status = DS.SortedSet{Int}(SweepOrder(p, l, r))
    meets(i, j) = j == mod1(i+1,n) || i == mod1(j+1,n) ? false :
        crosses(p[i], p[mod1(i+1,n)], p[j], p[mod1(j+1,n)])
    neighbor(st) = DS.status((status, st)) == 1 ? DS.deref((status, st)) : 0
    check(i, j) = (i == 0 || j == 0 || !meets(i, j)) || error("edges $i and $j intersect")
    for v in sortperm(first.(p))
        edges = (mod1(v-1,n), v)
        for e in edges
            r[e] == v || continue
            tok = (status, DS.findkey(status, e))
            below, above = neighbor(DS.regress(tok)), neighbor(DS.advance(tok))
            delete!(status, e)
            check(below, above)
        end
        for e in edges
            l[e] == v || continue
            push!(status, e)
        end
        for e in edges
            l[e] == v || continue
            tok = (status, DS.findkey(status, e))
            check(e, neighbor(DS.regress(tok))); check(e, neighbor(DS.advance(tok)))
        end
    end
    true
end

# A polygon is monotone in a coordinate iff it has exactly one local minimum
# (ties broken by the other coordinate, a symbolic shear).
function monotone(p, k)
    key(q) = (q[k], q[3-k]); n = length(p)
    count(i -> key(p[i]) < key(p[mod1(i-1,n)]) && key(p[i]) < key(p[mod1(i+1,n)]), 1:n) == 1
end


# A polygon sorted by exact angle about c = (SCALE/2, SCALE/2) is simple when it
# winds around c once with every turn about c strictly less than pi.
function star_check(p)
    c = (SCALE ÷ 2, SCALE ÷ 2)
    n = length(p)
    for i in 1:n
        orient(c, p[i], p[mod1(i+1,n)]) > 0 || error("star gap at $i")
    end
    winding = count(i -> p[i][2] < c[2] <= p[mod1(i+1,n)][2] || p[mod1(i+1,n)][2] < c[2] <= p[i][2], 1:n)
    winding == 2 || error("star winds $(winding/2) times")
    true
end

end
