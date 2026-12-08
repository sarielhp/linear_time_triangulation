module ExactGeometry

import BasicCompGeometry
const BCG=BasicCompGeometry
const Scalar=Rational{BigInt}
const KERNEL=BCG.ExactKernel()
include("Reference.jl")

# Retain the caller's tuple representation; conversion has constant-size cost.
library_point(p) = BCG.Point{2,Scalar}(p)
tuple_point(p) = (p[1],p[2])
compare_xy(a,b) = BCG.compare_xy(library_point(a),library_point(b);kernel=KERNEL)
orient(a,b,c) = BCG.orient(KERNEL,library_point(a),library_point(b),library_point(c))
on_segment(p,a,b) = BCG.on_segment(KERNEL,library_point(p),library_point(a),library_point(b))
proper_crossing(a,b,c,d) = BCG.proper_crossing(KERNEL,library_point(a),library_point(b),library_point(c),library_point(d))
midpoint(a,b) = tuple_point(BCG.midpoint(library_point(a),library_point(b)))
affine_interpolate(a,b,t::Union{Integer,Rational}) =
    tuple_point(BCG.affine_interpolate(library_point(a),library_point(b),Scalar(t)))
angle_less(a,b) = BCG.angle_less(KERNEL,library_point(a),library_point(b))
function segment_key(a,b)
    segment=BCG.segment_key(KERNEL,library_point(a),library_point(b))
    tuple_point(segment[1]),tuple_point(segment[2])
end
function segment_at_x(a,b,x::Union{Integer,Rational})
    p=BCG.segment_at_x(library_point(a),library_point(b),Scalar(x))
    isnothing(p) ? nothing : tuple_point(p)
end

end
