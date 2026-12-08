module Reference

subtract(a,b) = (a[1]-b[1],a[2]-b[2])
cross(a,b) = a[1]*b[2]-a[2]*b[1]
orient(a,b,c) = cross(subtract(b,a),subtract(c,a))
midpoint(a,b) = ((a[1]+b[1])/2,(a[2]+b[2])/2)
affine_interpolate(a,b,t) = (a[1]+t*(b[1]-a[1]),a[2]+t*(b[2]-a[2]))
segment_key(a,b) = isless(a,b) ? (a,b) : (b,a)
on_segment(p,a,b) = orient(a,b,p)==0 && min(a[1],b[1])<=p[1]<=max(a[1],b[1]) && min(a[2],b[2])<=p[2]<=max(a[2],b[2])
proper_crossing(a,b,c,d) = orient(a,b,c)*orient(a,b,d)<0 && orient(c,d,a)*orient(c,d,b)<0
function angle_less(a,b)
    a==(0,0) || b==(0,0) ? throw(ArgumentError("nonzero vectors required")) : nothing
    ha=(a[2]>0 || (a[2]==0 && a[1]>=0)) ? 0 : 1
    hb=(b[2]>0 || (b[2]==0 && b[1]>=0)) ? 0 : 1
    ha!=hb ? ha<hb : cross(a,b)>0
end
function segment_at_x(a,b,x)
    a[1]!=b[1] || throw(ArgumentError("nonvertical segment required"))
    min(a[1],b[1])<=x<=max(a[1],b[1]) || return nothing
    (x,a[2]+(x-a[1])*(b[2]-a[2])/(b[1]-a[1]))
end

end
