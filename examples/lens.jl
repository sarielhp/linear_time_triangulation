# The verifier shoots along its first coordinate. This rotation turns
# that axis vertical and preserves the orientation of every boundary walk.
paper_xy(p)=(p[2],-p[1])
paper_height(x,n)=(iseven(x) ? 1 : -1)*x*(n-1-x)-x//1000
function lens_abscissas(n)
    return vcat([0],collect(1:2:n-3),[n-1],collect(n-2:-2:2))
end
