# The number of critical points of sum u_i log z_i + v log G on {z1 z2 z3 z4 G != 0} at s = 1, t = x, by homotopy continuation.
# For generic exponents it is h^4 - h^3 + h^2 = 3 (GATE_6_PROOF section 6, parts 11, 15 and 18). See README.md.
using HomotopyContinuation, Random

# 16 G at s = 1, t = x (geocusp.twisted_basis.baikov_gram)
gram(z, x) = x^2*(z[1]^2 - 2*z[1]*z[3] - 2*z[1] + z[3]^2 - 2*z[3] + 1) + z[2]^2 - 2*z[2]*z[4] + z[4]^2 +
    x*(2*z[1]*z[2] - 4*z[1]*z[3] + 2*z[1]*z[4] + 2*z[2]*z[3] - 4*z[2]*z[4] - 2*z[2] + 2*z[3]*z[4] - 2*z[4])

Random.seed!(20261231)
@var z[1:4] g

"(non-singular solutions, how many of them are certified distinct) for two random draws of the exponents."
function count_points(x)
    G = gram(z, x)
    map(1:2) do _
        u, v = randn(ComplexF64, 4), randn(ComplexF64)
        system = System([[u[i] + v*g*z[i]*differentiate(G, z[i]) for i in 1:4]; g*G - 1], variables = [z; g])
        found = solutions(solve(system; show_progress = false); only_nonsingular = true)
        (length(found), isempty(found) ? 0 : ndistinct_certified(certify(system, found; show_progress = false)))
    end
end

function main()
    points = Any[3.0, 2.0, 1.0, 10/17, 0.05, 40.0, -0.4, -2.7, 0.3 + 1.1im, -0.5 + 0.8660254037844386im]
    append!(points, [2*randn(ComplexF64) for _ in 1:6])
    ok = true
    for x in points
        c = count_points(x)
        ok &= all(==((3, 3)), c)
        println("t/s = ", round(x, digits = 4), ": ", c)
    end
    c = count_points(-1.0)
    println("control t/s = -1 (the family degenerates): ", c)
    ok &= all(p -> p[1] != 3, c)
    println(ok ? "PASS" : "FAIL")
end

main()
