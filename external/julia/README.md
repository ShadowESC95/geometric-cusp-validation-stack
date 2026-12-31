# Julia: the number of critical points by homotopy continuation

`critical_points.jl` counts the critical points of `sum u_i log z_i + v log G` on the complement of `z1 z2 z3 z4 G = 0`,
with `G` the Baikov Gram determinant of the null square at `s = 1`, `t = x`. For generic exponents the count is
`h^4 - h^3 + h^2 = 3`. The dimensions at integer `eta` do not depend on `t/s` (`docs/GATE_6_PROOF.md` section 6, part 18), so the
count must be 3 at every `x` other than 0 and -1. This is a necessary condition, not a test of the separate dimensions 1, 3, 5.

It is not a dependency of this package and is not run by the tests.

```bash
julia -e 'using Pkg; Pkg.add("HomotopyContinuation")'
julia external/julia/critical_points.jl
```

Results (Julia 1.13.6, HomotopyContinuation 2.24.1): 3 at 16 values of `x`, real of both signs and complex, for two random draws of the
exponents each; 1 at the control `x = -1`. The package certifies by interval arithmetic that the solutions found are distinct, so there
are at least 3. That there are no more rests on the homotopy finding all of them.
