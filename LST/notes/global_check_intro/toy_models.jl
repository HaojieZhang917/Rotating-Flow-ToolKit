# Toy 1: forced string  q'' + k^2 q = f(x)  (harmonic waves travelling both ways)
# Toy 2: convectively unstable wave  -i w q + U q' - mu q - g q'' = f(x)
using LinearAlgebra, SparseArrays, Printf
function lap(N, dx)
    D2 = spdiagm(-1 => fill(1.0, N-1), 0 => fill(-2.0, N), 1 => fill(1.0, N-1)) ./ dx^2
    D1 = spdiagm(-1 => fill(-1.0, N-1), 1 => fill(1.0, N-1)) ./ (2dx)
    return D1, D2
end
dirichlet!(A, rhs) = (for k in (1, size(A,1)); A[k, :] .= 0; A[k, k] = 1; rhs[k] = 0; end)
out = open(ARGS[1], "w"); println(out, "case,x,re,im")
# ---- toy 1
k = 0.5; xs = 100.0; L = 200.0; dx = 0.05; x = collect(0:dx:L); N = length(x)
f = exp.(-((x .- xs).^2) ./ (2*2.0^2))
D1, D2 = lap(N, dx)
exact = [ (-im/(2k))*sum(f .* exp.(im*k .* abs.(xi .- x)))*dx for xi in x ]       # outgoing waves only
for (name, sig) in (("string_dirichlet", zeros(N)), ("string_sponge", [xi < 40 ? (1 - xi/40)^2 : xi > 160 ? ((xi-160)/40)^2 : 0.0 for xi in x]))
    A = ComplexF64.(D2) + spdiagm(0 => k^2 .* (1 .+ im .* sig)); rhs = ComplexF64.(f)
    A = Matrix(A); dirichlet!(A, rhs); q = A \ rhs
    for i in 1:10:N; println(out, "$name,$(x[i]),$(real(q[i])),$(imag(q[i]))"); end
end
for i in 1:10:N; println(out, "string_exact,$(x[i]),$(real(exact[i])),$(imag(exact[i]))"); end
# ---- toy 2
U, mu, g, w = 1.0, 0.14, 0.5, 0.5
r = roots = [(-im*U + s*sqrt(complex(-U^2 + 4g*(mu + im*w))))/(2g) for s in (1, -1)]
println(stderr, "toy2 roots alpha = ", r)
L2 = 300.0; x2 = collect(0:dx:L2); N2 = length(x2); xs2 = 50.0
f2 = exp.(-((x2 .- xs2).^2) ./ (2*3.0^2))
D1, D2 = lap(N2, dx)
for (name, sig) in (("grow_dirichlet", zeros(N2)), ("grow_sponge", [xi > 240 ? 2*((xi-240)/60)^2 : 0.0 for xi in x2]))
    A = Matrix(ComplexF64.(-im*w*I(N2) + U*D1 - mu*I(N2) - g*D2) + spdiagm(0 => ComplexF64.(sig))); rhs = ComplexF64.(f2)
    dirichlet!(A, rhs); q = A \ rhs
    for i in 1:10:N2; println(out, "$name,$(x2[i]),$(real(q[i])),$(imag(q[i]))"); end
end
close(out)
