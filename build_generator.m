function A = build_generator(drift, P)
Nq = P.Nq; dq = P.dq;
D = 0.5*P.sigma^2/dq^2;
up = max(drift, 0)/dq + D;
dn = max(-drift, 0)/dq + D;
up(end) = 0;
dn(1) = 0;
main = -(up + dn);
A = spdiags([[dn(2:end); 0], main, [0; up(1:end-1)]], [-1 0 1], Nq, Nq);
end
