function P = sagin_update(P)
P.Nt = round(P.T/P.dt);
P.t = (0:P.Nt)*P.dt;
L = leo_link(P.t(1:P.Nt), P.T/2, P);
eta = L.eta(:);
d = L.d(:);
if P.linkMean
    eta = mean(eta)*ones(size(eta));
    d = mean(d)*ones(size(d));
end
P.elev = L.e(:);
P.eta = eta;
P.dslant = d;
P.umax0(3) = L.r90;
P.umax = repmat(P.umax0, P.Nt, 1);
P.cap = repmat(P.cap0, P.Nt, 1);
P.eps = repmat(P.eps0, P.Nt, 1);
P.tau = repmat(P.tau0, P.Nt, 1);
P.umax(:,3) = L.r90*eta;
P.eps(:,3) = P.eps0(3)./eta;
P.tau(:,3) = P.tau0(3)*d/P.h;
for k = 1:P.K
    if ~P.enable(k)
        P.umax(:,k) = 0;
    end
end
end
