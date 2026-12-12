function [a, lat, rho] = tier_prices(Ubar, P, mode)
if nargin < 3, mode = 'MFG'; end
Nt = size(Ubar, 1); K = P.K;
rho = zeros(Nt, K);
lat = zeros(Nt, K);
extra = zeros(Nt, K);
r0 = P.rho_max;
for k = 1:K
    if isinf(P.cap0(k))
        lat(:,k) = P.tau(1:Nt,k) + P.s(k);
    else
        c = max(P.cap(1:Nt,k), 1e-9);
        r = Ubar(:,k)./c;
        rho(:,k) = r;
        D = P.s(k)./(1 - min(r, r0));
        dD = P.s(k)./(1 - min(r, r0)).^2;
        hi = r > r0;
        D(hi) = P.s(k)/(1 - r0) + P.s(k)/(1 - r0)^2*(r(hi) - r0);
        lat(:,k) = P.tau(1:Nt,k) + D;
        if strcmpi(mode, 'MFC')
            extra(:,k) = Ubar(:,k).*dD./c;
        end
    end
end
a = P.eps(1:Nt,:) + lat + extra;
end
