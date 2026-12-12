function L = leo_link(t, tc, P)
RE = 6371e3;
mu = 3.986004418e14;
kB = -228.6;
w = sqrt(mu/(RE + P.h)^3);
phi = w*(t - tc);
e = atan2(cos(phi) - RE/(RE + P.h), abs(sin(phi)));
d = sqrt(RE^2*sin(e).^2 + P.h^2 + 2*P.h*RE) - RE*sin(e);
cnr = @(x) P.EIRP - 30 + P.GT - (32.45 + 20*log10(P.fc) + 20*log10(x)) - P.La - (kB + 10*log10(P.Bw));
L.e = e*180/pi;
L.d = d;
L.r = P.Bw*log2(1 + 10.^(cnr(d)/10))/1e6;
L.r90 = P.Bw*log2(1 + 10.^(cnr(P.h)/10))/1e6;
L.eta = L.r/L.r90;
end
