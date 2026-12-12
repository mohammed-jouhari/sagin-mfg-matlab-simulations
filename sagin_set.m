function P = sagin_set(P, name, value)
switch name
    case 'lambda', P.lambda = value;
    case 'sigma', P.sigma = value;
    case 'capA', P.cap0(2) = value;
    case 'capS', P.cap0(3) = value;
    case 'capShared', P.cap0(2:3) = value;
    case 'enable', P.enable = value;
    case 'linkMean', P.linkMean = value;
    case 'Bw', P.Bw = value;
    case 'T', P.T = value;
    case 'wq', P.wq = value;
    case 'wT', P.wT = value;
    case 'b', P.b = value;
    case 'm0', P.m0 = value(:)/sum(value(:));
    otherwise, error('sagin_set: unknown parameter %s', name);
end
P = sagin_update(P);
end
