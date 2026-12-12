function Res = exp_link_profile(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P0 = sagin_params();
cases = {300, 720e3, 0.6, [1 1 1], 'Nominal (central 300 s)';
         300, 360e3, 0.6, [1 1 1], 'B = 360 kHz';
         300, 180e3, 0.6, [1 1 1], 'B = 180 kHz';
         300, 720e3, 1.2, [1 1 1], 'c_S doubled';
         509, 720e3, 0.6, [1 1 1], 'Whole pass';
         509, 720e3, 1.2, [1 1 1], 'Whole pass, c_S doubled';
         509, 180e3, 0.6, [1 1 1], 'Whole pass, B = 180 kHz';
         300, 720e3, 0.6, [1 0 1], 'No aerial tier, central 300 s';
         509, 720e3, 0.6, [1 0 1], 'No aerial tier, whole pass'};
nC = size(cases, 1);
Res.names = cases(:,5); Res.umin = zeros(nC,1); Res.umax = Res.umin; Res.mass = Res.umin; Res.inc = Res.umin; Res.J = Res.umin; Res.Jm = Res.umin;
for c = 1:nC
    P = P0; P.T = cases{c,1}; P.Bw = cases{c,2}; P.cap0(3) = cases{c,3}; P.enable = cases{c,4};
    P = sagin_update(P);
    S = mfg_solve(P, 'MFG');
    R = evaluate_policy(S.U, P);
    Sm = mfg_solve(sagin_set(P, 'linkMean', true), 'MFG');
    Rm = evaluate_policy(Sm.U, P);
    U3 = S.U(:,:,3);
    atLim = abs(U3 - repmat(P.umax(:,3), 1, P.Nq)) < 1e-9 & U3 > 0;
    Res.mass(c) = sum(sum(atLim.'.*S.M(:,1:P.Nt)))/P.Nt;
    Res.umin(c) = min(P.umax(:,3)); Res.umax(c) = max(P.umax(:,3));
    Res.J(c) = R.J; Res.Jm(c) = Rm.J; Res.inc(c) = 100*(Rm.J/R.J - 1);
    Res.Jd(c) = R.Jd; Res.Jdm(c) = Rm.Jd;
    fprintf('%-32s u_S^max %.2f-%.2f Mbit/s, mass at the limit %.1f%%, cost increase %+.2f%%\n', ...
        cases{c,5}, Res.umin(c), Res.umax(c), 100*Res.mass(c), Res.inc(c));
    if all(cases{c,4} == [1 0 1]) && cases{c,1} == 300
        Rso = evaluate_policy(mfg_solve(P, 'MFC').U, P);
        Res.JsoNoAerial = Rso.J;
        fprintf('   no aerial tier, central part: MFG %.3f, SO %.3f, latency cost %.3f (MFG) vs %.3f (mean profile)\n', R.J, Rso.J, R.Jd, Rm.Jd);
    end
end
save('-v7', fullfile(outDir, 'link_profile.mat'), 'Res');
end
