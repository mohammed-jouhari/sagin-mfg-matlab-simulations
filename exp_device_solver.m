function exp_device_solver(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P = sagin_params();
S = mfg_solve(P, 'MFG');
[U, V] = hjb_backward(S.a, P);
fid = fopen(fullfile(outDir, 'hjb_in.bin'), 'w');
fwrite(fid, [P.Nq P.Nt P.K], 'double');
fwrite(fid, [P.dt P.dq P.lambda P.sigma P.wq P.wT], 'double');
fwrite(fid, P.b, 'double');
fwrite(fid, S.a, 'double');
fwrite(fid, P.umax, 'double');
fclose(fid);
fid = fopen(fullfile(outDir, 'hjb_ref.bin'), 'w');
fwrite(fid, U, 'double');
fwrite(fid, V, 'double');
fclose(fid);
fprintf('inputs of hjb_device.c written to %s\n', outDir);
end
