function g = nash_gap(U, a, P)
[~, Vbr] = hjb_backward(a, P);
Vp = policy_value(U, a, P);
Jbr = P.m0.'*Vbr(:,1);
Jp = P.m0.'*Vp(:,1);
g = (Jp - Jbr)/Jp;
end
