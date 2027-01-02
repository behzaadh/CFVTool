function u = RhieChow(U, V, U_aP, V_aP, P, dPdx, dPdy)
%RHIECHOW Face velocities without pressure oscillations.

u = cfvtool_mex('RhieChow', U, V, U_aP, V_aP, P, dPdx, dPdy);
end
