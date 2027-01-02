function rate = ddtTerm(phi, phi_old, dt, BC)
%DDTTERM Rate of change (phi - phi_old)/dt.

rate = cfvtool_mex('ddtTerm', phi, phi_old, dt, BC);
end
