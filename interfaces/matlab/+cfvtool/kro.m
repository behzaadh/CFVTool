function k = kro(sw, kro0, sor, swc, no)
%KRO Relative permeability of oil. sw can be an array.

k = cfvtool_mex('kro', sw, kro0, sor, swc, no);
end
