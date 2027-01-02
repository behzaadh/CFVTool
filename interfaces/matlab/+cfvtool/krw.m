function k = krw(sw, krw0, sor, swc, nw)
%KRW Relative permeability of water. sw can be an array.

k = cfvtool_mex('krw', sw, krw0, sor, swc, nw);
end
