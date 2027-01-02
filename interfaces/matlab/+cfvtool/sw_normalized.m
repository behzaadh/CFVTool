function s = sw_normalized(sw, swc, sor)
%SW_NORMALIZED Normalized water saturation.

s = cfvtool_mex('sw_normalized', sw, swc, sor);
end
