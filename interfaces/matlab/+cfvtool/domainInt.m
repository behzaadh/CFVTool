function total = domainInt(phi)
%DOMAININT Integral of a cell field over the domain.

total = cfvtool_mex('domainInt', phi);
end
