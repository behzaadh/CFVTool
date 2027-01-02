function u = createFaceVariable(mesh, value)
%CREATEFACEVARIABLE Field with the same value on every face.

u = cfvtool_mex('createFaceVariable', mesh, value);
end
