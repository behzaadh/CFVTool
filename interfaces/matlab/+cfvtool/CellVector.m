classdef CellVector < cfvtool.Field
%CELLVECTOR One vector per cell, without ghost cells. Result of cfvtool.gradientCellTerm.

    properties
        domain % mesh
        xvalue
        yvalue
        zvalue
    end

    methods
        function v = CellVector(mesh, xvalue, yvalue, zvalue)
            if nargin > 0
                v.domain = mesh;
                v.xvalue = xvalue;
                v.yvalue = yvalue;
                v.zvalue = zvalue;
            end
        end
    end
end
