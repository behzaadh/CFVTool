classdef FaceVariable < cfvtool.Field
%FACEVARIABLE One value per face. Make one with cfvtool.createFaceVariable.

    properties
        domain % mesh
        xvalue % faces normal to the first axis, size (Nx+1, Ny, Nz)
        yvalue % faces normal to the second axis, size (Nx, Ny+1, Nz)
        zvalue % faces normal to the third axis, size (Nx, Ny, Nz+1)
    end

    methods
        function u = FaceVariable(mesh, xvalue, yvalue, zvalue)
            if nargin > 0
                u.domain = mesh;
                u.xvalue = xvalue;
            end
            if nargin > 2
                u.yvalue = yvalue;
            end
            if nargin > 3
                u.zvalue = zvalue;
            end
        end
    end
end
