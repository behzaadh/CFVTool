classdef CellVariable < cfvtool.Field
%CELLVARIABLE One value per cell. Make one with cfvtool.createCellVariable.

    properties
        domain % mesh
        value  % values with ghost cells, size (Nx+2, Ny+2, Nz+2)
    end

    methods
        function phi = CellVariable(mesh, value)
            if nargin > 0
                phi.domain = mesh;
                phi.value = value;
            end
        end
    end
end
