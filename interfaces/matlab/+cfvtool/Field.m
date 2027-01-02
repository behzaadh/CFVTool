classdef (Abstract) Field
%FIELD Arithmetic of cell and face fields, element by element.
%   Both operands are fields of the same type, or one of them is a number.
%   Comparisons give fields of 0 and 1.

    methods (Static, Hidden)
        function result = apply(f, varargin)
            isField = cellfun(@(a) isa(a, 'cfvtool.Field'), varargin);
            fields = varargin(isField);
            if isempty(fields)
                error('cfvtool:invalidArgument', 'At least one argument must be a field.');
            end
            result = fields{1};
            if ~all(cellfun(@(a) isa(a, class(result)), fields)) || ~all(cellfun(@isscalar, varargin(~isField)))
                error('cfvtool:invalidArgument', 'The operands must be fields of the same type, or numbers.');
            end
            for name = setdiff(properties(result), {'domain'})'
                args = varargin;
                args(isField) = cellfun(@(a) a.(name{1}), fields, 'UniformOutput', false);
                sizes = cellfun(@size, args(isField), 'UniformOutput', false);
                if ~all(cellfun(@(s) isequal(s, sizes{1}), sizes))
                    error('cfvtool:invalidArgument', 'The fields have different sizes.');
                end
                if ~isempty(args{find(isField, 1)})
                    result.(name{1}) = double(f(args{:}));
                end
            end
        end
    end

    methods
        function r = plus(a, b)
            r = cfvtool.Field.apply(@(a, b) a + b, a, b);
        end
        function r = minus(a, b)
            r = cfvtool.Field.apply(@(a, b) a - b, a, b);
        end
        function r = times(a, b)
            r = cfvtool.Field.apply(@(a, b) a .* b, a, b);
        end
        function r = mtimes(a, b)
            r = cfvtool.Field.apply(@(a, b) a .* b, a, b);
        end
        function r = rdivide(a, b)
            r = cfvtool.Field.apply(@(a, b) a ./ b, a, b);
        end
        function r = mrdivide(a, b)
            r = cfvtool.Field.apply(@(a, b) a ./ b, a, b);
        end
        function r = power(a, b)
            r = cfvtool.Field.apply(@(a, b) a .^ b, a, b);
        end
        function r = mpower(a, b)
            r = cfvtool.Field.apply(@(a, b) a .^ b, a, b);
        end
        function r = gt(a, b)
            r = cfvtool.Field.apply(@(a, b) a > b, a, b);
        end
        function r = ge(a, b)
            r = cfvtool.Field.apply(@(a, b) a >= b, a, b);
        end
        function r = lt(a, b)
            r = cfvtool.Field.apply(@(a, b) a < b, a, b);
        end
        function r = le(a, b)
            r = cfvtool.Field.apply(@(a, b) a <= b, a, b);
        end
        function r = eq(a, b)
            r = cfvtool.Field.apply(@(a, b) a == b, a, b);
        end
        function r = ne(a, b)
            r = cfvtool.Field.apply(@(a, b) a ~= b, a, b);
        end
        function r = and(a, b)
            r = cfvtool.Field.apply(@(a, b) a & b, a, b);
        end
        function r = or(a, b)
            r = cfvtool.Field.apply(@(a, b) a | b, a, b);
        end
        function r = uminus(a)
            r = cfvtool.Field.apply(@(a) -a, a);
        end
        function r = uplus(a)
            r = cfvtool.Field.apply(@(a) +a, a);
        end
        function r = not(a)
            r = cfvtool.Field.apply(@(a) ~a, a);
        end
        function r = abs(a)
            r = cfvtool.Field.apply(@(a) abs(a), a);
        end
        function r = sqrt(a)
            r = cfvtool.Field.apply(@(a) sqrt(a), a);
        end
        function r = exp(a)
            r = cfvtool.Field.apply(@(a) exp(a), a);
        end
        function r = log(a)
            r = cfvtool.Field.apply(@(a) log(a), a);
        end
        function r = atan(a)
            r = cfvtool.Field.apply(@(a) atan(a), a);
        end
    end
end
