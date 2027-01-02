function [x, ok, factors] = solveWithMatlab(M, RHS, factors)
% Solve M*x = RHS with the sparse solver of the backslash operator. "factors" is the result of an earlier
% call for the same M, or []. If ok is false, the caller uses the solver of the library instead: it finds a
% least-squares solution of a small singular system and explains every other problem.

x = [];
ok = false;
if ~issparse(M) || ~isreal(M) || size(M, 1) ~= size(M, 2) || ~isa(RHS, 'double') || ~isreal(RHS) || numel(RHS) ~= size(M, 1)
    return
end
RHS = full(RHS(:));
if isempty(factors)
    % The same method as M\RHS, without its warning for singular matrices: the test below replaces it.
    factors = decomposition(M, 'auto', 'CheckCondition', false);
end
x = factors\RHS;

% The test of the library: residual of the equations after scaling each to a largest coefficient of 1.
scale = 1./full(max(abs(M), [], 2));
ok = norm(scale.*(M*x - RHS)) <= 1e-6*norm(scale.*RHS);
end
