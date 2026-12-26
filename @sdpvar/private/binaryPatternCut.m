function F = binaryPatternCut(X,Y)
% X and Y are columns of binary expressions and numeric bits, respectively.
F = ((1-2*Y)'*X + sum(Y) >= 1);
if islogical(F) && F
    % Repeated bits can make an assignment impossible, e.g. [b;b] == [0;1].
    F = [];
end
