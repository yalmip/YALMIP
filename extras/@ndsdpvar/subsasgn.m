function X = subsasgn(X,I,Y)
% SUBSASGN (overloaded)

% Let MATLAB assign row numbers in the combined coefficient matrix.
% This also validates shapes, resolves repeated indices, and performs
% growth and deletion. Any new cells left unassigned have row number 0.
nx = numel(X);
ny = numel(Y);
rows = reshape(1:nx,size(X));
rhs = reshape(nx+(1:ny),size(Y));
rows = subsasgn(rows,I,rhs);
if isempty(rows)
    X = zeros(size(rows));
    return
end
rows(rows==0) = nx+ny+1;

if isa(X,'ndsdpvar')
    X = sdpvar(X);
else
    X = reshape(X,[],1);
end
if isa(Y,'ndsdpvar')
    Y = sdpvar(Y);
else
    Y = reshape(Y,[],1);
end
source = [X;Y;0];
X = source(rows(:));
if isnumeric(X) && ndims(rows)>2
    X = full(X);
end
X = reshape(X,size(rows));
