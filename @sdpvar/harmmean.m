function y = harmmean(X,dim)
%HARMMEAN Harmonic mean of nonnegative data along a dimension.
%
% t = HARMMEAN(X) reduces the first nonsingleton dimension.
% t = HARMMEAN(X,DIM) reduces dimension DIM.
%
% See also SDPVAR, GEOMEAN

if ~isreal(X)
    error('YALMIP:harmmean:ComplexInput','HARMMEAN requires real data.');
end
if nargin<2
    dim = 1 + (size(X,1)==1);
else
    validateattributes(dim,{'numeric'},{'real','scalar','positive','integer'});
end
% Symmetric matrices follow the same dimension rule as full matrices.
if dim==2
    X = X.';
elseif dim>2
    y = X;
    return
end
[n,m] = size(X);
entries = cell(1,m);
for i = 1:m
    column = extsubsref(X,1:n,i);
    if isnumeric(column)
        entries{i} = harmmean_internal(column);
    else
        entries{i} = yalmip('define','harmmean_internal',column);
    end
end
y = horzcat(entries{:});
if dim==2
    y = y.';
end
