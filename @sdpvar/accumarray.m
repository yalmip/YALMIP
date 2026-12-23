function A = accumarray(subs,val,varargin)
%ACCUMARRAY (overloaded)

if size(subs,2)>1 || min(size(val))>1 || nargin>2
    error('SDPVAR/ACCUMARRAY currently only supports simple cases (subs=column, val=vector)');
end
validateattributes(subs,{'numeric'},{'2d','real','finite','positive','integer'});
n = numel(subs);
if numel(val)~=1 && numel(val)~=n
    error('YALMIP:InvalidAccumarrayValues','Expected one value for each subscript or one scalar.');
end
if n==0
    A = zeros(0,1);
    return
end

% Sparse assembly combines duplicate entries when all rows use one scalar.
if numel(val)==1
    S = sparse(double(subs),ones(n,1),1,max(subs),1);
else
    S = sparse(double(subs),(1:n)',1,max(subs),n);
end
A = S*reshape(val,[],1);
