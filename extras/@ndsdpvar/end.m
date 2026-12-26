function index = end(X,position,numindices)
%END (overloaded)

if nargin==3 && position==numindices
    % The final supplied subscript spans all remaining dimensions.
    index = prod(X.dim(position:end));
else
    index = size(X,position);
end
