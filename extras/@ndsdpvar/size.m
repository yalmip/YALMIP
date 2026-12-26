function varargout = size(X,d)
% SIZE (overloaded)

if nargin == 1 && nargout > 1
    dims = X.dim;
    if nargout < numel(dims)
        dims = [dims(1:nargout-1) prod(dims(nargout:end))];
    else
        dims(end+1:nargout) = 1;
    end
    varargout = num2cell(dims);
elseif nargin == 1
    varargout{1} = X.dim;
elseif isscalar(d) && isnumeric(d) && d>=1 && d==fix(d)
    if d<=numel(X.dim)
        varargout{1} = X.dim(d);
    else
        varargout{1} = 1;
    end
else
    validateattributes(d,{'numeric'},{'vector','integer','positive'});
    dims = ones(1,numel(d));
    inside = d <= numel(X.dim);
    dims(inside) = X.dim(d(inside));
    varargout{1} = dims;
end
