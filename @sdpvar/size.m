function varargout = size(X,d)
%SIZE (overloaded)

if nargin==1
    if nargout<=1
        varargout{1} = X.dim;
    elseif nargout==2
        varargout{1} = X.dim(1);
        varargout{2} = X.dim(2);
    else
        varargout = num2cell([X.dim ones(1,nargout-2)]);
    end
elseif isscalar(d) && isnumeric(d) && isreal(d) && d>=1 && isfinite(d) && d==fix(d)
    if d>2
        varargout{1} = 1;
    else
        varargout{1} = X.dim(d);
    end
else
    validateattributes(d,{'numeric'},{'vector','real','finite','integer','positive'});
    dims = ones(1,numel(d));
    inside = d<=2;
    dims(inside) = X.dim(d(inside));
    varargout{1} = dims;
end
