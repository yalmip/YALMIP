function varargout = pow2(varargin)

switch class(varargin{1})

    case 'sdpvar'
        narginchk(1,2);
        if nargin==1
            if isreal(varargin{1})
                varargout{1} = InstantiateElementWise(mfilename,varargin{:});
            else
                varargout{1} = exp(log(2)*varargin{1});
            end
        else
            varargout{1} = scaleByExponent(varargin{1},varargin{2});
        end

    case 'char'
        
        operator = CreateBasicOperator('convex','increasing','positive','callback');        
        operator.derivative = @(x)(log(2)*pow2(x));

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function X = scaleByExponent(X,E)
% POW2(F,E) scales F by powers of two with E truncated towards zero.
% Apply numeric POW2 to coefficients, since 2^E alone can overflow.
if ~isnumeric(E) || ~isreal(E) || any(~isfinite(E(:))) || ~isreal(X)
    error('YALMIP:pow2:InvalidScale','Two-argument POW2 requires a real input and fixed finite real exponents.');
end
if numel(X)==1 && ~isscalar(E)
    if isempty(E)
        X = zeros(size(E));
        return
    end
    X = repmat(X,numel(E),1);
elseif ~isscalar(E) && ~isequal(size(X),size(E))
    error('YALMIP:pow2:DimensionMismatch','Matrix dimensions must agree.');
end
[i,j,v] = find(X.basis);
if isscalar(E)
    v = pow2(v,double(E));
else
    dims = size(E);
    E = E(:);
    v = pow2(v,full(double(E(i))));
end
if any(~isfinite(v)) || any(v==0)
    error('YALMIP:pow2:ScaleOutOfRange','A scaled coefficient is outside the representable range.');
end
X.basis = sparse(i,j,v,size(X.basis,1),size(X.basis,2));
X.conicinfo = [0 0];
X.extra.opname = '';
if ~isscalar(E)
    X = reshape(X,dims);
end
