function varargout = erfcx(varargin)

switch class(varargin{1})

    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('convex','decreasing','positive','callback');        
        operator.derivative = @derivative;

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function d = derivative(x)
if isa(x,'sdpvar')
    % Use the same tail expansion when a symbolic Jacobian is evaluated.
    d = blackbox(x,@derivative);
    return
end
d = 2*x.*erfcx(x)-2/sqrt(pi);
% The two terms cancel for large positive x. Differentiate the
% asymptotic expansion there instead.
large = x>1000;
if any(large(:))
    r = (1./x(large)).^2;
    d(large) = -r.*(1-r.*(3/2-15/4*r))/sqrt(pi);
end
